#!/bin/bash
# pff G1b GPU test on one Vista GH200 node: consistent-mass explicit step without
# damage (-fd), after the G1b changes (one vector mass SpMV, fused system kernel,
# persistent PCG). Compare with Vista 1183462 (G1, d3c7dfb).
#   1. spe_hftc 2D section (section_homog_eta0p45_absorb.toml), -fd, consistent,
#      TF_2D (default 1e-4): 1 GPU vs 72 Grace cores, CSVs compared.
#   2. spe_hftc 3D cube, production mesh (14.6 M tets, MOOSE spe_cube_d7p94_h0p3,
#      msh 2.2 md5 482e9a25), cube_d7p94_mid_eta0p45_absorb.toml, -fd, consistent,
#      TF_3D (default 5e-6): 1 GPU vs 72 Grace cores, CSVs compared. Partitions
#      (np 1 and np 72) are written once per job with pff_partition.
# Build: $WORK/pff_build_gpu (BUILD_NOTES.txt, env_gpu.sh).
# Submit from Vista: mkdir -p $SCRATCH/pff/logs && sbatch $WORK/pff_build_gpu/seas-mfem/miniapps/pff/jobs/vista/pff_g1b_gh200_consistent.sbatch
# Results: $SCRATCH/pff/g1b_gh200_<jobid> only.
#SBATCH -J pff_g1b_gh200
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 72
#SBATCH -t 01:30:00
#SBATCH -A EAR20006
#SBATCH -o /scratch/10024/zhaochun/pff/logs/%x_%j.out
#SBATCH -e /scratch/10024/zhaochun/pff/logs/%x_%j.err
set -eo pipefail   # -u after the module commands (Lmod reads unset variables)

SRC=$WORK/pff_build_gpu/seas-mfem
PFF=$SRC/miniapps/pff
CFG2=$PFF/spe_hftc/configs/section_homog_eta0p45_absorb.toml
NAME3=cube_d7p94_mid_eta0p45_absorb
MESH=$SCRATCH/pff/mesh/spe_cube_d7p94_h0p3_moose_msh22.msh
MESH_MD5=482e9a2520cf39c02bf24fdb35b8ae92
TF_2D=${TF_2D:-1e-4}
TF_3D=${TF_3D:-5e-6}
RUN=$SCRATCH/pff/g1b_gh200_${SLURM_JOB_ID}

source "$WORK/pff_build_gpu/env_gpu.sh"
module list 2>&1
set -u

# ---- commit guard: run only a pushed, clean checkout --------------------------
head=$(git -C "$SRC" rev-parse HEAD)
[ -z "$(git -C "$SRC" status --porcelain --untracked-files=no)" ] || { echo "commit guard: tracked changes in $SRC"; git -C "$SRC" status --short; exit 1; }
git -C "$SRC" branch -r --contains "$head" | grep -q "origin/cdms" || { echo "commit guard: $head not on origin/cdms"; exit 1; }
echo "commit $head (clean, on origin/cdms)"

mkdir -p "$RUN"
cd "$RUN"
echo "$head" > COMMIT
cp "$0" job.sbatch 2>/dev/null || cp "$PFF/jobs/vista/pff_g1b_gh200_consistent.sbatch" job.sbatch
nvidia-smi 2>&1 | tee nvidia-smi.txt || true
echo "$MESH_MD5  $MESH" | md5sum -c -

rc=0
run() {   # run <tag> <np> <device> <extra args...>
   local tag=$1 np=$2 dev=$3; shift 3
   echo "=== $tag: np $np, -d $dev $*"
   local t0=$(date +%s.%N)
   ibrun -n "$np" -o 0 "$PFF/pff_driver" -fd -mass consistent -d "$dev" -o "$RUN/$tag" "$@" \
         > "$tag.log" 2>&1 || { echo "  FAILED (see $tag.log)"; tail -30 "$tag.log"; rc=1; return 0; }
   local t1=$(date +%s.%N)
   grep -E "^Device configuration|^done:|consistent-mass PCG" "$tag.log" | sed 's/^/  /'
   echo "  wall $(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.1f", b - a}') s (incl. setup)"
}

# ---- 1. 2D section ------------------------------------------------------------
run section_cuda1 1  cuda -c "$CFG2" -tf "$TF_2D"
run section_cpu72 72 cpu  -c "$CFG2" -tf "$TF_2D"

# ---- 2. 3D cube, production mesh -----------------------------------------------
sed "s#^file = \"../mesh/spe_cube_d7p94_h0p3.msh\"#file = \"$MESH\"#" \
    "$PFF/spe_hftc/configs/$NAME3.toml" > "$NAME3.toml"
grep -q "^file = \"$MESH\"" "$NAME3.toml"
for np in 1 72; do
   t0=$(date +%s)
   "$PFF/pff_partition" -m "$MESH" -np $np -o "$RUN/parts_np$np" > "partition_np$np.log" 2>&1
   echo "=== pff_partition np $np: $(( $(date +%s) - t0 )) s"
done
run cube_cuda1 1  cuda -c "$RUN/$NAME3.toml" -pm "$RUN/parts_np1"  -tf "$TF_3D"
run cube_cpu72 72 cpu  -c "$RUN/$NAME3.toml" -pm "$RUN/parts_np72" -tf "$TF_3D"

# ---- compare the step CSVs: cuda1 vs cpu72 ----------------------------------------
python3 - "$RUN" <<'EOF'
import csv, glob, sys
run = sys.argv[1]
def load(tag):
    f = glob.glob(f"{run}/{tag}/*.csv")
    return list(csv.DictReader(open(f[0]))) if f else None
cols = ["kinetic", "elastic", "external_work", "damping_work", "v_max", "energy_error"]
for case in ["section", "cube"]:
    A, B = load(f"{case}_cpu72"), load(f"{case}_cuda1")
    if A is None or B is None:
        print(f"{case}: missing CSV"); continue
    print(f"{case}: cuda1 vs cpu72, {len(A)} / {len(B)} rows")
    for k in cols:
        scale = max(abs(float(r[k])) for r in A) or 1.0
        d = max(abs(float(a[k]) - float(b[k])) for a, b in zip(A, B))
        print(f"  {k:14s} max |diff| / max |ref| = {d / scale:.3e}")
EOF
rm -rf "$RUN/parts_np1" "$RUN/parts_np72"   # large; rebuilt per job
echo "finished $(date), rc=$rc"
exit $rc
