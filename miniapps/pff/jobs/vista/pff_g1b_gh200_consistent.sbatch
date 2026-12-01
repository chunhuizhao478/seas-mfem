#!/bin/bash
# pff G1b GPU test on one Vista GH200 node: consistent-mass explicit step without
# damage (-fd), after the G1b changes (one vector mass SpMV, fused system kernel,
# persistent PCG). Compare with Vista 1183462 (G1, d3c7dfb).
#   0. test_explicit_operator on cpu and cuda.
#   1. spe_hftc 2D section (section_homog_eta0p45_absorb.toml), -fd, consistent,
#      TF_2D (default 1e-4): 1 GPU vs 72 Grace cores (the host CPU of the
#      GPU node, not a gg node), CSVs compared.
#   2. spe_hftc 3D cube, production mesh (14.6 M tets, MOOSE spe_cube_d7p94_h0p3,
#      msh 2.2 md5 482e9a25), cube_d7p94_mid_eta0p45_absorb.toml, -fd, consistent,
#      TF_3D (default 5e-6): 1 GPU vs 72 Grace cores (host CPU of the GPU node),
#      CSVs compared. Partitions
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
# binary guard: the binaries must be newer than the checked-out commit (a stale
# build of an older commit would otherwise be recorded under this commit)
ctime=$(git -C "$SRC" log -1 --format=%ct)
for b in "$PFF/pff_driver" "$PFF/pff_partition" "$PFF/tests/unit/test_explicit_operator"; do
   [ "$(stat -c %Y "$b")" -ge "$ctime" ] || { echo "binary guard: $b is older than commit $head"; exit 1; }
done
# and up to date with the sources of this checkout (make -q: nothing to rebuild).
# MFEM_GPU is the GNU-make CUDA MFEM build that pff is compiled against
# (BUILD_NOTES.txt); without its config.mk, make -q would report a stale build.
MFEM_GPU=$WORK/pff_build_gpu/mfem-build-make
[ -f "$MFEM_GPU/config/config.mk" ] || { echo "binary guard: no $MFEM_GPU/config/config.mk"; exit 1; }
make -q -C "$PFF" MFEM_BUILD_DIR="$MFEM_GPU" \
     pff_driver pff_partition tests/unit/test_explicit_operator \
   || { echo "binary guard: binaries out of date with $SRC (rebuild first)"; exit 1; }

mkdir -p "$RUN"
cd "$RUN"
echo "$head" > COMMIT
cp "$0" job.sbatch 2>/dev/null || cp "$PFF/jobs/vista/pff_g1b_gh200_consistent.sbatch" job.sbatch
nvidia-smi 2>&1 | tee nvidia-smi.txt || true

rc=0
# ---- 0. unit test on cpu and cuda (one rank) ------------------------------------
for dev in cpu cuda; do
   echo "=== test_explicit_operator $dev"
   ibrun -n 1 -o 0 "$PFF/tests/unit/test_explicit_operator" $dev > "unit_$dev.log" 2>&1 || rc=1
   grep "passed," "unit_$dev.log" || tail -5 "unit_$dev.log"
done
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
if ! echo "$MESH_MD5  $MESH" | md5sum -c -; then
   echo "cube mesh missing or changed: skipping the cube runs"; rc=1
else
sed "s#^file = \"../mesh/spe_cube_d7p94_h0p3.msh\"#file = \"$MESH\"#" \
    "$PFF/spe_hftc/configs/$NAME3.toml" > "$NAME3.toml"
grep -q "^file = \"$MESH\"" "$NAME3.toml" || { echo "cube toml: mesh path not substituted"; rc=1; }
for np in 1 72; do
   t0=$(date +%s)
   if "$PFF/pff_partition" -m "$MESH" -np $np -o "$RUN/parts_np$np" > "partition_np$np.log" 2>&1; then
      echo "=== pff_partition np $np: $(( $(date +%s) - t0 )) s"
   else
      echo "=== pff_partition np $np FAILED"; tail -20 "partition_np$np.log"; rc=1
   fi
done
[ -d "$RUN/parts_np1" ]  && run cube_cuda1 1  cuda -c "$RUN/$NAME3.toml" -pm "$RUN/parts_np1"  -tf "$TF_3D"
[ -d "$RUN/parts_np72" ] && run cube_cpu72 72 cpu  -c "$RUN/$NAME3.toml" -pm "$RUN/parts_np72" -tf "$TF_3D"
fi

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
    if len(A) != len(B):
        print(f"{case}: ROW COUNT MISMATCH {len(A)} / {len(B)} (compared the common rows)")
    print(f"{case}: cuda1 (1 GH200) vs cpu72 (72 Grace cores, host CPU of the GPU node), {len(A)} / {len(B)} rows")
    for k in cols:
        scale = max(abs(float(r[k])) for r in A) or 1.0
        d = max(abs(float(a[k]) - float(b[k])) for a, b in zip(A, B))
        print(f"  {k:14s} max |diff| / max |ref| = {d / scale:.3e}")
EOF
rm -rf "$RUN/parts_np1" "$RUN/parts_np72"   # large; rebuilt per job
echo "finished $(date), rc=$rc"
exit $rc
