#!/bin/bash
# pff G1 GPU test on one Vista GH200 node: explicit elastodynamics without damage
# (-fd), CPU vs CUDA on the same binary and the same node.
#   1. test_explicit_operator on cpu and on cuda (device kernels on the GPU).
#   2. spe_hftc 2D section (section_homog_eta0p45_absorb.toml), -fd, lumped and
#      consistent mass: 1 rank -d cpu vs 1 rank -d cuda; the step CSVs are compared
#      column by column (expect agreement to round-off, not bitwise: GPU reductions
#      sum in a different order).
#   3. Timing: the same -fd runs on 72 Grace cores (-d cpu, np 72) vs 1 GPU.
# TF = end time [s] (default 1e-4: ~2.6k lumped / ~4.3k consistent steps).
# Build: $WORK/pff_build_gpu (BUILD_NOTES.txt; env_gpu.sh: gcc 14.2, cuda 12.8,
# CUDA-aware openmpi 5.0.7, hypre 2.33.0 CUDA, MFEM make build nvcc sm_90).
# Submit from Vista: mkdir -p $SCRATCH/pff/logs && sbatch $WORK/pff_build_gpu/seas-mfem/miniapps/pff/jobs/vista/pff_g1_gh200_test.sbatch
# Results: $SCRATCH/pff/g1_gh200_<jobid> only.
#SBATCH -J pff_g1_gh200
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 72
#SBATCH -t 00:45:00
#SBATCH -A EAR20006
#SBATCH -o /scratch/10024/zhaochun/pff/logs/%x_%j.out
#SBATCH -e /scratch/10024/zhaochun/pff/logs/%x_%j.err
set -eo pipefail   # -u after the module commands (Lmod reads unset variables)

SRC=$WORK/pff_build_gpu/seas-mfem
PFF=$SRC/miniapps/pff
CFG=$PFF/spe_hftc/configs/section_homog_eta0p45_absorb.toml
TF=${TF:-1e-4}
RUN=$SCRATCH/pff/g1_gh200_${SLURM_JOB_ID}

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
cp "$0" job.sbatch 2>/dev/null || cp "$PFF/jobs/vista/pff_g1_gh200_test.sbatch" job.sbatch
nvidia-smi 2>&1 | tee nvidia-smi.txt || true
echo "LD_LIBRARY_PATH=$LD_LIBRARY_PATH"

# ---- 1. unit test on cpu and cuda (one rank) ------------------------------------
rc=0
for dev in cpu cuda; do
   echo "=== test_explicit_operator $dev"
   ibrun -n 1 -o 0 "$PFF/tests/unit/test_explicit_operator" $dev > "unit_$dev.log" 2>&1 || rc=1
   tail -1 "unit_$dev.log"
done

# ---- 2./3. section -fd: 1 rank cpu, 1 rank cuda, 72 ranks cpu --------------------
run() {   # run <tag> <np> <device> <mass>
   local tag=$1 np=$2 dev=$3 mass=$4
   echo "=== $tag: np $np, -d $dev, -mass $mass, -tf $TF"
   local t0=$(date +%s.%N)
   ibrun -n "$np" -o 0 "$PFF/pff_driver" -c "$CFG" -fd -tf "$TF" -mass "$mass" -d "$dev" \
         -o "$RUN/$tag" > "$tag.log" 2>&1 || { echo "  FAILED (see $tag.log)"; tail -30 "$tag.log"; rc=1; return 0; }
   local t1=$(date +%s.%N)
   grep -E "^Device configuration|^done:" "$tag.log" | sed 's/^/  /'
   echo "  wall $(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.1f", b - a}') s (incl. setup)"
}
for mass in lumped consistent; do
   run "${mass}_cpu1"  1  cpu  "$mass"
   run "${mass}_cuda1" 1  cuda "$mass"
   run "${mass}_cpu72" 72 cpu  "$mass"
done

# ---- compare the step CSVs: cuda vs cpu (1 rank), cpu72 vs cpu1 --------------------
python3 - "$RUN" <<'EOF'
import csv, glob, sys
run = sys.argv[1]
def load(tag):
    f = glob.glob(f"{run}/{tag}/*.csv")
    return list(csv.DictReader(open(f[0]))) if f else None
cols = ["kinetic", "elastic", "external_work", "damping_work", "v_max", "energy_error", "mass_damping_work"]
for mass in ["lumped", "consistent"]:
    ref = load(f"{mass}_cpu1")
    for other in ["cuda1", "cpu72"]:
        B = load(f"{mass}_{other}")
        if ref is None or B is None:
            print(f"{mass} {other}: missing CSV"); continue
        print(f"{mass}: {other} vs cpu1, {len(ref)} / {len(B)} rows")
        for k in cols:
            if k not in ref[0]: continue
            scale = max(abs(float(r[k])) for r in ref) or 1.0
            d = max(abs(float(a[k]) - float(b[k])) for a, b in zip(ref, B))
            print(f"  {k:18s} max |diff| / max |ref| = {d / scale:.3e}")
EOF
echo "finished $(date), rc=$rc"
exit $rc
