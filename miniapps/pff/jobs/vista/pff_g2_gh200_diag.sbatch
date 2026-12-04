#!/bin/bash
# pff G2 diagnostic on one Vista GH200 node (diagnostic, not a result): why
# test_device_damage failed 24/56 under -d cuda in job 1189118 (device A vs
# host A, O(1); b and the residual agreed). Runs only test_device_damage,
# which now also prints per case and assembly:
#   - host A x and device A x against each operator's R(x) - R(0);
#   - the device local matrix by cuSPARSE SpMV and by a host loop;
#   - at np 1, host K, device K, host A, device A entry by entry against a
#     hypre-free host reference P^T (K_l + M_l) P (nnz, diagonal-first rows,
#     first differing entries).
# Variants: -d cuda at np 1 and np 2, each plain and with CUDA_LAUNCH_BLOCKING=1;
# -d cuda at np 1 with hypre on the host (argv[2] hypre-host: separates hypre
# on the GPU from MFEM's kernels); -d cpu at np 1 as the control. No exit on a test failure: all logs are kept.
# Build: $WORK/pff_build_gpu (BUILD_NOTES.txt, env_gpu.sh).
# Submit from Vista: mkdir -p $SCRATCH/pff/logs && sbatch $WORK/pff_build_gpu/seas-mfem/miniapps/pff/jobs/vista/pff_g2_gh200_diag.sbatch
# Results: $SCRATCH/pff/g2_diag_<jobid> only.
#SBATCH -J pff_g2_diag
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 2
#SBATCH -t 00:15:00
#SBATCH -A EAR20006
#SBATCH -o /scratch/10024/zhaochun/pff/logs/%x_%j.out
#SBATCH -e /scratch/10024/zhaochun/pff/logs/%x_%j.err
set -eo pipefail   # -u after the module commands (Lmod reads unset variables)

SRC=$WORK/pff_build_gpu/seas-mfem
PFF=$SRC/miniapps/pff
RUN=$SCRATCH/pff/g2_diag_${SLURM_JOB_ID}
T=$PFF/tests/unit/test_device_damage

source "$WORK/pff_build_gpu/env_gpu.sh"
module list 2>&1
set -u

# ---- commit guard: run only a pushed, clean checkout --------------------------
head=$(git -C "$SRC" rev-parse HEAD)
[ -z "$(git -C "$SRC" status --porcelain --untracked-files=no)" ] || { echo "commit guard: tracked changes in $SRC"; git -C "$SRC" status --short; exit 1; }
git -C "$SRC" branch -r --contains "$head" | grep -q "origin/cdms" || { echo "commit guard: $head not on origin/cdms"; exit 1; }
echo "commit $head (clean, on origin/cdms)"
ctime=$(git -C "$SRC" log -1 --format=%ct)
[ "$(stat -c %Y "$T")" -ge "$ctime" ] || { echo "binary guard: $T is older than commit $head"; exit 1; }
MFEM_GPU=$WORK/pff_build_gpu/mfem-build-make
[ -f "$MFEM_GPU/config/config.mk" ] || { echo "binary guard: no $MFEM_GPU/config/config.mk"; exit 1; }
make -q -C "$PFF" MFEM_BUILD_DIR="$MFEM_GPU" tests/unit/test_device_damage \
   || { echo "binary guard: $T out of date with $SRC (rebuild first)"; exit 1; }

mkdir -p "$RUN"
cd "$RUN"
echo "$head" > COMMIT
cp "$0" job.sbatch 2>/dev/null || cp "$PFF/jobs/vista/pff_g2_gh200_diag.sbatch" job.sbatch
grep -E "^(MFEM_USE_CUDA|HYPRE_OPT|HYPRE_LIB)" "$MFEM_GPU/config/config.mk" | tee build_config.txt || true
hinc=$(sed -n 's/^HYPRE_OPT *= *.*-I\([^ ]*\).*/\1/p' "$MFEM_GPU/config/config.mk" | head -1)
grep -E "HYPRE_RELEASE_VERSION|HYPRE_USING_(CUDA|GPU|UNIFIED_MEMORY|DEVICE_MALLOC_ASYNC)" \
   "$hinc/HYPRE_config.h" 2>/dev/null | tee hypre_config.txt || echo "hypre config: no $hinc/HYPRE_config.h"
nvidia-smi 2>&1 | tee nvidia-smi.txt || true

run() {  # name np device hypre(gpu|hypre-host) [env...]
   local name=$1 np=$2 dev=$3 hyp=$4; shift 4
   echo "=== $name (np $np, -d $dev, $hyp $*)"
   env "$@" ibrun -n "$np" -o 0 "$T" "$dev" "$hyp" > "$name.log" 2>&1 && rc=0 || rc=$?
   echo "  exit $rc"; grep "passed," "$name.log" || tail -20 "$name.log"
}
run cpu_np1             1 cpu  default
run cuda_np1            1 cuda default
run cuda_np1_hyprehost  1 cuda hypre-host
run cuda_np1_block      1 cuda default CUDA_LAUNCH_BLOCKING=1
run cuda_np2            2 cuda default
run cuda_np2_block      2 cuda default CUDA_LAUNCH_BLOCKING=1
echo "=== FAILED lines and diagnostics, cuda_np1"
grep -E "hypre on the GPU|FAILED|diag:|hypre-free|      " cuda_np1.log | head -200 || true
echo "=== FAILED lines and diagnostics, cuda_np1_hyprehost"
grep -E "hypre on the GPU|hypre-host|FAILED|diag:|hypre-free|      " cuda_np1_hyprehost.log | head -100 || true
echo "done; logs in $RUN"
