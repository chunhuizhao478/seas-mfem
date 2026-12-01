#!/bin/bash
#SBATCH -J h_k4_bench
#SBATCH -o h_k4_bench_%j.out
#SBATCH -e h_k4_bench_%j.err
#SBATCH -p gpu
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 03:00:00
#SBATCH -A EAR24034

# Wave plan rev7, phase K4 on Horizon (one GB200 node, 4 GPUs): the GPU half
# of the order benchmark (section 5.7), what a step costs at each order.
# seas_test_nitsche_p3 --bench-mf step: a box of 96 n^3 tetrahedra with
# absorbing faces all round, the matrix-free operator and the device step,
# a plane S wave as the field, STEPS steps after the first.  Per order it
# prints the set-up times (operator object, projection, first step with the
# build of the matrix-free operator and the mass inverse), the seconds per
# step and per element step with their split (stiffness, damping, mass
# inverse), and the memory (host peak resident, GPU in use at the end; the
# job also samples nvidia-smi).  One process per order, so that a peak
# belongs to that order.  Every part runs; the job exits 1 when any failed.
#
#   [1] build    as h_k3_optin.sbatch [1], with seas_test_nitsche_p3
#   [2] smoke    N = 2 (768 tets), p = 1 to 6, 4 GPUs, 5 steps: every order
#                starts and steps before the long runs
#   [3] bench    N = ${N:-12} (165,888 tets at 12, near the 187,346 of the
#                TPV205 1000 m mesh of jobs 112334 and 112998), p = 1 to 6,
#                4 ranks on 4 GPUs; then N1 = ${N1:-8} (49,152 tets at 8) on
#                1 rank and 1 GPU, which is about the 41,472 tets a GPU
#                holds in the 4-rank runs
#
# The error half of K4 (the plane-wave error against the nodes per
# wavelength, --bench-mf periodic) does not depend on the device and its
# error check runs on the host: it is not part of this job.
#
# Settings and output as h_k3_build.sbatch: jobs/horizon/h_dyn_env.sh with
# DYN_HOME defaulting to $SCRATCH; output in $SCRATCH/wave_k4/.
#
#   cd <clone>/miniapps/seas && sbatch jobs/horizon/h_k4_bench.sbatch
# Cost: 1 GB200 node x <= 3 h.  Timed in jobs 112334 and 112998: build 228
# to 236 s; the first step of the TPV205 1000 m driver runs (187,346 tets,
# with a fault and damping) 89, 272, 720 and 1,804 to 1,825 s at p = 3 to 6.
# If the box's first step costs the same per tetrahedron, part [3] is about
# (89 + 272 + 720 + 1,825) x (165,888 + 49,152) / 187,346 = 3,300 s plus
# p = 1, 2 and the steps if the 1-rank runs set up as fast per tetrahedron
# as 4 ranks do, and (89 + 272 + 720 + 1,825) x (165,888 + 4 x 49,152) /
# 187,346 = 5,600 s if a rank sets up at a fixed rate; with the build at
# most about 6,100 s.  The box's own set-up measured in the cloud (host, 4
# ranks, 768 tets, p = 6: operator object 0.34 s and first step 0.29 s)
# scales to about 135 s at 165,888 tets, far below that; if the job
# confirms it, the set-up time of the TPV205 runs lies outside the
# matrix-free operator.  Whether the box pays that
# set-up is what the job measures.

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
: "${SCRATCH:?h_k4_bench: SCRATCH is not set}"
export DYN_HOME="${DYN_HOME:-$SCRATCH}"
source "${SLURM_SUBMIT_DIR}/jobs/horizon/h_dyn_env.sh" || exit 1
ROOT=$(cd "$SLURM_SUBMIT_DIR/../.." && pwd)              # submitted from miniapps/seas
# shellcheck source=../vista/d1_env.sh
source "$ROOT/miniapps/seas/jobs/vista/d1_env.sh"
T0=$(date +%s)

# Other jobs of this user in this clone (they would build or run on the
# same tree)
Q=$(squeue -h -u "$USER" -o "%i %E %Z") || { echo "ERROR: squeue failed"; exit 2; }
OTHERS=$(awk -v me="$SLURM_JOB_ID" -v r="$ROOT" '$1 != me && index($2, ":" me "(") == 0 && (($3 == r) || index($3, r "/") == 1) {print $1}' <<< "$Q" | tr '\n' ' ')
[ -z "$OTHERS" ] || { echo "ERROR: jobs $OTHERS are queued or running in $ROOT; use another clone or wait"; exit 2; }

d1_guard "$ROOT"
[ "$(git -C "$ROOT" rev-parse HEAD)" = "$(git -C "$ROOT" rev-parse '@{u}' 2>/dev/null)" ] \
   || { echo "ERROR: $ROOT HEAD is not its upstream; pull first"; exit 2; }
SHA=$(git -C "$ROOT" rev-parse HEAD)
OUT=$SCRATCH/wave_k4/h_k4_bench_$SLURM_JOB_ID
mkdir -p "$OUT" || exit 2
echo "job $SLURM_JOB_ID on $(hostname), $(date -u +%FT%TZ); checkout $ROOT at $SHA"
[ -d "$DEPS_ROOT" ] || { echo "ERROR: no $DEPS_ROOT (the CUDA PETSc); this job does not build it"; exit 2; }

fail=0
d1_gh_modules
NGPU=$(nvidia-smi -L | grep -c '^GPU ')
{ echo "job $SLURM_JOB_ID on $(hostname), $(date -u +%FT%TZ), commit $SHA ($ROOT)"
  echo "modules: $(module -t list 2>&1 | tr '\n' ' ')"
  nvidia-smi --query-gpu=name,compute_mode,driver_version,memory.total --format=csv,noheader; } | tee "$OUT/RUN_INFO.txt"

# ---- [1] the build
cd "$ROOT" || exit 2
rm -f miniapps/seas/BUILD_COMMIT_CUDA
TB=$(date +%s)
if ! MODE=cuda GPU_ARCH="$GPU_ARCH" STAGE="hdf5 mfem seas" WITH_HDF5=1 \
      DEPS_ROOT="$DEPS_ROOT" HDF5_ROOT="$HDF5_ROOT" \
      PROVENANCE_FILE="$OUT/build_provenance_cuda.txt" \
      SEAS_TARGETS="seas_test_nitsche_p3" JOBS=72 \
      bash build_horizon.sh > "$OUT/build.log" 2>&1; then
   echo "BUILD: FAIL ($OUT/build.log)"; tail -40 "$OUT/build.log"; exit 1
fi
grep -q '^MFEM_USE_CUDA *= YES' config/config.mk || { echo "ERROR: $ROOT is not a CUDA build"; exit 2; }
git rev-parse HEAD > miniapps/seas/BUILD_COMMIT_CUDA
echo "BUILD: done at $SHA in $(( $(date +%s) - TB )) s"

cd "$ROOT/miniapps/seas" || exit 2
d1_gh_modules

# ---- [2], [3] the step benchmark
N=${N:-12}
N1=${N1:-8}
STEPS=${STEPS:-50}
# bench NAME NRANKS ARGS...: one run, its log in $OUT/NAME.log; sets rc
bench () {
   local name=$1 n=$2 t
   shift 2
   t=$(date +%s)
   nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > "$OUT/$name.gpu_mem.csv" 2>/dev/null &
   SMI=$!
   ibrun -n "$n" -o 0 ./seas_test_nitsche_p3 --bench-mf step --device cuda "$@" > "$OUT/$name.log" 2>&1
   rc=$?
   kill "$SMI" 2>/dev/null; wait "$SMI" 2>/dev/null
   echo "$name ($n rank(s)): exit $rc in $(( $(date +%s) - t )) s; $(grep -a '=== Summary' "$OUT/$name.log" | tail -1)"
   grep -a -A5 '^BENCH step' "$OUT/$name.log" | cut -c1-500 | sed 's/^/   /'
   echo "   peak GPU memory (MiB, sampled every 5 s, largest over the GPUs): $(awk -F', *' '$2 > m {m = $2} END {print m + 0}' "$OUT/$name.gpu_mem.csv")"
   if [ "$rc" != 0 ] || ! grep -a -q 'device step on' "$OUT/$name.log" || grep -a -q 'FAILED:' "$OUT/$name.log"; then
      echo "BENCH $name: FAIL ($OUT/$name.log)"; tail -15 "$OUT/$name.log" | cut -c1-300; fail=1
   fi
}
if [ "$NGPU" -lt 4 ]; then
   echo "BENCH: NOT RUN ($NGPU GPU(s) on this node)"; fail=1
else
   bench smoke_np4 4 --n 2 --steps 5 --pmin 1 --pmax 6
   for P in 1 2 3 4 5 6; do
      bench "bench_n${N}_p${P}_np4" 4 --n "$N" --steps "$STEPS" --pmin "$P" --pmax "$P"
   done
   for P in 1 2 3 4 5 6; do
      bench "bench_n${N1}_p${P}_np1" 1 --n "$N1" --steps "$STEPS" --pmin "$P" --pmax "$P"
   done
fi

echo "K4 step benchmark: $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
exit $fail
