#!/bin/bash
#SBATCH -J h_w2_build
#SBATCH -o h_w2_build_%j.out
#SBATCH -e h_w2_build_%j.err
#SBATCH -p gpu
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 00:40:00
#SBATCH -A EAR24034

# Wave plan rev7, phases W1 and W2 on Horizon (one GB200 node, 4 GPUs): the
# first CUDA build of the wave driver and of the point-source load, in the
# clone it is submitted from ($ROOT, at its HEAD).  By default the job
# builds and stops (part [1]).  With RUN_GPU=1 it then runs both on the GPU
# against the host (parts [2] and [3]); the job exits 1 when any part
# failed.
#
#   [1] build    build_horizon.sh MODE=cuda, STAGE "hdf5 mfem seas":
#                seas_wave_prop_driver, seas_test_wave_prop and
#                seas_nitsche_dyn_driver.  The rupture driver is built
#                because the device loop of the load
#                (domain/point_source_load.hpp) is compiled into it through
#                domain/nitsche_wave_operator.hpp; it is not run here.
#                MFEM is configured in place; DEPS_ROOT (the CUDA PETSc of
#                $SCRATCH/seas-gpu-deps) is read, never built here.
#   [2] GD0c     (RUN_GPU=1 only) wave/configs/w1_box.toml (no source, smooth start field)
#                on the box mesh of the cloud gates (768 tets, written by
#                seas_test_wave_prop --write-mesh), 40 steps, p = 2 and 5,
#                matrix-free, on 1 rank and on 4 ranks (one GPU each):
#                --device cuda against --device cpu, final U and dU/dt,
#                relative difference <= 1e-12 (the bound of the cloud gate
#                GD0 on the debug device)
#   [3] GD1c     (RUN_GPU=1 only) the same with wave/configs/w2_box_source.toml (two point
#                sources, at rest): the bound of the cloud gate GD1; the
#                log of the cuda run must name both sources
#
# The host runs of [2] and [3] use the host cores of the GPU node: they are
# the reference of a comparison, not a timing.  No timing of this job is a
# result.
#
# Settings: jobs/horizon/h_dyn_env.sh, with DYN_HOME defaulting to $SCRATCH
# here, as in jobs/horizon/h_k4_bench.sbatch.  Output: $SCRATCH/wave_w2/.
#
#   cd <clone>/miniapps/seas && sbatch jobs/horizon/h_w2_build.sbatch
#   cd <clone>/miniapps/seas && sbatch --export=ALL,RUN_GPU=1 jobs/horizon/h_w2_build.sbatch
# Cost: 1 GB200 node x <= 40 min.  The build took 228 to 236 s in jobs
# 112334 and 112998 (other targets) and 1,074 s in an earlier build job
# (the figure quoted in the record of job 112334).  With RUN_GPU=1: 25
# program launches of 40 steps on 768 tets; a launch takes 1 to 8 s on the
# cloud host, its time on a Horizon node is not measured (the first GPU
# launch includes the CUDA start-up).

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
: "${SCRATCH:?h_w2_build: SCRATCH is not set}"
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
# the checkout must hold the W2 commit (the point-source load this job is for)
git -C "$ROOT" merge-base --is-ancestor 5d2be7bffbcf396319c22fc91779accb45e91fbb HEAD 2>/dev/null \
   || { echo "ERROR: $ROOT HEAD does not contain the W2 commit 5d2be7bf; pull first"; exit 2; }
SHA=$(git -C "$ROOT" rev-parse HEAD)
OUT=$SCRATCH/wave_w2/h_w2_build_$SLURM_JOB_ID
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
      SEAS_TARGETS="seas_wave_prop_driver seas_test_wave_prop seas_nitsche_dyn_driver" JOBS=72 \
      bash build_horizon.sh > "$OUT/build.log" 2>&1; then
   echo "BUILD: FAIL ($OUT/build.log)"; tail -60 "$OUT/build.log"; exit 1
fi
grep -q '^MFEM_USE_CUDA *= YES' config/config.mk || { echo "ERROR: $ROOT is not a CUDA build"; exit 2; }
git rev-parse HEAD > miniapps/seas/BUILD_COMMIT_CUDA
echo "BUILD: done at $SHA in $(( $(date +%s) - TB )) s"

cd "$ROOT/miniapps/seas" || exit 2
d1_gh_modules

if [ "${RUN_GPU:-0}" != 1 ]; then
   ls -la seas_wave_prop_driver seas_test_wave_prop seas_nitsche_dyn_driver || fail=1
   echo "W2 build check (build only, RUN_GPU not set): $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
   exit $fail
fi

# ---- [2], [3] the GPU against the host
STEPS=40
TOL=1e-12
MESH=$OUT/box.mesh
ibrun -n 1 -o 0 ./seas_test_wave_prop --write-mesh "$MESH" --n 2 > "$OUT/mesh.log" 2>&1 \
   || { echo "MESH: FAIL ($OUT/mesh.log)"; tail -20 "$OUT/mesh.log"; exit 1; }
echo "mesh: $(tail -1 "$OUT/mesh.log")"

# drv NP TAG DECK DEVICE P: one driver run, log $OUT/TAG.log, final state $OUT/TAG*
drv () {
   local np=$1 tag=$2 deck=$3 dev=$4 p=$5 rc t
   t=$(date +%s)
   ibrun -n "$np" -o 0 ./seas_wave_prop_driver --config "$deck" --mesh "$MESH" --order "$p" \
         --matrix-free 1 --device "$dev" --max-steps "$STEPS" --dump-final "$OUT/$tag" \
         --commit "$SHA" > "$OUT/$tag.log" 2>&1
   rc=$?
   echo "   $tag ($np rank(s), $dev): exit $rc in $(( $(date +%s) - t )) s; $(grep -a -m1 'Device configuration' "$OUT/$tag.log" | cut -c1-160)"
   return $rc
}
# gpu_pair GATE DECK NAME: p = 2, 5 on 1 and 4 ranks, cuda against cpu
gpu_pair () {
   local gate=$1 deck=$2 name=$3 np p tag out rc
   for np in 1 4; do
      if [ "$np" -gt "$NGPU" ]; then echo "$gate ${name} np$np: NOT RUN ($NGPU GPU(s) on this node)"; fail=1; continue; fi
      for p in 2 5; do
         tag="${name}_p${p}_np${np}"
         drv "$np" "cpu_$tag" "$deck" cpu "$p" || { echo "$gate $tag: FAIL (host run, $OUT/cpu_$tag.log)"; tail -15 "$OUT/cpu_$tag.log" | cut -c1-300; fail=1; continue; }
         drv "$np" "cuda_$tag" "$deck" cuda "$p" || { echo "$gate $tag: FAIL (cuda run, $OUT/cuda_$tag.log)"; tail -15 "$OUT/cuda_$tag.log" | cut -c1-300; fail=1; continue; }
         # the path each run took, read from its own log
         grep -a -q "device step: yes" "$OUT/cuda_$tag.log" && grep -a 'Device configuration' "$OUT/cuda_$tag.log" | grep -q cuda \
            || { echo "$gate $tag: FAIL (the cuda run did not take the device step on cuda)"; fail=1; }
         grep -a -q "device step: no" "$OUT/cpu_$tag.log" \
            || { echo "$gate $tag: FAIL (the host run is not a host run)"; fail=1; }
         if [ "$gate" = GD1c ]; then
            grep -a -q "point source 1: .*held by 1 element(s)" "$OUT/cuda_$tag.log" \
               && grep -a -q "point source 2: .*held by 48 element(s)" "$OUT/cuda_$tag.log" \
               || { echo "$gate $tag: FAIL (the cuda log does not name both sources)"; fail=1; }
         fi
         out=$(ibrun -n "$np" -o 0 ./seas_test_wave_prop --compare "$OUT/cpu_$tag" "$OUT/cuda_$tag" --tol "$TOL" 2>&1)
         rc=$?
         echo "$gate $tag: $([ $rc = 0 ] && echo PASS || echo FAIL) $(echo "$out" | grep -a '^compare' | sed 's/^compare [^ ]* [^ ]* //')"
         [ $rc = 0 ] || { echo "$out" | tail -5 | cut -c1-300; fail=1; }
      done
   done
}
gpu_pair GD0c wave/configs/w1_box.toml w1
gpu_pair GD1c wave/configs/w2_box_source.toml w2

echo "W2 build and GPU checks: $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
exit $fail
