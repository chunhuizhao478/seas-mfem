#!/bin/bash
#SBATCH -J v_k4_cpu_bench
#SBATCH -o v_k4_cpu_bench_%j.out
#SBATCH -e v_k4_cpu_bench_%j.err
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 144
#SBATCH -t 04:00:00
#SBATCH -A EAR24034

# Wave plan rev7, phase K4 on Vista (one Grace-Grace CPU node, 144 cores):
# the CPU half of the order benchmark (section 5.7), with
# seas_test_nitsche_p3 --bench-mf (tests/verification/test_nitsche_p3.cpp).
# Every part runs; the job exits 1 when any failed.
#
#   [1] build    build_horizon.sh MODE=cpu WITH_HDF5=1, STAGE "hdf5 mfem
#                seas" (the script's own modules: gcc/13.2.0 openmpi/5.0.11
#                nvpl/26.9 cmake/3.31.5), target seas_test_nitsche_p3: the
#                build line of the Horizon job h_k4_bench.sbatch, because
#                the SEAS Makefile links HDF5 into this target (job 1185749
#                was built without it and stopped at "cannot find -lhdf5").
#                MFEM is configured in place in the clone it is submitted
#                from; the CPU PETSc of DEPS_ROOT ($WORK/seas-gpu-deps) is
#                read, never built here (the job stops if it is missing).
#                Parallel HDF5 1.14.6 for this CPU stack is built once into
#                HDF5_ROOT/hdf5-1.14.6-cpu (HDF5_ROOT = $WORK/seas-gpu-dyn-deps,
#                next to its hdf5-1.14.6-cuda, which is not touched) from the
#                tarball already in HDF5_ROOT/downloads (sha256 checked by
#                build_horizon.sh; nothing is downloaded by this job), and
#                reused when it is there.  BUILD_ONLY=1 (sbatch
#                --export=ALL,BUILD_ONLY=1) stops after this part and the
#                smoke of part [2]: the test build of a new stack.
#   [2] smoke    --bench-mf step, N = 2, p = 1 to 6, 144 ranks, 5 steps
#   [3] step     what a step costs: N = ${N:-12} (165,888 tets at 12, the box
#                of the Horizon job h_k4_bench.sbatch), p = 1 to 6, 144
#                ranks (one per core), one process set per order; then
#                N1 = ${N1:-2} (768 tets; a rank holds 1,152 above) on 1 rank.
#                Memory: the cloud run on the cpu device (768 tets, 4 ranks)
#                peaked at 216 to 401 KB per tet at p = 6, which is 34 to
#                63 GiB at N = 12, under the 118.8 GiB a gg node commits;
#                N = 16 (79 to 147 GiB) would not fit at p = 6.
#   [4] error    what a step buys: --bench-mf periodic, a periodic cube of
#                24 NP^3 tets, NP = ${NP:-6} (5,184 tets), 2 to 6 wavelengths
#                in the box, at 0.9 of the stable step, after 5, 20 and 40
#                periods, p = 1 to 6, 144 ranks; and p = 4 to 6 after 5
#                periods at 0.45 of the stable step (the time error)
#                STEP_ONLY=1 (sbatch --export=ALL,STEP_ONLY=1) stops after
#                part [3]: the step table alone (the error of part [4] does
#                not depend on how the ranks are placed).
#
# BINDING.  Job 1186540 (8472619a) launched every run as "ibrun -n N -o 0".
# With -n/-o, /usr/local/bin/ibrun on Vista starts mpirun with --bind-to
# none, and on 144 unbound ranks the steps stall in MPI waits: its 144-rank
# step times were 10 to 23 ms above 1,152 tets times the one-rank cost.
# Job 1188823 (f6b539c8, node i617-011) ran the same cases through plain
# ibrun (mpirun --map-by socket:PE=1: ranks placed by socket and one rank
# bound to one core): N = 12 p = 1 took 0.66 to 0.73 ms a step against 6.8
# to 32 ms unbound, p = 4 22.2 ms against 25.7 to 38.7 ms.  That job shows
# that the plain-ibrun launch removes the stalls; it cannot tell the binding
# from the placement by socket.  So the full-node runs here go through
# plain ibrun and are checked to be bound; the 1-rank runs keep -n 1 -o 0.
#
# Output: $SCRATCH/wave_k4/v_k4_cpu_bench_<jobid>/.
#   cd <clone>/miniapps/seas && sbatch jobs/vista/v_k4_cpu_bench.sbatch
# Cost: 1 gg node x <= 4 h (0.33 SU per node-hour).  Time, scaled from the
# cloud runs (4 cores of another machine, so a rough bound only): part [4]
# at p = 6, 3 wavelengths, 20 periods took 355 s there on 648 tets; here
# 8 times the tets and 2 times the steps on 36 times the cores is about
# 160 s for that case if a Grace core is as fast.  The steps go as 1/m, so
# the four wavelength counts weigh 3.75 times the m = 3 case: p = 6 over
# 5, 20 and 40 periods is about 1,950 s plus 200 s at 0.45 of the step, and
# all of part [4] about 1 h.  With 36 tets per rank the parallel overhead
# makes this a floor.  Parts [2] and [3] are short if
# the set-up measured in the cloud (0.6 s at p = 6 on 768 tets) scales with
# the tets.  The parts run in the order above, so a time-out loses the
# longest error cases only.

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NVPL_BLAS_NUM_THREADS=1 NVPL_LAPACK_NUM_THREADS=1
: "${SCRATCH:?v_k4_cpu_bench: SCRATCH is not set}"
: "${WORK:?v_k4_cpu_bench: WORK is not set}"
ROOT=$(cd "$SLURM_SUBMIT_DIR/../.." && pwd)              # submitted from miniapps/seas
DEPS_ROOT=${DEPS_ROOT:-$WORK/seas-gpu-deps}
HDF5_ROOT=${HDF5_ROOT:-$WORK/seas-gpu-dyn-deps}
BUILD_ONLY=${BUILD_ONLY:-0}
T0=$(date +%s)

# no other job of this user in this clone (it would build or run on the same tree)
Q=$(squeue -h -u "$USER" -o "%i %Z") || { echo "ERROR: squeue failed"; exit 2; }
OTHERS=$(awk -v me="$SLURM_JOB_ID" -v r="$ROOT" '$1 != me && (($2 == r) || index($2, r "/") == 1) {print $1}' <<< "$Q" | tr '\n' ' ')
[ -z "$OTHERS" ] || { echo "ERROR: jobs $OTHERS are queued or running in $ROOT; use another clone or wait"; exit 2; }

# the repository's guard (CLAUDE.md): a pushed commit, a clean tree
cd "$ROOT" || exit 2
for i in 1 2 3 4; do
   git fetch -q origin && break
   [ "$i" = 4 ] && { echo "ERROR: git fetch failed"; exit 2; }
   sleep $(( 5 + RANDOM % 20 ))
done
[ -z "$(git status --porcelain --untracked-files=no)" ] \
   || { echo "ERROR: uncommitted changes in $ROOT"; git status --short; exit 2; }
[ -n "$(git branch -r --contains HEAD)" ] \
   || { echo "ERROR: HEAD $(git rev-parse --short HEAD) is not on GitHub"; exit 2; }
[ "$(git rev-parse HEAD)" = "$(git rev-parse '@{u}' 2>/dev/null)" ] \
   || { echo "ERROR: $ROOT HEAD is not its upstream; pull first"; exit 2; }
SHA=$(git rev-parse HEAD)
echo "commit $SHA"
OUT=$SCRATCH/wave_k4/v_k4_cpu_bench_$SLURM_JOB_ID
mkdir -p "$OUT" || exit 2
ls -d "$DEPS_ROOT"/petsc-*-cpu > /dev/null 2>&1 \
   || { echo "ERROR: no CPU PETSc in $DEPS_ROOT; this job does not build it"; exit 2; }
{ [ -f "$HDF5_ROOT/hdf5-1.14.6-cpu/include/hdf5.h" ] && [ -f "$HDF5_ROOT/hdf5-1.14.6-cpu/lib/libhdf5.settings" ]; } || [ -f "$HDF5_ROOT/downloads/hdf5-1.14.6.tar.gz" ] \
   || { echo "ERROR: no CPU HDF5 and no hdf5-1.14.6.tar.gz in $HDF5_ROOT; this job does not download it"; exit 2; }

# ---- [1] the build
TB=$(date +%s)
if ! MODE=cpu STAGE="hdf5 mfem seas" WITH_HDF5=1 \
      DEPS_ROOT="$DEPS_ROOT" HDF5_ROOT="$HDF5_ROOT" \
      PROVENANCE_FILE="$OUT/build_provenance_cpu.txt" \
      SEAS_TARGETS="seas_test_nitsche_p3" JOBS=72 \
      bash build_horizon.sh > "$OUT/build.log" 2>&1; then
   echo "BUILD: FAIL ($OUT/build.log)"; tail -40 "$OUT/build.log"; exit 1
fi
grep -q '^MFEM_USE_CUDA *= NO' config/config.mk || { echo "ERROR: $ROOT is not a CPU build"; exit 2; }
grep -q '^MFEM_USE_HDF5 *= YES' config/config.mk || { echo "ERROR: $ROOT is built without HDF5"; exit 2; }
echo "BUILD: done at $SHA in $(( $(date +%s) - TB )) s"
module load gcc/13.2.0 openmpi/5.0.11 nvpl/26.9 cmake/3.31.5
{ echo "job $SLURM_JOB_ID on $(hostname), $(date -u +%FT%TZ), commit $SHA ($ROOT)"
  echo "modules: $(module -t list 2>&1 | tr '\n' ' ')"
  lscpu | grep -E 'Model name|^CPU\(s\)|Thread|Socket'; } | tee "$OUT/RUN_INFO.txt"

cd "$ROOT/miniapps/seas" || exit 2
fail=0
# bench NAME NRANKS ARGS...: one run of --bench-mf, its log in $OUT/NAME.log.
# A run on all tasks of the job goes through plain ibrun, which binds one
# rank to one core; "ibrun -n N -o 0" leaves the ranks unbound (see BINDING
# in the header) and is used for the runs on fewer ranks only.  Every BENCH
# step block of a full-node step run must print one core per rank and all
# cores distinct, or the run fails (its timing is not the cost of the code);
# a step run with no BENCH block fails the same way.  Step runs stop after
# 600 s (the longest in job 1186540 took 28 s by its stdout).
bench () {
   local name=$1 n=$2 t rc nb tmo=""
   shift 2
   [ "$1" = step ] && tmo="timeout 600"      # a step run that hangs costs 10 min
   t=$(date +%s)
   if [ "$n" = "$NR" ]; then
      $tmo ibrun ./seas_test_nitsche_p3 --bench-mf "$@" > "$OUT/$name.log" 2>&1
      rc=$?
      if [ "$1" = step ]; then
         nb=$(grep -a -c '^BENCH step' "$OUT/$name.log")
         if [ "$nb" = 0 ] || [ "$(grep -a -c "cores a rank may run on 1 to 1, distinct cores in use $n of $n ranks" "$OUT/$name.log")" != "$nb" ]; then
            echo "BENCH $name: NOT BOUND one rank to one core (see its 'ranks:' lines)"; fail=1
         fi
      fi
   else
      $tmo ibrun -n "$n" -o 0 ./seas_test_nitsche_p3 --bench-mf "$@" > "$OUT/$name.log" 2>&1
      rc=$?
   fi
   echo "$name ($n rank(s)): exit $rc in $(( $(date +%s) - t )) s; $(grep -a '=== Summary' "$OUT/$name.log" | tail -1)"
   grep -a -A5 '^BENCH step' "$OUT/$name.log" | cut -c1-500 | sed 's/^/   /'
   grep -a -E '^  over |^  ranks:' "$OUT/$name.log" | cut -c1-400 | sed 's/^/   /'
   grep -a '^BENCH periodic' "$OUT/$name.log" | cut -c1-300 | sed 's/^/   /'
   if [ "$rc" != 0 ] || grep -a -q 'FAILED:' "$OUT/$name.log"; then
      echo "BENCH $name: FAIL ($OUT/$name.log)"; tail -15 "$OUT/$name.log" | cut -c1-300; fail=1
   fi
}
N=${N:-12}; N1=${N1:-2}; NP=${NP:-6}; STEPS=${STEPS:-50}
NR=${SLURM_NTASKS:-144}
STEP_ONLY=${STEP_ONLY:-0}

# ---- [2] smoke
bench smoke "$NR" step --n 2 --steps 5 --pmin 1 --pmax 6
if [ "$BUILD_ONLY" = 1 ]; then
   echo "K4 CPU build check (BUILD_ONLY=1): $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
   exit $fail
fi

# ---- [3] what a step costs
for P in 1 2 3 4 5 6; do
   bench "step_n${N}_p${P}_np$NR" "$NR" step --n "$N" --steps "$STEPS" --pmin "$P" --pmax "$P"
done
for P in 1 2 3 4 5 6; do
   bench "step_n${N1}_p${P}_np1" 1 step --n "$N1" --steps "$STEPS" --pmin "$P" --pmax "$P"
done

if [ "$STEP_ONLY" = 1 ]; then
   echo "K4 CPU benchmark, step part only (STEP_ONLY=1): $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
   exit $fail
fi

# ---- [4] what a step buys (shortest cases first)
for PER in 5 20 40; do
   for P in 1 2 3 4 5 6; do
      bench "periodic_n${NP}_p${P}_per$PER" "$NR" periodic --n "$NP" --waves 2,3,4,6 --cfl 0.9 \
            --periods "$PER" --pmin "$P" --pmax "$P"
   done
   if [ "$PER" = 5 ]; then
      for P in 4 5 6; do
         bench "periodic_n${NP}_p${P}_per5_half" "$NR" periodic --n "$NP" --waves 2,3 --cfl 0.45 \
               --periods 5 --pmin "$P" --pmax "$P"
      done
   fi
done

echo "K4 CPU benchmark: $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
exit $fail
