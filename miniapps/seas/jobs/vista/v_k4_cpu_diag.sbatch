#!/bin/bash
#SBATCH -J v_k4_cpu_diag
#SBATCH -o v_k4_cpu_diag_%j.out
#SBATCH -e v_k4_cpu_diag_%j.err
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 144
#SBATCH -t 01:00:00
#SBATCH -A EAR24034
# Wave plan rev7, phase K4 on Vista: why a step on 144 ranks costs more than
# the one-rank cost says.  Job 1186540 (8472619a, node i617-011): N = 12,
# 144 ranks, 13.6 to 155.6 ms a step for p = 1 to 6, 10 to 23 ms above
# 1,152 tets times the one-rank cost at every order (the stiffness timer
# alone, largest over ranks: 13, 11, 11, 16, 24, 39 ms more), all in the
# stiffness timer (which holds the face-neighbour exchange); its N = 2 smoke took
# 32 ms a step at p = 1, the same smoke in job 1186482 (node i617-041)
# 0.029 ms.  Both jobs printed the Open MPI warning that /dev/knem is missing.
# This job measures; it changes no result.  Every run is
# seas_test_nitsche_p3 --bench-mf step, which prints per run the step, the
# stiffness, the halo wait and the stiffness less the halo wait (a rank's own
# work) as min, mean and max over the ranks (with the rank of the max, its
# elements and neighbour ranks), the steps one by one (min, median, max), an
# empty MPI_Barrier, and the cores the ranks sit on.
#
# THE NODE.  The two jobs ran on different nodes, so this job is submitted
# twice, once on each:  sbatch -w i617-011 ...  (slow in 1186540) and
# sbatch -w i617-041 ...  (fast in 1186482).  Slow again on i617-011 and
# fast on i617-041: the node (part [0] and the per-rank rows say what on
# it).  Slow on both or fast on both: not a fixed property of the node; the
# repeats [1] and [4] then show how it varies within a job.  A run on any
# other node cannot tell these apart.
#
#   [0] node     host, uptime, the busiest processes, NUMA layout, the Open
#                MPI components (pml, btl, smsc), where ibrun puts 144 ranks
#   [1] default  3 times: N = 2 (p = 1, 2), N = 12 p = 1, N = 12 p = 4, 144
#                ranks, each time first as before (ibrun -n 144 -o 0) and
#                then bound (plain ibrun), see BINDING below
#   [2] ranks    N = 12 p = 1 and p = 4 on 142, 72, 36 and 1 rank(s) (unbound)
#   [3] settings the three cases of [1] once under each of
#                OMPI_MCA_smsc=cma (no knem look-up),
#                OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm (shared memory, no UCX),
#                OMPI_MCA_pml=ucx (UCX named)
#                A setting this Open MPI refuses is reported, not a failure.
#   [4] default  the three cases of [1] once more, unbound and bound (drift
#                over the job)
#
# BINDING.  Job 1187470 (d5a0208d, i617-011) printed "cores a rank may run
# on 144 to 144" in every run: no rank was bound to a core.  The reason is
# in /usr/local/bin/ibrun (read 12-02): with -n/-o it exports
# OPENMPI_AFFINITY="--bind-to none" (line 658), without them it launches
# mpirun --map-by socket:PE=<cores per task> (line 760), which binds each
# rank to its cores.  So the bound runs here call ibrun with no -n/-o (all
# 144 tasks of the job).  Their line "cores a rank may run on" must then
# read 1 to 1 and "distinct cores in use 144 of 144"; a bound run that
# shows anything else makes the job FAIL (its timing proves nothing).
# How the result is read (fixed before the run; in job 1187470 about 3 of
# the 12 default runs were fast by themselves): for each of the four cases
# (N = 2 p = 1, N = 2 p = 2, N = 12 p = 1, N = 12 p = 4) take the smallest
# step time of its 8 runs.  The binding is the cause when all 4 bound runs
# of every case are within 1.5 times that smallest time with an empty
# MPI_Barrier under 1e-4 s, and at least one unbound run of the case is
# above 2 times.  Bound runs that stall as well: not the binding alone.
# Plain ibrun also places the ranks by socket (--map-by socket), so a mixed
# result cannot tell binding from placement; the report then says so.
# 142 ranks unbound (two cores left free) is run as a second lead.
# This test runs on i617-011, the node where the stalls were measured.
#
# The job exits 1 when the build, a default or bound run of [1], [2] or [4]
# fails, or a bound run is not bound one rank to one core.  Build and guard as v_k4_cpu_bench.sbatch (same commit rule, same
# HDF5).  Submit from miniapps/seas:  sbatch jobs/vista/v_k4_cpu_diag.sbatch
# A run stops after 300 s (600 s on 1 rank), so a run that hangs costs 5 min;
# many hanging runs would end the job at its 1 h limit with the logs kept.
# Time: build 85 s in job 1186540; its 144-rank runs took 8 to 28 s by its
# stdout; N = 12 p = 4 on 1 rank is about 2.8 s a step (165,888 tets at
# 1.67e-5 s), 140 s for 50 steps; 41 runs (job 1187470: 27 runs, "total 602 s" in its last line).

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NVPL_BLAS_NUM_THREADS=1 NVPL_LAPACK_NUM_THREADS=1
: "${SCRATCH:?v_k4_cpu_diag: SCRATCH is not set}"
: "${WORK:?v_k4_cpu_diag: WORK is not set}"
ROOT=$(cd "$SLURM_SUBMIT_DIR/../.." && pwd)              # submitted from miniapps/seas
DEPS_ROOT=${DEPS_ROOT:-$WORK/seas-gpu-deps}
HDF5_ROOT=${HDF5_ROOT:-$WORK/seas-gpu-dyn-deps}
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
OUT=$SCRATCH/wave_k4/v_k4_cpu_diag_$SLURM_JOB_ID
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
fail=0; notbound=""
# ---- [0] the node
{ echo "== uptime"; uptime
  echo "== busiest processes"; ps -eo pcpu,pmem,user,comm --sort=-pcpu | head -15
  echo "== numa"; numactl -H 2>&1 | head -12
  echo "== open mpi"; ompi_info 2>/dev/null | grep -E "MCA (pml|btl|smsc|mtl):" | cut -c1-120
  echo "== ibrun -n 144 -o 0: ranks per host"; ibrun -n 144 -o 0 hostname 2>/dev/null | sort | uniq -c
  echo "== plain ibrun, bindings reported by mpirun (first 6 lines)"
  MY_MPIRUN_OPTIONS="--report-bindings" timeout 120 ibrun hostname 2>&1 | grep -i -E "bound|bind" | head -6
  echo "== SLURM: $SLURM_JOB_NODELIST, tasks $SLURM_NTASKS, cpus on node ${SLURM_CPUS_ON_NODE:-?}"; } > "$OUT/node.txt" 2>&1
cat "$OUT/node.txt"

# run NAME MUST NRANKS ARGS...: one run of --bench-mf step, its log in
# $OUT/NAME.log.  MUST = 1: a failure fails the job; 0: it is reported only.
# NRANKS = bound: all tasks of the job through plain ibrun (ranks bound).
run () {
   local name=$1 must=$2 n=$3 t rc nb tmo=300
   shift 3
   t=$(date +%s)
   if [ "$n" = bound ]; then
      n=$SLURM_NTASKS
      timeout "$tmo" ibrun ./seas_test_nitsche_p3 --bench-mf step "$@" > "$OUT/$name.log" 2>&1
      rc=$?
      # every BENCH block of the run: one core per rank, all cores distinct
      nb=$(grep -a -c '^BENCH step' "$OUT/$name.log")
      if [ "$nb" = 0 ] || [ "$(grep -a -c "cores a rank may run on 1 to 1, distinct cores in use $n of $n ranks" "$OUT/$name.log")" != "$nb" ]; then
         echo "DIAG $name: NOT BOUND one rank to one core (see its 'ranks:' lines)"
         notbound="$notbound $name"; fail=1
      fi
   else
      [ "$n" = 1 ] && tmo=600
      timeout "$tmo" ibrun -n "$n" -o 0 ./seas_test_nitsche_p3 --bench-mf step "$@" > "$OUT/$name.log" 2>&1
      rc=$?
   fi
   echo "$name ($n rank(s)): exit $rc in $(( $(date +%s) - t )) s; $(grep -a '=== Summary' "$OUT/$name.log" | tail -1)"
   grep -a -E '^BENCH step|^  step:|^  split|^  over |^  ranks:' "$OUT/$name.log" | cut -c1-400 | sed 's/^/   /'
   grep -a -m1 -i 'knem' "$OUT/$name.log" | cut -c1-200 | sed 's/^/   warning: /'
   if [ "$rc" != 0 ] || grep -a -q 'FAILED:' "$OUT/$name.log"; then
      echo "DIAG $name: FAIL ($OUT/$name.log)"; tail -15 "$OUT/$name.log" | cut -c1-300
      [ "$must" = 1 ] && fail=1
   fi
}
# the three cases, TAG in the log names; NRK = 144 (unbound) or bound
cases () {
   local tag=$1 must=$2 nrk=${3:-144}
   run "${tag}_n2_p12" "$must" "$nrk" --n 2 --steps 50 --pmin 1 --pmax 2
   run "${tag}_n12_p1" "$must" "$nrk" --n 12 --steps 50 --pmin 1 --pmax 1
   run "${tag}_n12_p4" "$must" "$nrk" --n 12 --steps 50 --pmin 4 --pmax 4
}

# ---- [1] default, three times, unbound then bound
for R in 1 2 3; do cases "default$R" 1; cases "bound$R" 1 bound; done

# ---- [2] fewer ranks, the same mesh
for NRK in 142 72 36 1; do
   run "ranks${NRK}_n12_p1" 1 "$NRK" --n 12 --steps 50 --pmin 1 --pmax 1
   run "ranks${NRK}_n12_p4" 1 "$NRK" --n 12 --steps 50 --pmin 4 --pmax 4
done

# ---- [3] other Open MPI settings (each in a subshell, so nothing leaks)
( export OMPI_MCA_smsc=cma;                         cases smsc_cma 0 )
( export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm;     cases ob1_sm 0 )
( export OMPI_MCA_pml=ucx;                          cases pml_ucx 0 )

# ---- [4] default again, unbound then bound
cases default4 1
cases bound4 1 bound

echo "== uptime at the end: $(uptime)"
[ -z "$notbound" ] || echo "BOUND RUNS NOT BOUND:$notbound (their timings prove nothing about binding)"
echo "K4 CPU diagnostic: $([ $fail = 0 ] && echo DONE || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
exit $fail
