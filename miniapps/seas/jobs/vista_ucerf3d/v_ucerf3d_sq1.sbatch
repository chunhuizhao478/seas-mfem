#!/bin/bash
#SBATCH -J v_ucerf3d_sq1
#SBATCH -o v_ucerf3d_sq1_%j.out
#SBATCH -e v_ucerf3d_sq1_%j.err
#SBATCH -p gg
#SBATCH -N 4
#SBATCH -n 576
#SBATCH -t 04:00:00
#SBATCH -A EAR20006

# UCERF 3-D plan rev5, Q1.5, check S-Q1 on a CPU cluster (4 Vista gg nodes,
# 576 ranks): 50 QD steps of 3D BP5 on the 1000 m mesh, p = 1 and p = 2, with
# the volume stage solve by PCG (aux_h1, projection guess, stage operators)
# against MUMPS, both on all ranks of the job.
# Nodes and ranks are those of jobs/fd_cycle/vista_p2_1800yr.sbatch, the one
# configuration in which MUMPS at p = 2 on this mesh has run on Vista (job
# 1086777; a node refuses more than 118.8 GiB committed).  MUMPS memory at
# p = 2 is not measured: at p = 1 (0.75 M DOFs) 4 ranks peak near 15 GB in
# the cloud; roughly (30/12)^2 times that, 75 to 100 GB, plus the ranks'
# own share, which does not fit one node safely.  The GPU half is
# jobs/horizon/h_ucerf3d_sq1.sbatch.
#
# From miniapps/seas of the clone
# ($WORK/seas-mfem-fully-dynamic-fault-opening-3d), at a pushed commit,
# clean tree:
#   sbatch --export=ALL,PART=build jobs/vista_ucerf3d/v_ucerf3d_sq1.sbatch
#   sbatch jobs/vista_ucerf3d/v_ucerf3d_sq1.sbatch
#   (PART=build|run|all, default all: "build" stops after the build and a
#    check of the launcher line "ibrun -n <ranks>", "run" needs the binary a
#    build job made at this code)
#
# Steps:
#   1. (build, all) build_vista.sh STAGE="deps mfem" (PETSc 3.24.6 with
#      MUMPS, hypre and HDF5, and MFEM; both skipped when present and
#      unchanged), then seas_fd_cycle_driver (tests/ucerf3d/ucerf3d.mk)
#   2. (run, all) tests/ucerf3d/test_qd_pcg_bp5.sh (the decks it derives
#      from config/fd_cycle/bp5_qd_p2_1800yr.toml are kept in the output
#      folder):
#        gate    STEPS (50) fixed steps of FIXED_DT (auto: half
#                the smallest step taken by the adaptive MUMPS run), the fault
#                fields (stations, profiles, largest slip rate; each vector
#                against the size of the vector,
#                tests/ucerf3d/sq1_compare.py) within TOL (1e-8) of the
#                MUMPS run, at pcg_rel_tol = PCG_TOL (1e-12)
#        report  the fixed steps again at pcg_rel_tol = REPORT_TOLS
#                (1e-10), no bound (cloud, p = 1, 4 ranks: 1.1e-8 at 1e-10,
#                6.5e-11 at 1e-12); the same decks with adaptive steps: end
#                time and largest slip rate of the two runs side by side;
#                iterations per solve and seconds per solve of every PCG run
#      P1  p = 1
#      S2  p = 2, SMOKE_STEPS (5) fixed steps, no adaptive part: times one
#          MUMPS run and one PCG run at p = 2 and gives the upper estimate
#          of part P2: (STEPS / SMOKE_STEPS) x (2 x MUMPS + 3 x PCG)
#      P2  p = 2 as P1.  It starts only if the estimate of S2 fits in the
#          wall time that is left (P2_FORCE=1: start anyway); if not, it is
#          a FAIL line "P2 not started" and the job is submitted again with
#          PARTS=P2, P2_FORCE=1, PART=run and a longer -t.
# Time: p = 1 measured in the cloud container only (4 ranks: MUMPS run 250
# to 280 s, PCG run 510 to 920 s); nothing at p = 2 and nothing on Vista is
# measured for these runs, which is what S2 is for.
# Cost: 4 nodes x <= 4 h on gg.
# Code in $WORK, results in $SCRATCH/ucerf3d_sq1/job<id>/.

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NVPL_BLAS_NUM_THREADS=1 NVPL_LAPACK_NUM_THREADS=1
export MODULES="gcc/13.2.0 openmpi/5.0.11 nvpl/26.9 cmake/3.31.5"
ROOT=$(cd "${SLURM_SUBMIT_DIR}/../.." && pwd)        # submitted from miniapps/seas
DEPS_ROOT=${DEPS_ROOT:-${ROOT}-deps}
PETSC_PREFIX=${DEPS_ROOT}/petsc-${PETSC_VERSION:-3.24.6}
PART=${PART:-all}
case "${PART}" in all|build|run) ;; *) echo "ERROR: PART '${PART}' (all, build or run)"; exit 2 ;; esac

# ---- GitHub guard (CLAUDE.md) ----
cd "${ROOT}" || exit 2
git fetch -q origin || { echo "ERROR: git fetch failed"; exit 2; }
[ -z "$(git status --porcelain --untracked-files=no)" ] \
   || { echo "ERROR: uncommitted changes in ${ROOT}"; git status --short; exit 2; }
[ -n "$(git branch -r --contains HEAD)" ] \
   || { echo "ERROR: HEAD $(git rev-parse --short HEAD) is not on GitHub"; exit 2; }
SHA=$(git rev-parse HEAD)
echo "commit ${SHA}"

OUT="${SCRATCH:?}/ucerf3d_sq1/job${SLURM_JOB_ID}"
mkdir -p "${OUT}" || exit 2
T0=$(date +%s)
echo "job ${SLURM_JOB_ID} on $(hostname) (${SLURM_NNODES} node(s), ${SLURM_NTASKS} ranks), $(date -u +%FT%TZ), commit ${SHA}, part ${PART}" \
   | tee "${OUT}/RUN_INFO.txt"

SEAS="${ROOT}/miniapps/seas"
MK="make -f tests/ucerf3d/ucerf3d.mk SEAS_FS_LIB= HDF5_DIR=${PETSC_PREFIX}"

# ---- 1. Build ----
if [ "${PART}" != run ]; then
   # PETSc is skipped when installed; MFEM is rebuilt only when libmfem.a is
   # missing or MFEM's own sources changed since the build that made it.
   ST="deps mfem"
   if [ -f "${ROOT}/libmfem.a" ] && [ -f "${SEAS}/BUILD_COMMIT_VISTA" ] \
      && [ -z "$(git diff --name-only "$(cat "${SEAS}/BUILD_COMMIT_VISTA")" HEAD -- . ':(exclude)miniapps')" ]; then
      ST="deps"; echo "MFEM: libmfem.a from the build at $(cat "${SEAS}/BUILD_COMMIT_VISTA") (no MFEM change since)"
   fi
   JOBS=64 STAGE="${ST}" bash "${SEAS}/jobs/fd_cycle/build_vista.sh" > "${OUT}/build.log" 2>&1
   rc=$?; echo "build_vista.sh ${ST}: exit ${rc} after $(( $(date +%s) - T0 )) s"
   [ ${rc} -eq 0 ] || { tail -40 "${OUT}/build.log"; exit ${rc}; }
fi
for m in ${MODULES}; do module load "${m}" || { echo "ERROR: module load ${m}"; exit 2; }; done
cd "${SEAS}" || exit 2
if [ "${PART}" != run ]; then
   ${MK} -j 64 seas_fd_cycle_driver >> "${OUT}/build.log" 2>&1 \
      || { echo "BUILD seas_fd_cycle_driver: FAIL"; tail -40 "${OUT}/build.log"; exit 1; }
   echo "${SHA}" > BUILD_COMMIT_VISTA_SQ1
   echo "BUILD: seas_fd_cycle_driver at ${SHA}"
   if [ "${PART}" = build ]; then
      # the launcher line of the runs (the Vista twins use a bare ibrun)
      # ibrun writes lines of its own ("TACC:  Starting up job ...") into
      # the output (job 1187475: 148 lines for 144 ranks, stderr empty; 4
      # such lines, the last one after NUL bytes, are in a run log of job
      # 1171078): they are shown and not counted.  Counted are the lines
      # that are a host name; the hosts must be the nodes of the job.
      ibrun -n "${SLURM_NTASKS}" hostname > "${OUT}/launch_check.out" 2> "${OUT}/launch_check.err"
      lrc=$?
      tr -d '\000' < "${OUT}/launch_check.out" | grep -a -v -E '^[A-Za-z0-9][A-Za-z0-9.-]*$' | grep -a . | sed 's/^/LAUNCH: not a host line: /'
      nl=$(tr -d '\000' < "${OUT}/launch_check.out" | grep -a -c -E '^[A-Za-z0-9][A-Za-z0-9.-]*$')
      nh=$(tr -d '\000' < "${OUT}/launch_check.out" | grep -a -E '^[A-Za-z0-9][A-Za-z0-9.-]*$' | sort -u | grep -c .)
      echo "LAUNCH: ibrun -n ${SLURM_NTASKS} hostname: exit ${lrc}, ${nl} host lines, ${nh} host(s) (job: ${SLURM_NTASKS} ranks, ${SLURM_NNODES} node(s))"
      { [ ${lrc} -eq 0 ] && [ "${nl}" = "${SLURM_NTASKS}" ] && [ "${nh}" = "${SLURM_NNODES}" ]; } \
         || { echo "LAUNCH: FAIL"; tail -5 "${OUT}/launch_check.err"; exit 1; }
      echo "LAUNCH: ok"
      exit 0
   fi
else
   BUILT=$(cat BUILD_COMMIT_VISTA_SQ1 2>/dev/null)
   CODE=$(git -C "${ROOT}" diff --name-only "${BUILT}" HEAD 2>/dev/null | grep -v -E '^miniapps/seas/jobs/')
   { [ -n "${BUILT}" ] && [ -z "${CODE}" ]; } \
      || { echo "ERROR: seas_fd_cycle_driver not built at this code (built '${BUILT}'); PART=build first"; echo "${CODE}"; exit 2; }
   ${MK} -q seas_fd_cycle_driver || { echo "ERROR: make would rebuild seas_fd_cycle_driver"; exit 2; }
   echo "binary from the build job at ${BUILT}"
fi
echo "binary: $(sha256sum seas_fd_cycle_driver | cut -c1-16)" | tee -a "${OUT}/RUN_INFO.txt"

PARTS="${PARTS:-P1 S2 P2}"
NP="${NP:-${SLURM_NTASKS}}"
STEPS="${STEPS:-50}"
SMOKE_STEPS="${SMOKE_STEPS:-5}"
FIXED_DT="${FIXED_DT:-auto}"
TOL="${TOL:-1e-8}"
PCG_TOL="${PCG_TOL:-1e-12}"
REPORT_TOLS="${REPORT_TOLS-1e-10}"
P2_FORCE="${P2_FORCE:-0}"
WALL_S="${WALL_S:-$(squeue -h -j "${SLURM_JOB_ID}" -o %l 2>/dev/null | awk -F'[-:]' '{ n = NF; s = $n + 60 * $(n-1); if (n >= 3) s += 3600 * $(n-2); if (n >= 4) s += 86400 * $(n-3); print s }')}"
case "${WALL_S}" in ''|*[!0-9]*) echo "ERROR: could not read the job's time limit (set WALL_S, seconds)"; exit 2 ;; esac

# ---- Inputs ----
MESH=bp5/mesh/reference/bp5_tandem_exact.msh
MESH_SHA256=f413b957cf1c6d02d2c84b65fc05d1f99232301ed8083cb7d8533c9fa442c3b4
[ "$(sha256sum "${MESH}" | cut -d' ' -f1)" = "${MESH_SHA256}" ] \
   || { echo "ERROR: ${MESH} is not the mesh of the BP5 decks (sha256)"; exit 2; }
echo "mesh ${MESH}: sha256 ${MESH_SHA256}" | tee -a "${OUT}/RUN_INFO.txt"

# ---- Runs ----
npass=0; nfail=0
SUMMARY="${OUT}/summary.txt"; : > "${SUMMARY}"
note () {   # RESULT TEXT
   if [ "$1" = PASS ]; then npass=$((npass + 1)); else nfail=$((nfail + 1)); fi
   echo "$1 $2" | tee -a "${SUMMARY}"
}
want () { case " ${PARTS} " in *" $1 "*) return 0;; *) return 1;; esac; }
TP=$(date +%s)
part_done () {   # NAME: the seconds since the last part ended
   local now; now=$(date +%s)
   echo "TIME part $1: $(( now - TP )) s (job at $(( now - T0 )) s)" | tee -a "${SUMMARY}"; TP=${now}
}


sq1 () {   # LABEL ORDER NP STEPS ADAPTIVE WORK [REF_DIR]: one call of the test, one PASS/FAIL line
   local label=$1 order=$2 np=$3 steps=$4 adaptive=$5 work=$6 refdir=${7:-} rc res=PASS rtols=""
   [ "${adaptive}" = 1 ] && rtols="${REPORT_TOLS}"      # the full calls only
   REF_DIR="${refdir}" FIXED_DT="${FIXED_DT}" TOL="${TOL}" PCG_TOL="${PCG_TOL}" REPORT_TOLS="${rtols}" \
      ADAPTIVE="${adaptive}" MPIRUN="ibrun" MPIRUN_NP=-n \
      tests/ucerf3d/test_qd_pcg_bp5.sh "${work}" "${order}" "${np}" "${steps}" > "${work}.log" 2>&1; rc=$?
   [ "${rc}" = 0 ] || res=FAIL
   # every PCG run of the call with the stage operators
   for k in fixed adaptive; do
      [ "${k}" = adaptive ] && [ "${adaptive}" != 1 ] && continue
      grep -a -q "^ *QD stages: matrix" "${work}/pcg_${k}/run.log" 2>/dev/null || res=FAIL
   done
   note "${res}" "${label} S-Q1 p = ${order}, ${np} ranks, ${steps} fixed steps (FIXED_DT ${FIXED_DT}), pcg_rel_tol ${PCG_TOL}, bound ${TOL}: exit ${rc}"
   grep -a -E "^S-Q1|^   (ref|pcg)_|largest measure|^ +(hypre: |Device configuration|QD stages)|QD-SOLVER|S-Q1 |FAIL |PASSED|FAILED|      (mumps|pcg) |MFEM abort|ERROR" "${work}.log" \
      | cut -c1-300 | tee -a "${SUMMARY}"
}
seconds_of () {   # LOG NAME: the seconds of the line "   NAME: exit 0 in N s"
   grep -a -E "^   $2: exit 0 in [0-9]+ s" "$1" | head -1 | sed -E 's/.* in ([0-9]+) s.*/\1/'
}
full () {   # LABEL ORDER: the full check
   sq1 "$1" "$2" "${NP}" "${STEPS}" 1 "${OUT}/p$2_np${NP}"
}

if want P1; then full P1 1; part_done P1; fi

EST=""
if want S2; then
   sq1 S2 2 "${NP}" "${SMOKE_STEPS}" 0 "${OUT}/smoke_p2"
   tm=$(seconds_of "${OUT}/smoke_p2.log" ref_fixed); tp=$(seconds_of "${OUT}/smoke_p2.log" pcg_fixed)
   if [ -n "${tm}" ] && [ -n "${tp}" ]; then
      EST=$(( (STEPS + SMOKE_STEPS - 1) / SMOKE_STEPS * (2 * tm + 3 * tp) ))
      echo "S2: p = 2, ${SMOKE_STEPS} steps, ${NP} ranks: MUMPS run ${tm} s, PCG run ${tp} s; upper estimate of part P2: ${EST} s" \
         | tee -a "${SUMMARY}"
   fi
   part_done S2
fi

if want P2; then
   left=$(( WALL_S - ($(date +%s) - T0) - 300 ))      # 5 min kept for the end of the job
   if [ "${P2_FORCE}" = 1 ] || { [ -n "${EST}" ] && [ "${EST}" -le "${left}" ]; }; then
      full P2 2
   else
      note FAIL "P2 not started: estimate ${EST:-none (part S2 did not give one)} s, ${left} s left; submit again with PARTS=P2, P2_FORCE=1, PART=run and a time limit above the estimate"
   fi
   part_done P2
fi

echo "UCERF 3-D Q1.5 (S-Q1: BP5 1000 m, PCG against MUMPS, CPU): ${npass} passed, ${nfail} failed;" \
     "commit ${SHA}; logs and summary.txt in ${OUT}; total $(( $(date +%s) - T0 )) s"
[ "${nfail}" = 0 ]
