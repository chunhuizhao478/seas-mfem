#!/bin/bash
#SBATCH -J v_ucerf3d_q21
#SBATCH -o v_ucerf3d_q21_%j.out
#SBATCH -e v_ucerf3d_q21_%j.err
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 144
#SBATCH -t 02:00:00
#SBATCH -A EAR20006

# UCERF 3-D plan rev5, Q2.1, check S-Q2 on Vista (gg, 144 cores per node):
# the time of the QD stage solve on the 2 km pilot (504,801 tets; 15.1 M
# unknowns at p = 2), STEPS adaptive QD steps of
# ucerf3d/configs/ucerf3d_pilot_qd_A.toml (DP5, PCG with aux_h1, stage
# operators), once with the last-solution guess and once with the projection
# guess (tests/ucerf3d/test_qd_pilot_timing.sh).  It measures iterations per
# solve and seconds per solve; strong scaling comes from one job per node
# count, every job on full nodes with a bare "ibrun" (one rank per core,
# pinned).  The GPU half is jobs/horizon/h_ucerf3d_q21.sbatch.
#
# From miniapps/seas of the clone
# ($WORK/seas-mfem-fully-dynamic-fault-opening-3d), at a pushed commit,
# clean tree.  Nodes, ranks and time are given at submit (N = 1, 2, 4, 8;
# n = 144 N):
#   sbatch -N 1 -n 144 --export=ALL,PART=build jobs/vista_ucerf3d/v_ucerf3d_q21.sbatch
#   sbatch -N <N> -n <144 N> -t <time> --export=ALL,PART=run,STEPS=5   jobs/vista_ucerf3d/v_ucerf3d_q21.sbatch   (smoke)
#   sbatch -N <N> -n <144 N> -t <time> --export=ALL,PART=run           jobs/vista_ucerf3d/v_ucerf3d_q21.sbatch   (200 steps)
#   (PART=build|run|all, default all: "build" stops after the build and a
#    check of the launcher line, "run" needs the binary a build job made at
#    this code)
#
# Mesh: MESH_DIR (default $SCRATCH/ucerf3d-meshes) holds
# ucerf3d_pilot_2km.msh with sha256 PILOT_SHA256 (default: the file of
# Horizon job 106454 and Vista job 1171078, built with gmsh 4.13.1 on
# macOS).  The job links it to ucerf3d/mesh/ucerf3d_pilot_2km.msh, the
# deck's path (*.msh is ignored by git, so the tree stays clean).
# Time and memory: not measured at p = 2 on this mesh.  Measured so far:
# one PCG solve at p = 1 (6.1 M unknowns) takes 1.30 s on 1 node (job
# 1170873).  The smoke run (STEPS=5) gives the seconds per solve and the
# peak memory (MaxRSS, sacct) that size the 200-step jobs.  A node refuses
# more than 118.8 GiB committed.
# Cost: N nodes x the time given, 0.33 SU per node-hour.
# Code in $WORK, results in $SCRATCH/ucerf3d_q21/job<id>/.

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

OUT="${SCRATCH:?}/ucerf3d_q21/job${SLURM_JOB_ID}"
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
   echo "${SHA}" > BUILD_COMMIT_VISTA_Q21
   echo "BUILD: seas_fd_cycle_driver at ${SHA}"
   if [ "${PART}" = build ]; then
      # the launcher line of the runs: a bare ibrun (all ranks of the job,
      # one per core, pinned; with -n and -o ibrun leaves the ranks unpinned,
      # CVM-SI wave thread, Vista job 1188823)
      # ibrun writes lines of its own ("TACC:  Starting up job ...") into
      # the output (job 1187475: 148 lines for 144 ranks, stderr empty; 4
      # such lines, the last one after NUL bytes, are in a run log of job
      # 1171078): they are shown and not counted.  Counted are the lines
      # that are a host name; the hosts must be the nodes of the job.
      ibrun hostname > "${OUT}/launch_check.out" 2> "${OUT}/launch_check.err"
      lrc=$?
      tr -d '\000' < "${OUT}/launch_check.out" | grep -a -v -E '^[A-Za-z0-9][A-Za-z0-9.-]*$' | grep -a . | sed 's/^/LAUNCH: not a host line: /'
      nl=$(tr -d '\000' < "${OUT}/launch_check.out" | grep -a -c -E '^[A-Za-z0-9][A-Za-z0-9.-]*$')
      nh=$(tr -d '\000' < "${OUT}/launch_check.out" | grep -a -E '^[A-Za-z0-9][A-Za-z0-9.-]*$' | sort -u | grep -c .)
      echo "LAUNCH: ibrun hostname: exit ${lrc}, ${nl} host lines, ${nh} host(s) (job: ${SLURM_NTASKS} ranks, ${SLURM_NNODES} node(s))"
      { [ ${lrc} -eq 0 ] && [ "${nl}" = "${SLURM_NTASKS}" ] && [ "${nh}" = "${SLURM_NNODES}" ]; } \
         || { echo "LAUNCH: FAIL"; tail -5 "${OUT}/launch_check.err"; exit 1; }
      echo "LAUNCH: ok"
      # pinning, measured: every rank prints its node and the cores it may
      # run on; pinned = as many different (node, cores) pairs as ranks
      ibrun bash -c 'echo "AFF $(hostname) $(grep Cpus_allowed_list /proc/self/status | cut -f2)"' \
         > "${OUT}/affinity_check.out" 2> "${OUT}/affinity_check.err"
      na=$(tr -d '\000' < "${OUT}/affinity_check.out" | grep -a -c '^AFF ')
      nd=$(tr -d '\000' < "${OUT}/affinity_check.out" | grep -a '^AFF ' | sort -u | grep -c .)
      echo "PINNING: ${na} ranks reported, ${nd} different (node, cores) pairs; first: $(tr -d '\000' < "${OUT}/affinity_check.out" | grep -a -m 1 '^AFF ')"
      { [ "${na}" = "${SLURM_NTASKS}" ] && [ "${nd}" = "${SLURM_NTASKS}" ]; } \
         || { echo "PINNING: FAIL (ranks share cores or are not pinned)"; exit 1; }
      echo "PINNING: ok"
      exit 0
   fi
else
   BUILT=$(cat BUILD_COMMIT_VISTA_Q21 2>/dev/null)
   CODE=$(git -C "${ROOT}" diff --name-only "${BUILT}" HEAD 2>/dev/null | grep -v -E '^miniapps/seas/jobs/')
   { [ -n "${BUILT}" ] && [ -z "${CODE}" ]; } \
      || { echo "ERROR: seas_fd_cycle_driver not built at this code (built '${BUILT}'); PART=build first"; echo "${CODE}"; exit 2; }
   ${MK} -q seas_fd_cycle_driver || { echo "ERROR: make would rebuild seas_fd_cycle_driver"; exit 2; }
   echo "binary from the build job at ${BUILT}"
fi
echo "binary: $(sha256sum seas_fd_cycle_driver | cut -c1-16)" | tee -a "${OUT}/RUN_INFO.txt"

ORDER="${ORDER:-2}"
STEPS="${STEPS:-200}"
GUESSES="${GUESSES:-last projection}"
NP="${SLURM_NTASKS}"
[ "${NP}" = "$(( 144 * SLURM_NNODES ))" ] \
   || { echo "ERROR: ${NP} ranks on ${SLURM_NNODES} node(s): full nodes only (144 per node), so that a bare ibrun pins one rank per core"; exit 2; }

# ---- Inputs ----
MESH_DIR="${MESH_DIR:-${SCRATCH}/ucerf3d-meshes}"
PILOT="${MESH_DIR}/ucerf3d_pilot_2km.msh"
PILOT_SHA256="${PILOT_SHA256:-9a4481a184d4211bdf0efc2e3fecd41ee1ccb28975c21f6021bec9a61a6d63cf}"
[ -f "${PILOT}" ] || { echo "ERROR: no ${PILOT}"; exit 2; }
[ "$(sha256sum "${PILOT}" | cut -d' ' -f1)" = "${PILOT_SHA256}" ] \
   || { echo "ERROR: ${PILOT} is not the pilot mesh ${PILOT_SHA256} (sha256)"; exit 2; }
ln -sfn "${PILOT}" ucerf3d/mesh/ucerf3d_pilot_2km.msh || exit 2
[ -z "$(git -C "${ROOT}" status --porcelain --untracked-files=no)" ] \
   || { echo "ERROR: the mesh link changed a tracked file"; exit 2; }
echo "mesh ${PILOT}: sha256 ${PILOT_SHA256}" | tee -a "${OUT}/RUN_INFO.txt"

# ---- Run ----
WORK="${OUT}/p${ORDER}_np${NP}"
GUESSES="${GUESSES}" MPIRUN="ibrun" MPIRUN_NP=none \
   tests/ucerf3d/test_qd_pilot_timing.sh "${WORK}" "${ORDER}" "${NP}" "${STEPS}" > "${WORK}.log" 2>&1; rc=$?
grep -a -E "^S-Q2|^   |FAILED|PASSED|MFEM abort|ERROR" "${WORK}.log" | cut -c1-400 | tee "${OUT}/summary.txt"
RES=PASS; [ "${rc}" = 0 ] || RES=FAIL
echo "${RES} UCERF 3-D Q2.1 (S-Q2: pilot QD timing, CPU): p = ${ORDER}, ${SLURM_NNODES} node(s), ${NP} ranks, ${STEPS} steps; commit ${SHA}; logs in ${OUT}; total $(( $(date +%s) - T0 )) s" \
   | tee -a "${OUT}/summary.txt"
exit ${rc}
