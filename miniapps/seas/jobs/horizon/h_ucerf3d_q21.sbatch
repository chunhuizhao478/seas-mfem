#!/bin/bash
#SBATCH -J h_ucerf3d_q21
#SBATCH -o h_ucerf3d_q21_%j.out
#SBATCH -e h_ucerf3d_q21_%j.err
#SBATCH -p gpu-dev
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 02:00:00
#SBATCH -A EAR26024
#
# UCERF 3-D plan rev5, Q2.1, check S-Q2 on Horizon (4 GB200 GPUs per node,
# one rank per GPU): the time of the QD stage solve on the 2 km pilot
# (504,801 tets; 15.1 M unknowns at p = 2), STEPS adaptive QD steps of
# ucerf3d/configs/ucerf3d_pilot_qd_A.toml (DP5, PCG with aux_h1 and the
# l1-Jacobi smoother, hypre on the device, stage operators), once with the
# last-solution guess and once with the projection guess
# (tests/ucerf3d/test_qd_pilot_timing.sh), for every rank count of RANKS
# (default: 1 GPU, then all GPUs of the job).  It measures iterations per
# solve and seconds per solve.  The CPU half is
# jobs/vista_ucerf3d/v_ucerf3d_q21.sbatch.
#
# From miniapps/seas of the clone
# ($SCRATCH/seas-mfem-fully-dynamic-fault-opening-3d), at a pushed commit,
# clean tree; the driver is built in the job:
#   sbatch --export=ALL,STEPS=5 jobs/horizon/h_ucerf3d_q21.sbatch                      (smoke: 1 and 4 GPUs)
#   sbatch -p gpu -t <time> jobs/horizon/h_ucerf3d_q21.sbatch                          (200 steps: 1 and 4 GPUs)
#   sbatch -p gpu -N 2 -n 8  -t <time> --export=ALL,RANKS=8  jobs/horizon/h_ucerf3d_q21.sbatch
#   sbatch -p gpu -N 4 -n 16 -t <time> --export=ALL,RANKS=16 jobs/horizon/h_ucerf3d_q21.sbatch
#
# Mesh: MESH_DIR (default $SCRATCH/ucerf3d-meshes) holds
# ucerf3d_pilot_2km.msh with sha256 PILOT_SHA256 (default: the file of
# Horizon job 106454, built with gmsh 4.13.1 on macOS).  The job links it to
# ucerf3d/mesh/ucerf3d_pilot_2km.msh, the deck's path (*.msh is ignored by
# git, so the tree stays clean).
# Time and memory: not measured at p = 2 on this mesh.  The smoke run
# (STEPS=5) gives the seconds per solve that size the 200-step jobs; whether
# p = 2 fits one GPU is not known (a run that does not fit ends in an
# out-of-memory error and a FAIL line, and the other rank counts still run).
# Results in $SCRATCH/ucerf3d_q21/job<id>/.

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ROOT=$(cd "${SLURM_SUBMIT_DIR}/../.." && pwd)        # submitted from miniapps/seas

# ---- GitHub guard (CLAUDE.md) ----
cd "${ROOT}" || exit 2
git fetch -q origin || { echo "ERROR: git fetch failed"; exit 2; }
[ -z "$(git status --porcelain --untracked-files=no)" ] \
   || { echo "ERROR: uncommitted changes in ${ROOT}"; git status --short; exit 2; }
[ -n "$(git branch -r --contains HEAD)" ] \
   || { echo "ERROR: HEAD $(git rev-parse --short HEAD) is not on GitHub"; exit 2; }
[ "$(git rev-parse HEAD)" = "$(git rev-parse '@{u}' 2>/dev/null)" ] \
   || { echo "ERROR: HEAD is not at its upstream commit; pull first"; exit 2; }
SHA=$(git rev-parse HEAD)
echo "commit ${SHA}"

# shellcheck source=h_dyn_env.sh
source "${ROOT}/miniapps/seas/jobs/horizon/h_dyn_env.sh" || exit 2
OUT="${SCRATCH}/ucerf3d_q21/job${SLURM_JOB_ID}"
mkdir -p "${OUT}" || exit 2
T0=$(date +%s)
RANKS="${RANKS:-1 ${SLURM_NTASKS}}"
ORDER="${ORDER:-2}"
GUESSES="${GUESSES:-last projection}"
STEPS="${STEPS:-200}"
{ echo "job ${SLURM_JOB_ID} on $(hostname), $(date -u +%FT%TZ), commit ${SHA} (${ROOT}); p = ${ORDER}; ${STEPS} steps; ranks ${RANKS}; ${SLURM_NNODES} node(s), ${SLURM_NTASKS} task(s)"
  echo "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES-unset} SLURM_JOB_GPUS=${SLURM_JOB_GPUS-unset}"
  nvidia-smi --query-gpu=index,gpu_bus_id,name,driver_version,memory.total --format=csv,noheader; } \
   | tee "${OUT}/RUN_INFO.txt"

# ---- Binaries ----
BC="${ROOT}/miniapps/seas/BUILD_COMMIT_CUDA"
[ -f "${BC}" ] || { echo "ERROR: no ${BC}; run h_d2_build.sbatch first"; exit 2; }
BUILT=$(cat "${BC}")
OTHER=$(git diff --name-only "${BUILT}" HEAD -- . ':(exclude)miniapps/seas')
[ -z "${OTHER}" ] || { echo "ERROR: changes since the CUDA build ${BUILT} outside miniapps/seas:"; \
                       echo "${OTHER}"; echo "rebuild with h_d2_build.sbatch first"; exit 2; }
grep -q '^MFEM_USE_CUDA *= YES' "${ROOT}/config/config.mk" \
   || { echo "ERROR: ${ROOT}/config/config.mk is not a CUDA build"; exit 2; }
echo "MFEM: CUDA build at ${BUILT} (no change outside miniapps/seas since)" | tee -a "${OUT}/RUN_INFO.txt"
module purge
# shellcheck disable=SC2086   # a list of modules (h_env.sh)
module load ${G0_MODULES} || { echo "ERROR: module load ${G0_MODULES} failed"; exit 2; }
module -t list 2>&1 | tr '\n' ' ' | sed 's/^/modules: /' | tee -a "${OUT}/RUN_INFO.txt"; echo
cd "${ROOT}/miniapps/seas" || exit 2
BINS="seas_fd_cycle_driver"
HDF5_PREFIX="${HDF5_PREFIX:-${HDF5_ROOT}/hdf5-1.14.6-cuda}"
# the makefiles have no complete header dependencies: fresh objects (as
# build_horizon.sh's seas stage)
find . -name '*.o' -not -path './extern/*' -delete
# shellcheck disable=SC2086
if ! make -f tests/ucerf3d/ucerf3d.mk -j 72 SEAS_FS_LIB= HDF5_DIR="${HDF5_PREFIX}" ${BINS} \
      > "${OUT}/build.log" 2>&1; then
   echo "BUILD: FAIL (${OUT}/build.log)"; grep -a -n -m 20 -E "error" "${OUT}/build.log"
   tail -40 "${OUT}/build.log"; exit 1
fi
for b in ${BINS}; do
   [ -x "${b}" ] || { echo "ERROR: ${b} missing after make"; exit 1; }
   echo "binary ${b}: $(sha256sum "${b}" | cut -c1-16)" | tee -a "${OUT}/RUN_INFO.txt"
done
echo "BUILD: ${BINS} at ${SHA} in $(( $(date +%s) - T0 )) s"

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

# ---- Runs ----
npass=0; nfail=0
SUMMARY="${OUT}/summary.txt"; : > "${SUMMARY}"
for np in ${RANKS}; do
   case "${np}" in ''|*[!0-9]*) echo "ERROR: RANKS entry '${np}'"; exit 2 ;; esac
   [ "${np}" -le "${SLURM_NTASKS}" ] || { echo "ERROR: ${np} ranks in a job of ${SLURM_NTASKS} task(s)"; exit 2; }
   WORK="${OUT}/p${ORDER}_gpu${np}"
   t=$(date +%s)
   GUESSES="${GUESSES}" NORMALS=averaged SMOOTHER=l1_jacobi DEVICE=cuda HYPRE=device MPIRUN="ibrun -o 0" MPIRUN_NP=-n \
      tests/ucerf3d/test_qd_pilot_timing.sh "${WORK}" "${ORDER}" "${np}" "${STEPS}" > "${WORK}.log" 2>&1; rc=$?
   RES=PASS; [ "${rc}" = 0 ] || RES=FAIL
   if [ "${RES}" = PASS ]; then npass=$((npass + 1)); else nfail=$((nfail + 1)); fi
   echo "${RES} S-Q2 p = ${ORDER}, ${np} GPU(s), ${STEPS} steps: exit ${rc} in $(( $(date +%s) - t )) s" | tee -a "${SUMMARY}"
   grep -a -E "^S-Q2|^   |FAILED|PASSED|MFEM abort|ERROR" "${WORK}.log" | cut -c1-400 | tee -a "${SUMMARY}"
done
echo "UCERF 3-D Q2.1 (S-Q2: pilot QD timing, GPU): ${npass} passed, ${nfail} failed; commit ${SHA}; logs and summary.txt in ${OUT}; total $(( $(date +%s) - T0 )) s" \
   | tee -a "${SUMMARY}"
[ "${nfail}" = 0 ]
