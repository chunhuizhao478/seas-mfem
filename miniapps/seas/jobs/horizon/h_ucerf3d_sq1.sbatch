#!/bin/bash
#SBATCH -J h_ucerf3d_sq1
#SBATCH -o h_ucerf3d_sq1_%j.out
#SBATCH -e h_ucerf3d_sq1_%j.err
#SBATCH -p gpu-dev
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 02:00:00
#SBATCH -A EAR26024
#
# UCERF 3-D plan rev5, Q1.5, check S-Q1 on Horizon: 50 QD steps of 3D BP5 on
# the 1000 m mesh, p = 1 and p = 2, with the volume stage solve by PCG and
# hypre on the GPU (--device cuda --hypre device, aux_h1 with the l1_jacobi
# smoother, projection guess, stage operators) against MUMPS on the host.
#
#   sbatch jobs/horizon/h_ucerf3d_sq1.sbatch   (from miniapps/seas of the
#   clone, at a pushed commit, clean tree)
#
# Each part calls tests/ucerf3d/test_qd_pcg_bp5.sh (the decks it derives
# from config/fd_cycle/bp5_qd_p2_1800yr.toml are kept in the output folder):
#   gate    STEPS (50) fixed steps of FIXED_DT (auto: half the
#           smallest step taken by the adaptive MUMPS run), the fault fields
#           (stations, profiles, largest slip rate; each vector against the
#           size of the vector, tests/ucerf3d/sq1_compare.py) within TOL
#           (1e-8) of the MUMPS run, at pcg_rel_tol = PCG_TOL (1e-12)
#   report  the fixed steps again at pcg_rel_tol = REPORT_TOLS (1e-10), no
#           bound (cloud, p = 1, host hypre, default smoother: 1.1e-8 at
#           1e-10, 6.5e-11 at 1e-12); the same decks with adaptive steps:
#           end time and largest slip rate of the two runs side by side;
#           iterations per solve and seconds per solve of every PCG run
# The MUMPS runs use REF_NP (4) ranks on the Grace cores of the GPU node:
# their time is NOT a CPU baseline (that is the Vista job
# jobs/vista_ucerf3d/v_ucerf3d_sq1.sbatch).
#
#   P1  p = 1: PCG on RANKS (1 4) GPUs, one GPU per rank; the MUMPS runs are
#       made once and reused for the second rank count
#   S2  p = 2, SMOKE_STEPS (5) fixed steps, 1 GPU, no adaptive part: times
#       one MUMPS run and one PCG run at p = 2 (neither is timed anywhere at
#       this commit) and gives the upper estimate of part P2:
#       (STEPS / SMOKE_STEPS) x (2 x MUMPS + 3 x PCG x number of rank counts)
#   P2  p = 2 as P1.  It starts only if the estimate of S2 fits in the wall
#       time that is left (P2_FORCE=1: start anyway); if not, it is a FAIL
#       line "P2 not started" and P2 is a second job (see Time).
# A PCG run passes only if its log shows "QD stages: matrix", "Device
# configuration: cuda" and "hypre: on the device".
#
# Time (job 115873, 0f766ea4): build 134 s; part P1 568 s (MUMPS run on 4
# host ranks 121 s, PCG run on 1 GPU 60 s).  At p = 2 the MUMPS
# factorization alone took 247 s on 4 host ranks, and part P2 makes at
# least 2 MUMPS runs of 50 steps: P2 is not expected to fit the 2 h of
# gpu-dev next to P1 and S2.  S2's estimate then stops it, and P2 is its own job in
# queue gpu (limit 2 days, read with sinfo 2026-12-01):
#   sbatch -p gpu -t <limit from S2's estimate> \
#      --export=ALL,PARTS=P2,P2_FORCE=1 jobs/horizon/h_ucerf3d_sq1.sbatch
# Memory: MUMPS at p = 2 (1.9 M DOFs) is not measured; at p = 1 (0.75 M
# DOFs) 4 ranks peak near 15 GB in the cloud.  Roughly (30/12)^2 times
# that, 75 to 100 GB, on the node's host memory (gpu-dev nodes: 979,676 MB,
# sinfo 2026-12-01; the factorization at p = 2 finished in job 115873).
# Output: $SCRATCH/ucerf3d_sq1/job<id>/.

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
OUT="${SCRATCH}/ucerf3d_sq1/job${SLURM_JOB_ID}"
mkdir -p "${OUT}" || exit 2
T0=$(date +%s)
PARTS="${PARTS:-P1 S2 P2}"
RANKS="${RANKS:-1 4}"
REF_NP="${REF_NP:-4}"
STEPS="${STEPS:-50}"
SMOKE_STEPS="${SMOKE_STEPS:-5}"
FIXED_DT="${FIXED_DT:-auto}"
TOL="${TOL:-1e-8}"
PCG_TOL="${PCG_TOL:-1e-12}"
REPORT_TOLS="${REPORT_TOLS-1e-10}"
P2_FORCE="${P2_FORCE:-0}"
WALL_S="${WALL_S:-$(squeue -h -j "${SLURM_JOB_ID}" -o %l 2>/dev/null | awk -F'[-:]' '{ n = NF; s = $n + 60 * $(n-1); if (n >= 3) s += 3600 * $(n-2); if (n >= 4) s += 86400 * $(n-3); print s }')}"
case "${WALL_S}" in ''|*[!0-9]*) echo "ERROR: could not read the job's time limit (set WALL_S, seconds)"; exit 2 ;; esac
{ echo "job ${SLURM_JOB_ID} on $(hostname), $(date -u +%FT%TZ), commit ${SHA} (${ROOT}); parts ${PARTS}; ranks ${RANKS}; time limit ${WALL_S} s"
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
   REF_DIR="${refdir}" REF_NP="${REF_NP}" FIXED_DT="${FIXED_DT}" TOL="${TOL}" PCG_TOL="${PCG_TOL}" REPORT_TOLS="${rtols}" \
      SMOOTHER=l1_jacobi DEVICE=cuda HYPRE=device ADAPTIVE="${adaptive}" MPIRUN="ibrun -o 0" MPIRUN_NP=-n \
      tests/ucerf3d/test_qd_pcg_bp5.sh "${work}" "${order}" "${np}" "${steps}" > "${work}.log" 2>&1; rc=$?
   [ "${rc}" = 0 ] || res=FAIL
   # every PCG run of the call on the GPU path
   for k in fixed adaptive; do
      [ "${k}" = adaptive ] && [ "${adaptive}" != 1 ] && continue
      l="${work}/pcg_${k}/run.log"
      grep -a -q "^ *QD stages: matrix" "${l}" 2>/dev/null || res=FAIL
      grep -a -q "^Device configuration: cuda" "${l}" 2>/dev/null || res=FAIL
      grep -a -q "^hypre: on the device" "${l}" 2>/dev/null || res=FAIL
   done
   note "${res}" "${label} S-Q1 p = ${order}, ${np} GPU(s), ${steps} fixed steps (FIXED_DT ${FIXED_DT}), pcg_rel_tol ${PCG_TOL}, bound ${TOL}: exit ${rc}"
   grep -a -E "^S-Q1|^   (ref|pcg)_|largest measure|^ +(hypre: |Device configuration|QD stages)|QD-SOLVER|S-Q1 |FAIL |PASSED|FAILED|      (mumps|pcg) |MFEM abort|ERROR" "${work}.log" \
      | cut -c1-300 | tee -a "${SUMMARY}"
}
seconds_of () {   # LOG NAME: the seconds of the line "   NAME: exit 0 in N s"
   grep -a -E "^   $2: exit 0 in [0-9]+ s" "$1" | head -1 | sed -E 's/.* in ([0-9]+) s.*/\1/'
}
full () {   # LABEL ORDER: the full check on every rank count, the MUMPS runs made once
   local first=""
   for np in ${RANKS}; do
      sq1 "$1" "$2" "${np}" "${STEPS}" 1 "${OUT}/p$2_np${np}" "${first}"
      [ -n "${first}" ] || first="${OUT}/p$2_np${np}"
   done
}

if want P1; then full P1 1; part_done P1; fi

EST=""
if want S2; then
   sq1 S2 2 1 "${SMOKE_STEPS}" 0 "${OUT}/smoke_p2_np1"
   tm=$(seconds_of "${OUT}/smoke_p2_np1.log" ref_fixed); tp=$(seconds_of "${OUT}/smoke_p2_np1.log" pcg_fixed)
   if [ -n "${tm}" ] && [ -n "${tp}" ]; then
      nr=$(echo ${RANKS} | wc -w)
      EST=$(( (STEPS + SMOKE_STEPS - 1) / SMOKE_STEPS * (2 * tm + 3 * tp * nr) ))
      echo "S2: p = 2, ${SMOKE_STEPS} steps: MUMPS run ${tm} s (${REF_NP} ranks), PCG run ${tp} s (1 GPU); upper estimate of part P2: ${EST} s" \
         | tee -a "${SUMMARY}"
   fi
   part_done S2
fi

if want P2; then
   left=$(( WALL_S - ($(date +%s) - T0) - 300 ))      # 5 min kept for the end of the job
   if [ "${P2_FORCE}" = 1 ] || { [ -n "${EST}" ] && [ "${EST}" -le "${left}" ]; }; then
      full P2 2
   else
      note FAIL "P2 not started: estimate ${EST:-none (part S2 did not give one)} s, ${left} s left; P2 is a second job: PARTS=P2, P2_FORCE=1, a queue and time limit above the estimate"
   fi
   part_done P2
fi

echo "UCERF 3-D Q1.5 (S-Q1: BP5 1000 m, PCG with hypre on the GPU against MUMPS): ${npass} passed, ${nfail} failed;" \
     "commit ${SHA}; logs and summary.txt in ${OUT}; total $(( $(date +%s) - T0 )) s"
[ "${nfail}" = 0 ]
