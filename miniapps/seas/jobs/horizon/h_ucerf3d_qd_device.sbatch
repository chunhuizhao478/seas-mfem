#!/bin/bash
#SBATCH -J h_ucerf3d_qd_device
#SBATCH -o h_ucerf3d_qd_device_%j.out
#SBATCH -e h_ucerf3d_qd_device_%j.err
#SBATCH -p gpu-dev
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 01:00:00
#SBATCH -A EAR26024

# UCERF 3-D plan rev5, Q1.4 (plan revision 2), step Q1.4c: the QD regime with
# hypre on the GPU for the whole run, on one GB200 node.
#
#   sbatch jobs/horizon/h_ucerf3d_qd_device.sbatch   (from miniapps/seas of
#                                                     the Horizon 3-D clone)
#
# Parts (PARTS="A B C D E F", default all); a part that fails is reported and
# the job goes on; the exit code is 0 only if every run passed.
#   A  V-Q5, V-Q5s  seas_test_qd_pcg on T-plane: 10 right-hand sides, both
#      preconditioners, the smoothers l1_jacobi and chebyshev, zero and
#      projection guess, pcg_rel_tol 1e-12.  A run without a device writes
#      the solutions; --device cuda --hypre device and --device cuda --hypre
#      host compare with it (<= SOLVE_TOL, default 1e-10).  The table of
#      iterations and seconds per solve is the input to the choice of the GPU
#      smoother.  "host" in this job is the host CPU of the GPU node (Grace
#      cores), not a CPU baseline.
#   B  V-Q5 (cycle)  test_qd_pcg_device.sh, --device cuda against no device,
#      pcg_rel_tol 1e-12 fixed: CYCLE_STEPS (20) QD steps of
#      seas_fd_cycle_driver on T-bend, fault fields <= CYCLE_TOL (1e-10);
#      then the switch: QD, 30 dynamic steps, back to QD (one QD solve, the
#      guard stops the run), <= SWITCH_TOL (1e-9, the limit of the 300-step
#      runs of job 110076).
#   C  V-Q4g  test_qd_pcg_restart.sh with --device cuda on 1 rank: the restart
#      repeats the uninterrupted GPU run byte for byte and in PCG iterations.
#      This asks that hypre's AMG setup and products on the GPU give the same
#      bits from run to run on one rank; if it fails, the script's output
#      (first differing file, C.log) says where, and the gate is to be
#      restated with a bound.
#   D  U-G3, U-G4 W, U-G5 W of P1.9 to P1.11, one step, with --hypre device
#      (job 110076 ran them with hypre on the host), <= 1e-12.
#   E  PCG against MUMPS with hypre on the GPU (U-Q1 with --device cuda):
#      MUMPS takes the matrix from the device.
#   F  V-G1 again at this commit: U-G1 (the cycle's dynamic phase with the
#      dense-block and fused stiffness, which read K through HypreHostRead)
#      one step <= 1e-12 and 300 steps <= FULL_TOL (1e-9), hypre on the GPU
#      as in job 110076.
# Not in this job: V-Q5c (nsys: no copies besides seas:g_copy) and V-Q5t (the
# stage timers); they are the Q1.4d job.
# All ranks share GPU 0 (the test meshes are small).
#
# Binary: MFEM and its deps are the clone's last CUDA build
# (BUILD_COMMIT_CUDA, h_d2_build.sbatch); the job stops if anything outside
# miniapps/seas changed from that commit to HEAD, then builds the test
# binaries and the driver from this commit.
# Output: $SCRATCH/ucerf3d_qd_device/job<id>/.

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
OUT="${SCRATCH}/ucerf3d_qd_device/job${SLURM_JOB_ID}"
mkdir -p "${OUT}/ref" || exit 2
T0=$(date +%s)
PARTS="${PARTS:-A B C D E F}"
RANKS="${RANKS:-1 2 4}"
SOLVE_TOL="${SOLVE_TOL:-1e-10}"
CYCLE_TOL="${CYCLE_TOL:-1e-10}"
CYCLE_STEPS="${CYCLE_STEPS:-20}"
SMOOTHERS="${SMOOTHERS:-l1_jacobi chebyshev}"
SWITCH_TOL="${SWITCH_TOL:-1e-9}"
FULL_TOL="${FULL_TOL:-1e-9}"
{ echo "job ${SLURM_JOB_ID} on $(hostname), $(date -u +%FT%TZ), commit ${SHA} (${ROOT}); parts ${PARTS}; ranks ${RANKS}"
  nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader; } \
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
grep -h -E 'define HYPRE_(RELEASE_VERSION|USING_CUDA|USING_GPU|USING_UNIFIED_MEMORY)' \
   "${PETSC_DIR:-/nonexistent}/include/HYPRE_config.h" 2>/dev/null | tee -a "${OUT}/RUN_INFO.txt"
cd "${ROOT}/miniapps/seas" || exit 2
BINS="seas_test_qd_pcg seas_fd_cycle_driver seas_test_contact_3d seas_test_pml_lts_3d seas_test_device_cycle_3d"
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

# ---- Runs ----
npass=0; nfail=0
SUMMARY="${OUT}/summary.txt"; : > "${SUMMARY}"
note () {   # RESULT TEXT
   if [ "$1" = PASS ]; then npass=$((npass + 1)); else nfail=$((nfail + 1)); fi
   echo "$1 $2" | tee -a "${SUMMARY}"
}
want () { case " ${PARTS} " in *" $1 "*) return 0;; *) return 1;; esac; }

# A: the solver, host file against cuda with hypre on the device and on the host
if want A; then
   TABLE="${OUT}/smoother_table.txt"
   echo "# ranks smoother guess hypre | lines of seas_test_qd_pcg: mean iterations, median seconds per solve" > "${TABLE}"
   for np in ${RANKS}; do for x in ${SMOOTHERS}; do for g in zero projection; do
      tag="np${np}_${x}_${g}"
      CMD=(./seas_test_qd_pcg --reference none --smoother "${x}" --guess "${g}" --tol 1e-12)
      ibrun -n "${np}" -o 0 "${CMD[@]}" --write "${OUT}/ref/${tag}.bin" > "${OUT}/A_${tag}.nodevice.log" 2>&1; rc0=$?
      grep -a -E "mean iterations" "${OUT}/A_${tag}.nodevice.log" | sed "s/^/${np} ${x} ${g} no-device (host CPU of the GPU node) |/" >> "${TABLE}"
      for hy in device host; do
         log="${OUT}/A_${tag}.cuda_hypre_${hy}.log"
         ibrun -n "${np}" -o 0 "${CMD[@]}" --device cuda --hypre "${hy}" \
               --compare "${OUT}/ref/${tag}.bin" --uq5-tol "${SOLVE_TOL}" > "${log}" 2>&1; rc=$?
         grep -a -E "mean iterations" "${log}" | sed "s/^/${np} ${x} ${g} cuda-hypre-${hy} |/" >> "${TABLE}"
         res=PASS; { [ "${rc0}" = 0 ] && [ "${rc}" = 0 ]; } || res=FAIL
         note "${res}" "A V-Q5 solver ${tag}, cuda, hypre on the ${hy}: exit ${rc} (no-device run ${rc0})"
         grep -a -E "^hypre: |U-Q5|FAIL|MFEM abort|ERROR|no convergence" "${log}" | sort -u | cut -c1-300 | tee -a "${SUMMARY}"
      done
   done; done; done
   echo "--- V-Q5s table ---"; cat "${TABLE}"
fi

# B: the cycle driver, QD steps
if want B; then
   for np in ${RANKS}; do
      MPIRUN="ibrun -o 0" MPIRUN_NP=-n PCG_FIXED_TOL=1e-12 SWITCH_TOL="${SWITCH_TOL}" tests/ucerf3d/test_qd_pcg_device.sh \
         tests/ucerf3d/configs/T-bend_qd_pcg.toml "${OUT}/B_np${np}" "${CYCLE_STEPS}" "${np}" cuda \
         "${CYCLE_TOL}" l1_jacobi device > "${OUT}/B_np${np}.log" 2>&1; rc=$?
      res=PASS; [ "${rc}" = 0 ] || res=FAIL
      note "${res}" "B V-Q5 cycle np ${np}: exit ${rc}"
      grep -a -E "^   hypre: |QD-SOLVER|PASSED|FAILED|NOTE|MFEM abort|ERROR" "${OUT}/B_np${np}.log" | cut -c1-300 | tee -a "${SUMMARY}"
   done
fi

# C: restart on the device, 1 rank
if want C; then
   mkdir -p "${OUT}/C"
   sed -E -e 's/^(solver *= *"pcg".*)$/\1\npcg_smoother = "l1_jacobi"/' \
          -e 's/^\[cycle\]$/[cycle]\ndevice_step = true/' \
          tests/ucerf3d/configs/T-bend_qd_pcg.toml > "${OUT}/C/T-bend_qd_pcg_device.toml"
   MPIRUN="ibrun -o 0" MPIRUN_NP=-n DRIVER_ARGS="--device cuda" tests/ucerf3d/test_qd_pcg_restart.sh \
      "${OUT}/C/T-bend_qd_pcg_device.toml" "${OUT}/C/run" 3 1 > "${OUT}/C.log" 2>&1; rc=$?
   res=PASS; [ "${rc}" = 0 ] || res=FAIL
   note "${res}" "C V-Q4g restart on cuda, 1 rank: exit ${rc}"
   grep -a -E "PASSED|FAILED|differ|MFEM abort|ERROR" "${OUT}/C.log" | cut -c1-300 | tee -a "${SUMMARY}"
fi

# D: the dynamic-phase device tests that ran with hypre on the host, one step
if want D; then
   pair () {   # NAME NP: CMD + HOST, then CMD + DEV (arrays set by the caller)
      local name=$1 np=$2 rc1 rc2 log="${OUT}/D_${1}_np${2}"
      ibrun -n "${np}" -o 0 "${CMD[@]}" "${HOST[@]}" > "${log}.host.log" 2>&1; rc1=$?
      ibrun -n "${np}" -o 0 "${CMD[@]}" "${DEV[@]}"  > "${log}.cuda.log" 2>&1; rc2=$?
      local res=PASS; { [ "${rc1}" = 0 ] && [ "${rc2}" = 0 ]; } || res=FAIL
      note "${res}" "D ${name} np ${np}, hypre on the device: host exit ${rc1}, cuda exit ${rc2}"
      grep -a -E "^hypre: |PASSED|FAILED|MFEM abort|ERROR" "${log}.cuda.log" | cut -c1-300 | tee -a "${SUMMARY}"
   }
   for np in ${RANKS}; do
      R="${OUT}/ref/D_np${np}"
      CMD=(./seas_test_contact_3d --tol 1e-12 --tol-v 1e-12 --steps 1)
      HOST=(--device cpu --write "${R}.g3"); DEV=(--device cuda --hypre device --compare "${R}.g3")
      pair U-G3 "${np}"
      for g in G4W G5W; do
         CMD=(./seas_test_pml_lts_3d --only "${g}" --g4-tol 1e-12 --g4-tol-v 1e-12 --g4-steps 1)
         HOST=(--device cpu --write "${R}.${g}"); DEV=(--device cuda --hypre device --compare "${R}.${g}")
         pair "U-${g}" "${np}"
      done
   done
fi

# E: PCG against MUMPS with hypre on the GPU
if want E; then
   ibrun -n 1 -o 0 ./seas_test_qd_pcg --smoother l1_jacobi --device cuda --hypre device \
      > "${OUT}/E_uq1_cuda.log" 2>&1; rc=$?
   res=PASS; [ "${rc}" = 0 ] || res=FAIL
   note "${res}" "E U-Q1 PCG against MUMPS, cuda, hypre on the device: exit ${rc}"
   grep -a -E "^hypre: |QD-SOLVER|PASS|FAIL|MFEM abort|ERROR" "${OUT}/E_uq1_cuda.log" | cut -c1-300 | tee -a "${SUMMARY}"
fi

# F: V-G1's U-G1 at this commit, hypre on the GPU (the test never moved it)
if want F; then
   for np in ${RANKS}; do
      for len in one full; do
         ref="${OUT}/ref/F_${len}_np${np}.bin"; log="${OUT}/F_U-G1_${len}_np${np}"
         if [ "${len}" = one ]; then CMD=(./seas_test_device_cycle_3d --name U-G1 --tol 1e-12 --steps 1 --min-peak -1)
         else CMD=(./seas_test_device_cycle_3d --name U-G1 --tol "${FULL_TOL}"); fi
         ibrun -n "${np}" -o 0 "${CMD[@]}" --device cpu --write "${ref}" > "${log}.host.log" 2>&1; rc1=$?
         ibrun -n "${np}" -o 0 "${CMD[@]}" --device cuda --compare "${ref}" > "${log}.cuda.log" 2>&1; rc2=$?
         res=PASS; { [ "${rc1}" = 0 ] && [ "${rc2}" = 0 ]; } || res=FAIL
         note "${res}" "F U-G1 ${len} np ${np}: host exit ${rc1}, cuda exit ${rc2}"
         grep -a -E "Device configuration|PASSED|FAILED|MFEM abort|ERROR" "${log}.cuda.log" | cut -c1-300 | tee -a "${SUMMARY}"
      done
   done
fi

echo "UCERF 3-D Q1.4c (QD with hypre on the GPU): ${npass} runs passed, ${nfail} failed;" \
     "commit ${SHA}; logs, summary.txt and smoother_table.txt in ${OUT}; total $(( $(date +%s) - T0 )) s"
[ "${nfail}" = 0 ]
