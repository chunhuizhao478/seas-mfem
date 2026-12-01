#!/bin/bash
#SBATCH -J h_ucerf3d_qd_timers
#SBATCH -o h_ucerf3d_qd_timers_%j.out
#SBATCH -e h_ucerf3d_qd_timers_%j.err
#SBATCH -p gpu-dev
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 01:00:00
#SBATCH -A EAR26024
#
# UCERF 3-D plan Q1.4d: where the time of a QD stage goes with hypre on the
# GPU (V-Q5t), and which host-device copies a stage makes (V-Q5c).
#
#   sbatch jobs/horizon/h_ucerf3d_qd_timers.sbatch   (from miniapps/seas of
#   the clone, at a pushed commit, clean tree)
#
# Deck: tests/ucerf3d/configs/T-bend_qd_pcg.toml with pcg_smoother =
# "l1_jacobi", device_step = true (as the U-Q5 cycle test derives it) and
# [cycle.qd].operators = QD_OPERATORS ("matrix": the stage operators; job
# 115036 ran the deck's default "loops", whose face loops run on the host
# and copy the volume vector to the host and back in every stage),
# TIMER_STEPS (20) adaptive QD steps, --stage-timers.  T-bend is a small test
# mesh: the table shows the split of a stage, not production speed.
#
#   T  V-Q5t  the stage-time table "[QD-STAGE-TIMES]" (right-hand side, solve,
#             traction, friction) of the cycle driver:
#               --device cuda --hypre device on RANKS (1 2 4), one GPU per rank
#               --device cuda --hypre host   on HOST_HYPRE_RANKS (4): hypre on
#                 the Grace cores of the GPU node, NOT a CPU baseline
#             and the largest GPU memory in use per GPU during each run
#             (nvidia-smi every 2 s).  No pass limit: a run passes when it ends with
#             exit 0 and prints the table.
#   N  V-Q5c  Nsight Systems trace of TRACE_STEPS (2) steps, about 14 stages:
#             jobs/vista/g4_trace_check.py places every host-device copy in
#             the NVTX ranges of the driver (seas:ts_solve around the QD time
#             loop, seas:stage_total and seas:g_copy with --stage-timers,
#             seas:monitor_output around the monitor).  1 rank: gate (no
#             host-to-device or device-to-host copy of 8 x fault DOFs bytes
#             or more inside a stage outside seas:g_copy; --gate-contexts
#             stage).  Reported, not gated: the copies between stages (with
#             pcg_tol_rule = "step_error" the driver reads the slip rate and
#             the traction on the host once per accepted step,
#             QDPhase::PcgAfterStep_; read from the code, not measured), the
#             monitor's copies, and the number
#             of seas:g_copy ranges per stage (the plan expects 1).  4 ranks:
#             report only (halo exchanges may stage through the host; "Use
#             GPU-aware MPI: no").  Without nsys on the node: FAIL of part N,
#             part T is not affected (it runs first).
#   G  V-Q5   the cycle gate of job 113841 part B1 again with the stage
#             operators: tests/ucerf3d/test_qd_pcg_device.sh with
#             QD_OPERATORS, 20 fixed steps of 0.1 s at pcg_rel_tol 1e-12,
#             cuda against host <= 1e-10, and the switch test <= 1e-9, on
#             RANKS.  (Job 113841 passed it with "loops".)
#
# Time, from Horizon job 113841 (same deck, 20 steps, host + cuda runs of one
# rank count in about 5 min, so one cuda run is under 3 min; job 115036: T
# 172 s, N 54 s, build 2.3 min): T and N about 4 min, G about 21 min (B1 of
# job 113841: 1267 s; "matrix" on the host is not timed on Horizon), build
# 2.5 min.
# Output: $SCRATCH/ucerf3d_qd_timers/job<id>/.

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
OUT="${SCRATCH}/ucerf3d_qd_timers/job${SLURM_JOB_ID}"
mkdir -p "${OUT}" || exit 2
T0=$(date +%s)
PARTS="${PARTS:-T N G}"
RANKS="${RANKS:-1 2 4}"
HOST_HYPRE_RANKS="${HOST_HYPRE_RANKS:-4}"
TIMER_STEPS="${TIMER_STEPS:-20}"
TRACE_RANKS="${TRACE_RANKS:-1 4}"
TRACE_STEPS="${TRACE_STEPS:-2}"
QD_OPERATORS="${QD_OPERATORS:-matrix}"
# the whole-GPU stage is the stage operators; "loops" runs the face loops on
# the host (job 115036) and is not what this job gates
[ "${QD_OPERATORS}" = matrix ] || { echo "ERROR: QD_OPERATORS=${QD_OPERATORS}: this job gates \"matrix\" only"; exit 2; }
CYCLE_STEPS="${CYCLE_STEPS:-20}"
CYCLE_TOL="${CYCLE_TOL:-1e-10}"
FIXED_DT="${FIXED_DT:-0.1}"
SWITCH_TOL="${SWITCH_TOL:-1e-9}"
{ echo "job ${SLURM_JOB_ID} on $(hostname), $(date -u +%FT%TZ), commit ${SHA} (${ROOT}); parts ${PARTS}; ranks ${RANKS}"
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

# ---- The deck (as tests/ucerf3d/test_qd_pcg_device.sh derives its device deck) ----
SRC=tests/ucerf3d/configs/T-bend_qd_pcg.toml
DECK="${OUT}/device.toml"
PREFIX=$(grep -E '^prefix' "${SRC}" | head -1 | sed -E 's/.*"(.*)".*/\1/')
sed -E -e 's/^(solver *= *"pcg".*)$/\1\npcg_smoother = "l1_jacobi"/' \
       -e 's/^\[cycle\]$/[cycle]\ndevice_step = true/' \
       -e "s/^\\[cycle\\.qd\\]\$/[cycle.qd]\noperators = \"${QD_OPERATORS}\"/" "${SRC}" > "${DECK}"
grep -q '^pcg_smoother = "l1_jacobi"' "${DECK}" && grep -q '^device_step = true' "${DECK}" \
   && [ "$(grep -c -E '^operators *=' "${DECK}")" = 1 ] && grep -q "^operators = \"${QD_OPERATORS}\"" "${DECK}" \
   && [ -n "${PREFIX}" ] || { echo "ERROR: could not derive the deck from ${SRC}"; exit 2; }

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

# T: the stage-time table
if want T; then
   trun () {   # NP HYPRE(device|host)
      local np=$1 hy=$2 d="${OUT}/T_np$1_hypre_$2" rc res=PASS
      mkdir -p "${d}"
      # GPU memory in use per GPU: sampled every 2 s while the run lives, the
      # largest value per GPU is reported
      : > "${d}/gpu_memory_samples.txt"
      ( while :; do nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits \
           >> "${d}/gpu_memory_samples.txt" 2>&1; sleep 2; done ) &
      local sampler=$!
      ibrun -n "${np}" -o 0 ./seas_fd_cycle_driver --deck "${DECK}" --output-dir "${d}" \
         --max-steps "${TIMER_STEPS}" --device cuda --hypre "${hy}" --stage-timers > "${d}/run.log" 2>&1; rc=$?
      kill "${sampler}" 2>/dev/null; wait "${sampler}" 2>/dev/null
      awk -F', *' '$1 ~ /^[0-9]+$/ && $2 ~ /^[0-9]+$/ { if (!($1 in m) || $2 + 0 > m[$1] + 0) m[$1] = $2 }
                   END { for (i in m) printf "GPU %s: %s MiB; ", i, m[i]; print "" }' \
         "${d}/gpu_memory_samples.txt" > "${d}/gpu_memory.txt"
      grep -a -q "^\[QD-STAGE-TIMES\] stage total" "${d}/run.log" || res=FAIL
      [ "${rc}" = 0 ] || res=FAIL
      grep -a -q "^ *QD stages: ${QD_OPERATORS}" "${d}/run.log" || res=FAIL
      grep -a -q "^Device configuration: cuda" "${d}/run.log" || res=FAIL
      grep -a -q "^hypre: on the ${hy}" "${d}/run.log" || res=FAIL
      note "${res}" "T V-Q5t stage times (${QD_OPERATORS}), np ${np}, cuda, hypre on the ${hy}: exit ${rc}"
      grep -a -E "^Device configuration|^hypre: |^ *QD stages: |QD-SOLVER|QD-OPERATORS\] (Dirichlet|g\(t\)|host)|QD-STAGE-TIMES|MFEM abort|ERROR" "${d}/run.log" \
         | cut -c1-300 | tee -a "${SUMMARY}"
      echo "   largest GPU memory in use during the run ($(grep -c . "${d}/gpu_memory_samples.txt") sample lines): $(cat "${d}/gpu_memory.txt")" \
         | tee -a "${SUMMARY}"
   }
   for np in ${RANKS}; do trun "${np}" device; done
   for np in ${HOST_HYPRE_RANKS}; do trun "${np}" host; done
   part_done T
fi

# N: the copy check under Nsight Systems
if want N; then
   NSYS_BIN="${NSYS:-$(command -v nsys 2>/dev/null || true)}"
   if [ -z "${NSYS_BIN}" ]; then
      for root in "${CUDA_HOME:-}" "${TACC_CUDA_DIR:-}" "${CUDA_PATH:-}"; do
         [ -n "${root}" ] || continue
         if [ -x "${root}/bin/nsys" ]; then NSYS_BIN="${root}/bin/nsys"; break; fi
         cand="$(ls -d "${root}"/nsight-systems-*/bin/nsys 2>/dev/null | sort -V | tail -n 1)"
         if [ -n "${cand}" ]; then NSYS_BIN="${cand}"; break; fi
      done
   fi
   if [ -z "${NSYS_BIN}" ] || [ ! -x "${NSYS_BIN}" ]; then
      note FAIL "N V-Q5c: no Nsight Systems on the node (set NSYS=/path/to/nsys or load a module that has it)"
   else
      echo "Nsight Systems: ${NSYS_BIN} ($("${NSYS_BIN}" --version 2>&1 | head -n 1))" | tee -a "${SUMMARY}"
      for np in ${TRACE_RANKS}; do
         d="${OUT}/N_np${np}"; mkdir -p "${d}"
         cat > "${d}/nsys_rank.sh" <<EOF
#!/bin/bash
# One Nsight Systems report per rank.
r=\${OMPI_COMM_WORLD_RANK:-\${PMI_RANK:-\${SLURM_PROCID:-0}}}
exec "${NSYS_BIN}" profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \\
     --force-overwrite=true -o "${d}/trace_rank\${r}" "\$@"
EOF
         ibrun -n "${np}" -o 0 bash "${d}/nsys_rank.sh" ./seas_fd_cycle_driver --deck "${DECK}" \
            --output-dir "${d}" --max-steps "${TRACE_STEPS}" --device cuda --hypre device --stage-timers \
            > "${d}/run.log" 2>&1; rc=$?
         FDOFS="$(sed -n 's/^ *fault DOFs: \([0-9]*\) (global).*/\1/p' "${d}/run.log" | head -n 1)"
         if [ "${rc}" != 0 ] || [ -z "${FDOFS}" ]; then
            note FAIL "N V-Q5c trace run, np ${np}: exit ${rc}, fault DOFs '${FDOFS}'"
            tail -5 "${d}/run.log" | cut -c1-300 | tee -a "${SUMMARY}"
            continue
         fi
         for (( r = 0; r < np; r++ )); do
            REP="${d}/trace_rank${r}"
            if ! "${NSYS_BIN}" export --type=sqlite --force-overwrite=true \
                  -o "${REP}.sqlite" "${REP}.nsys-rep" > "${REP}_export.log" 2>&1; then
               if [ "${np}" = 1 ]; then note FAIL "N V-Q5c np 1 rank 0: nsys export failed (${REP}_export.log)"
               else echo "INFO N V-Q5c np ${np} rank ${r}: nsys export failed (not a gate)" | tee -a "${SUMMARY}"; fi
               continue
            fi
            # 1 rank: the global fault DOF count is the rank's, and the check
            # is a gate.  More ranks: report only (the count is the global one).
            GATE_ARG=(); [ "${np}" = 1 ] && GATE_ARG=(--gate)
            # the verdict counts the inside of a stage (the plan's gate); the
            # copies between stages are printed and reported as INFO
            python3 jobs/vista/g4_trace_check.py "${REP}.sqlite" --fault-dofs "${FDOFS}" --gate-contexts stage \
               ${GATE_ARG[@]+"${GATE_ARG[@]}"} > "${REP}_check.txt" 2>&1; crc=$?
            cat "${REP}_check.txt" | tee -a "${SUMMARY}"
            if [ "${np}" = 1 ]; then
               res=PASS; [ "${crc}" = 0 ] || res=FAIL
               note "${res}" "N V-Q5c copy check, 1 rank: exit ${crc} (0 = no fault-sized host-device copy inside a stage, 1 = there is one, 2 = no answer)"
               echo "INFO N V-Q5c 1 rank: $(grep -a '^NVTX ranges' "${REP}_check.txt") (the plan expects g_copy = stage_total)" | tee -a "${SUMMARY}"
               echo "INFO N V-Q5c 1 rank: $(grep -a '^Verdict counts' "${REP}_check.txt")" | tee -a "${SUMMARY}"
            else
               echo "INFO N V-Q5c copy report, np ${np} rank ${r}: exit ${crc} (not a gate)" | tee -a "${SUMMARY}"
            fi
         done
      done
   fi
   part_done N
fi

# G: the cycle gate with the stage operators
if want G; then
   for np in ${RANKS}; do
      QD_OPERATORS="${QD_OPERATORS}" FIXED_DT="${FIXED_DT}" MPIRUN="ibrun -o 0" MPIRUN_NP=-n PCG_FIXED_TOL=1e-12 \
         SWITCH_TOL="${SWITCH_TOL}" tests/ucerf3d/test_qd_pcg_device.sh \
         tests/ucerf3d/configs/T-bend_qd_pcg.toml "${OUT}/G_np${np}" "${CYCLE_STEPS}" "${np}" cuda \
         "${CYCLE_TOL}" l1_jacobi device > "${OUT}/G_np${np}.log" 2>&1; rc=$?
      res=PASS; [ "${rc}" = 0 ] || res=FAIL
      [ "$(grep -a -c "^ *QD stages: ${QD_OPERATORS}" "${OUT}/G_np${np}.log")" = 2 ] || res=FAIL
      grep -a -q "^ *Device configuration: cuda" "${OUT}/G_np${np}.log" || res=FAIL
      grep -a -q "^ *hypre: on the device" "${OUT}/G_np${np}.log" || res=FAIL
      note "${res}" "G V-Q5 cycle (${QD_OPERATORS}), fixed steps of ${FIXED_DT} s, and switch, np ${np}: exit ${rc}"
      grep -a -E "^   hypre: |QD stages|QD-SOLVER|PASSED|FAILED|FAIL |NOTE|back to QD|MFEM abort|ERROR" "${OUT}/G_np${np}.log" \
         | cut -c1-300 | tee -a "${SUMMARY}"
   done
   part_done G
fi

echo "UCERF 3-D Q1.4d (QD stage times and copies with hypre on the GPU): ${npass} passed, ${nfail} failed;" \
     "commit ${SHA}; logs and summary.txt in ${OUT}; total $(( $(date +%s) - T0 )) s"
[ "${nfail}" = 0 ]
