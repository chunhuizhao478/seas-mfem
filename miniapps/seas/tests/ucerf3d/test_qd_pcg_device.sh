#!/bin/bash
# test_qd_pcg_device.sh — UCERF 3-D plan rev5, Q1.4 (plan revision 2), test
# U-Q5 (cycle part): the QD regime with the PCG stage solve in a run on the
# mfem device against the same deck on the host.
#
#   host    DECK + pcg_smoother = SMOOTHER                     (no --device)
#   device  the same + [cycle].device_step = true   --device DEVICE --hypre HYPRE
#
# Both run STEPS accepted steps.  The output files are compared column by
# column (tests/cycle/compare_runs.py --tol TOL).  On the debug device, where
# hypre and the arithmetic are the host's, the [QD-PCG] lines (solves,
# iterations, tolerances) must be the same too; on cuda they are printed side
# by side (another multigrid hierarchy).
#
# Usage (from miniapps/seas, after make -f cycle/cycle.mk seas_fd_cycle_driver):
#   tests/ucerf3d/test_qd_pcg_device.sh [DECK] [WORKDIR] [STEPS=3] [NP=1]
#        [DEVICE=debug] [TOL=1e-13] [SMOOTHER=l1_jacobi] [HYPRE=device]
# Then the switch (SWITCH_STEPS, default 30; 0 = skip): the same two decks
# with max_dynamic_phases = 2 (with 1 the run stops at the end of the phase)
# and V_on = 5e-4 m/s, below the patch's 1e-3 m/s, so the run leaves the QD
# regime at once, takes SWITCH_STEPS dynamic steps (--end-phase-after), goes
# back to the QD regime (one QD solve from the dynamic state) and stops there
# with exit code 7 (the guard: the patch is still above V_on).  Both runs
# must exit 7 and their files are compared with SWITCH_TOL (default 1e-9, the
# bound of U-G1 for a dynamic phase with the device step against the host
# step: the two kernels sum in another order, so the bits may differ).
#
# FIXED_DT=S: both runs take fixed steps of S seconds (the PETSc option
# -ts_adapt_type none appended to a copy of the deck's options file).  The
# step-size control amplifies differences at round-off level to about 5e-10
# in 20 steps between any two runs that are not bit-identical (two rank
# counts, two smoothers, host and GPU; plan Q1.4 revision 3, section 2a), so
# a comparison with a bound is made on fixed steps.
# A failed comparison of the QD steps does not stop the script: the switch
# part runs too, and the exit code is 1 if either failed.
#
# QD_OPERATORS=matrix|loops: both runs with [cycle.qd].operators set to it
# (plan Q1.4d: on a GPU only "matrix" keeps the right-hand side and the
# traction of a stage on the device; the deck's default is "loops").
#
# MPIRUN overrides the launcher (default "mpirun"), MPIRUN_NP its rank-count
# option.  PCG_FIXED_TOL=T: both decks solve to pcg_rel_tol = T without the
# tolerance rule (for cuda).  Exit code 0 = PASSED.
# WORKDIR/host and WORKDIR/device are made new.

set -euo pipefail
DECK=${1:-tests/ucerf3d/configs/T-bend_qd_pcg.toml}
WORK=${2:-/tmp/seas_test_qd_pcg_device}
STEPS=${3:-3}
NP=${4:-1}
DEVICE=${5:-debug}
TOL=${6:-1e-13}
SMOOTHER=${7:-l1_jacobi}
HYPRE=${8:-device}
MPIRUN=${MPIRUN:-mpirun}
NPFLAG=${MPIRUN_NP:--np}   # the launcher's rank-count option (ibrun: -n)
DRIVER=./seas_fd_cycle_driver
[ -x "$DRIVER" ] || { echo "FAILED: $DRIVER not built"; exit 1; }
[ -n "$WORK" ] || { echo "FAILED: empty WORKDIR"; exit 1; }
PREFIX=$(grep -E '^prefix' "$DECK" | head -1 | sed -E 's/.*"(.*)".*/\1/')
if grep -qE '^pcg_smoother|^device_step' "$DECK"; then
   echo "FAILED: $DECK already sets pcg_smoother or device_step"; exit 1
fi
grep -qE '^solver *= *"pcg"' "$DECK" || { echo "FAILED: $DECK is not a PCG deck"; exit 1; }

mkdir -p "$WORK"
for d in host device; do
   if [ -d "$WORK/$d" ]; then rm -r "$WORK/$d"; fi
   mkdir "$WORK/$d"
done
sed -E "s/^(solver *= *\"pcg\".*)\$/\\1\\npcg_smoother = \"$SMOOTHER\"/" "$DECK" > "$WORK/host.toml"
if [ -n "${PCG_FIXED_TOL:-}" ]; then
   # every solve to one tight tolerance, so that two multigrid hierarchies
   # (host and GPU hypre) give the same fields to the bound
   sed -i -E -e "s/^pcg_rel_tol *=.*/pcg_rel_tol = $PCG_FIXED_TOL/" -e '/^pcg_tol_rule *=/d' "$WORK/host.toml"
   grep -q "^pcg_rel_tol = $PCG_FIXED_TOL" "$WORK/host.toml" \
      || { echo "FAILED: $DECK has no pcg_rel_tol line to set"; exit 1; }
fi
if [ -n "${FIXED_DT:-}" ]; then
   OPT=$(grep -E '^petsc_options' "$WORK/host.toml" | head -1 | sed -E 's/.*"(.*)".*/\1/')
   [ -f "$OPT" ] || { echo "FAILED: FIXED_DT needs the deck's petsc_options file, got '$OPT'"; exit 1; }
   { cat "$OPT"; echo "-ts_adapt_type none"; } > "$WORK/petsc_fixed.cfg"
   sed -i -E -e "s#^petsc_options *=.*#petsc_options = \"$WORK/petsc_fixed.cfg\"#" \
             -e "s/^dt_initial *=.*/dt_initial = $FIXED_DT/" "$WORK/host.toml"
   grep -q "^petsc_options = \"$WORK/petsc_fixed.cfg\"" "$WORK/host.toml" \
      && grep -q "^dt_initial = $FIXED_DT" "$WORK/host.toml" \
      || { echo "FAILED: $DECK has no petsc_options / dt_initial lines to set"; exit 1; }
fi
if [ -n "${QD_OPERATORS:-}" ]; then
   # both runs with this stage path ("matrix": the stage operators, the path
   # that stays on the GPU; "loops": the face loops, which run on the host)
   grep -qE '^operators *=' "$WORK/host.toml" \
      && { echo "FAILED: QD_OPERATORS: $DECK sets [cycle.qd].operators itself"; exit 1; }
   sed -i -E "s/^\\[cycle\\.qd\\]\$/[cycle.qd]\noperators = \"$QD_OPERATORS\"/" "$WORK/host.toml"
   grep -q "^operators = \"$QD_OPERATORS\"" "$WORK/host.toml" \
      || { echo "FAILED: $DECK has no [cycle.qd] section to set operators in"; exit 1; }
fi
sed -E 's/^\[cycle\]$/[cycle]\ndevice_step = true/' "$WORK/host.toml" > "$WORK/device.toml"
grep -q '^pcg_smoother' "$WORK/host.toml" && grep -q '^device_step' "$WORK/device.toml" \
   || { echo "FAILED: could not derive the decks from $DECK"; exit 1; }

$MPIRUN $NPFLAG "$NP" $DRIVER --deck "$WORK/host.toml" --output-dir "$WORK/host" \
   --max-steps "$STEPS" > "$WORK/host/run.log" 2>&1 \
   || { tail -20 "$WORK/host/run.log"; echo "FAILED: the host run"; exit 1; }
$MPIRUN $NPFLAG "$NP" $DRIVER --deck "$WORK/device.toml" --output-dir "$WORK/device" \
   --max-steps "$STEPS" --device "$DEVICE" --hypre "$HYPRE" > "$WORK/device/run.log" 2>&1 \
   || { tail -20 "$WORK/device/run.log"; echo "FAILED: the device run"; exit 1; }
grep -hF "[QD-SOLVER]" "$WORK/host/run.log" "$WORK/device/run.log" | sed 's/^/   /'
grep -hE "^ *QD stages: " "$WORK/host/run.log" "$WORK/device/run.log" | sed 's/^/   /'
grep -hE "^Device configuration|^hypre: " "$WORK/device/run.log" | sed 's/^/   /'

qd_rc=0
python3 tests/cycle/compare_runs.py "$WORK/host" "$PREFIX" "$WORK/device" "$PREFIX" --tol "$TOL" || qd_rc=1

lines() { grep -F "[QD-PCG] step" "$1" | sed -E 's/, [0-9.]+ s per solve \(rank 0\)//'; }
lines "$WORK/host/run.log" > "$WORK/pcg_host.txt"
lines "$WORK/device/run.log" > "$WORK/pcg_device.txt"
n=$(wc -l < "$WORK/pcg_host.txt")
[ "$n" -ge 1 ] || { echo "FAILED: U-Q5: no [QD-PCG] lines in the host run"; exit 1; }
if cmp -s "$WORK/pcg_host.txt" "$WORK/pcg_device.txt"; then
   echo "PASSED: U-Q5: the same PCG solves, iterations and tolerances in $n steps"
elif [ "$DEVICE" = "debug" ]; then
   echo "FAILED: U-Q5: the [QD-PCG] lines differ on the debug device"
   diff "$WORK/pcg_host.txt" "$WORK/pcg_device.txt" | head -20 || true
   qd_rc=1
else
   echo "NOTE: U-Q5: [QD-PCG] lines, host (<) and $DEVICE (>):"
   diff "$WORK/pcg_host.txt" "$WORK/pcg_device.txt" | head -40 || true
fi
STEPKIND="steps"; [ -z "${FIXED_DT:-}" ] || STEPKIND="fixed steps of $FIXED_DT s"
if [ "$qd_rc" = 0 ]; then
   echo "PASSED: U-Q5 (cycle): --device $DEVICE --hypre $HYPRE against the host within $TOL, $NP rank(s), $STEPS $STEPKIND"
else
   echo "FAILED: U-Q5 (cycle): --device $DEVICE --hypre $HYPRE against the host, bound $TOL, $NP rank(s), $STEPS $STEPKIND"
fi

SWITCH_STEPS=${SWITCH_STEPS:-30}
SWITCH_TOL=${SWITCH_TOL:-1e-9}
[ "$SWITCH_STEPS" -gt 0 ] || exit "$qd_rc"
for d in host device; do
   if [ -d "$WORK/${d}_switch" ]; then rm -r "$WORK/${d}_switch"; fi
   mkdir "$WORK/${d}_switch"
   sed -E -e 's/^V_on( *)=.*/V_on\1= 5.0e-4/' -e 's/^V_off( *)=.*/V_off\1= 1.0e-4/' \
      -e 's/^max_dynamic_phases( *)=.*/max_dynamic_phases\1= 2/' \
      "$WORK/$d.toml" > "$WORK/${d}_switch.toml"
   grep -qE '^V_on *= 5.0e-4' "$WORK/${d}_switch.toml" && grep -qE '^V_off *= 1.0e-4' "$WORK/${d}_switch.toml" \
      && grep -qE '^max_dynamic_phases *= 2' "$WORK/${d}_switch.toml" \
      || { echo "FAILED: $DECK has no V_on / V_off / max_dynamic_phases lines to set"; exit 1; }
done
rc=0
$MPIRUN $NPFLAG "$NP" $DRIVER --deck "$WORK/host_switch.toml" --output-dir "$WORK/host_switch" \
   --end-phase-after "$SWITCH_STEPS" > "$WORK/host_switch/run.log" 2>&1 || rc=$?
[ "$rc" = 7 ] || { tail -20 "$WORK/host_switch/run.log"; echo "FAILED: the host switch run: exit $rc, expected 7"; exit 1; }
rc=0
$MPIRUN $NPFLAG "$NP" $DRIVER --deck "$WORK/device_switch.toml" --output-dir "$WORK/device_switch" \
   --end-phase-after "$SWITCH_STEPS" --device "$DEVICE" --hypre "$HYPRE" > "$WORK/device_switch/run.log" 2>&1 || rc=$?
[ "$rc" = 7 ] || { tail -20 "$WORK/device_switch/run.log"; echo "FAILED: the device switch run: exit $rc, expected 7"; exit 1; }
for d in host device; do
   grep -hE "QD -> dynamic at t|back to QD at t|the guard of plan" "$WORK/${d}_switch/run.log" | cut -c1-200 | sed "s/^/   $d: /"
   grep -q "back to QD at t" "$WORK/${d}_switch/run.log" \
      || { echo "FAILED: U-Q5 (switch): the $d run did not go back to the QD regime"; exit 1; }
done
python3 tests/cycle/compare_runs.py "$WORK/host_switch" "$PREFIX" "$WORK/device_switch" "$PREFIX" --tol "$SWITCH_TOL"
echo "PASSED: U-Q5 (switch): QD, $SWITCH_STEPS dynamic steps and back, --device $DEVICE --hypre $HYPRE against the host within $SWITCH_TOL, $NP rank(s)"
exit "$qd_rc"
