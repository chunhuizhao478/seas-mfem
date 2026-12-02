#!/bin/bash
# test_qd_pcg_bp5.sh — UCERF 3-D plan rev5, Q1.5, check S-Q1: QD steps of 3D
# BP5 on the 1000 m mesh with the volume stage solve by PCG against the same
# run with MUMPS.
#
# Decks: config/fd_cycle/bp5_qd_p2_1800yr.toml (the BP5-QD deck: Tandem's
# mesh bp5/mesh/reference/bp5_tandem_exact.msh, stage operators, rk 5dp at
# atol 1e-8, QD regime only) with
#   - the [cycle.qd.green] table removed, so that every stage solves the
#     volume problem (with the table the Green's function replaces the solve)
#   - [mesh].order = ORDER
#   - reference: solver = "mumps" (the deck's)
#     pcg:       solver = "pcg", pcg_rel_tol = PCG_TOL, pcg_preconditioner =
#                PRECOND, pcg_guess = GUESS, pcg_smoother = SMOOTHER (if set)
# The derived decks stay in WORKDIR.
#
#   gate    reference and pcg take STEPS fixed steps of FIXED_DT seconds
#           (-ts_adapt_type none appended to a copy of the deck's options
#           file); the fault fields (station files, profiles, largest slip
#           rate) are compared with tests/ucerf3d/sq1_compare.py --tol TOL:
#           each vector field against the size of the vector (a NaN or Inf
#           in a field fails).  Fixed steps
#           because the step-size control amplifies the solvers' difference
#           (measured on this deck, p = 1, 4 ranks: after 50 adaptive steps
#           MUMPS and PCG at 1e-10 differ by 1e-5 in time; plan Q1.4
#           revision 3, 2a).  Printed without a bound: the largest relative
#           difference of a single column over all output files
#           (tests/cycle/compare_runs.py; columns near zero, as the dip
#           components of this strike-slip problem, are large there).
#   report  REPORT_TOLS (default empty): the pcg run on fixed steps again at
#           each of these pcg_rel_tol values, the same comparison, no bound.
#   report  ADAPTIVE=1 (default): both decks again with the deck's adaptive
#           steps, STEPS steps; the end time and largest slip rate of the two
#           runs side by side and the pcg run's [QD-PCG] totals.  No bound.
# Both parts print solves, iterations per solve and seconds per solve of the
# pcg runs (the "[QD-PCG] step" lines summed).
#
# Usage (from miniapps/seas, after make -f cycle/cycle.mk seas_fd_cycle_driver):
#   tests/ucerf3d/test_qd_pcg_bp5.sh [WORKDIR] [ORDER=1] [NP=4] [STEPS=50]
# Environment:
#   FIXED_DT=auto  (the fixed step in s; auto: FIXED_DT_FACTOR (0.5) times
#                   the smallest step taken by the adaptive MUMPS run, which
#                   is then run first, also with ADAPTIVE=0)
#   TOL=1e-8  PCG_TOL=1e-12  PRECOND=aux_h1  GUESS=projection
#   (cloud, p = 1, 4 ranks, 50 steps: largest measure 6.5e-11 at 1e-12 and
#    1.1e-8 at 1e-10, both the largest slip rate)
#   SMOOTHER=      (empty: the deck default; on a GPU: l1_jacobi)
#   DEVICE=        (empty: the pcg runs on the host; else the pcg runs get
#                   [cycle].device_step = true and --device DEVICE --hypre
#                   HYPRE (default device); the MUMPS reference stays on the
#                   host)
#   REF_NP=        rank count of the MUMPS runs (default NP)
#   REF_DIR=       the WORKDIR of an earlier call with the same ORDER, STEPS
#                   and FIXED_DT (its reference decks must equal this call's):
#                   the MUMPS runs are not repeated
#   MPIRUN (default mpirun), MPIRUN_NP (its rank-count option, default -np)
# Exit code 0 = PASSED (the gate; a failed run of either part is exit 1).
# WORKDIR/{ref,pcg}_{fixed,adaptive} and WORKDIR/pcg_fixed_tol* are made new
# (ref_* not with REF_DIR).

set -euo pipefail
WORK=${1:-/tmp/seas_test_qd_pcg_bp5}
ORDER=${2:-1}
NP=${3:-4}
STEPS=${4:-50}
FIXED_DT=${FIXED_DT:-auto}
FIXED_DT_FACTOR=${FIXED_DT_FACTOR:-0.5}
TOL=${TOL:-1e-8}
PCG_TOL=${PCG_TOL:-1e-12}
PRECOND=${PRECOND:-aux_h1}
GUESS=${GUESS:-projection}
SMOOTHER=${SMOOTHER:-}
DEVICE=${DEVICE:-}
HYPRE=${HYPRE:-device}
ADAPTIVE=${ADAPTIVE:-1}
REPORT_TOLS=${REPORT_TOLS:-}
REF_DIR=${REF_DIR:-}
REF_NP=${REF_NP:-$NP}
MPIRUN=${MPIRUN:-mpirun}
NPFLAG=${MPIRUN_NP:--np}   # the launcher's rank-count option (ibrun: -n)
DRIVER=./seas_fd_cycle_driver
SRC=config/fd_cycle/bp5_qd_p2_1800yr.toml
PREFIX=bp5_sq1
[ -x "$DRIVER" ] || { echo "FAILED: $DRIVER not built"; exit 1; }
[ -n "$WORK" ] || { echo "FAILED: empty WORKDIR"; exit 1; }
[ -f "$SRC" ] || { echo "FAILED: no $SRC (run from miniapps/seas)"; exit 1; }
case "$ORDER" in 1|2) ;; *) echo "FAILED: ORDER $ORDER (1 or 2)"; exit 1 ;; esac
mkdir -p "$WORK"

# ---- The decks ----
OPT=$(grep -E '^petsc_options' "$SRC" | head -1 | sed -E 's/.*"(.*)".*/\1/')
[ -f "$OPT" ] || { echo "FAILED: the deck's petsc_options file '$OPT'"; exit 1; }
{ cat "$OPT"; echo "-ts_adapt_type none"; } > "$WORK/petsc_fixed.cfg"
# reference, adaptive: no Green's function table, the order, the prefix
sed -E -e '/^\[cycle\.qd\.green\]/,/^$/d' \
       -e "s/^order *=.*/order = $ORDER/" \
       -e "s/^prefix *=.*/prefix = \"$PREFIX\"/" "$SRC" > "$WORK/ref_adaptive.toml"
# pcg, adaptive
PCG_KEYS="solver = \"pcg\"\\npcg_rel_tol = $PCG_TOL\\npcg_preconditioner = \"$PRECOND\"\\npcg_guess = \"$GUESS\""
[ -z "$SMOOTHER" ] || PCG_KEYS="$PCG_KEYS\\npcg_smoother = \"$SMOOTHER\""
sed -E "s/^solver *= *\"mumps\".*\$/$PCG_KEYS/" "$WORK/ref_adaptive.toml" > "$WORK/pcg_adaptive.toml"
[ -z "$DEVICE" ] || sed -i -E 's/^\[cycle\]$/[cycle]\ndevice_step = true/' "$WORK/pcg_adaptive.toml"
# every edit took
check_decks () {   # deck names
   local f d
   for f in "$@"; do
      d="$WORK/$f.toml"
      grep -q '^\[cycle\.qd\.green\]' "$d" && ok=0
      grep -q "^order = $ORDER\$" "$d" || ok=0
      grep -q "^prefix = \"$PREFIX\"\$" "$d" || ok=0
      grep -q '^operators *= *"matrix"' "$d" || ok=0
      grep -q '^switching *= *false' "$d" || ok=0
      case "$f" in
         ref_*) grep -q '^solver *= *"mumps"' "$d" || ok=0 ;;
         pcg_*) grep -q '^solver = "pcg"$' "$d" && grep -q "^pcg_rel_tol = $PCG_TOL\$" "$d" || ok=0
                [ -z "$SMOOTHER" ] || grep -q "^pcg_smoother = \"$SMOOTHER\"\$" "$d" || ok=0
                [ -z "$DEVICE" ] || grep -q '^device_step = true$' "$d" || ok=0 ;;
      esac
      case "$f" in
         *_fixed) grep -q "^petsc_options = \"$WORK/petsc_fixed.cfg\"\$" "$d" \
                     && grep -q "^dt_initial = $FIXED_DT\$" "$d" || ok=0 ;;
      esac
   done
   [ "$ok" = 1 ] || { echo "FAILED: could not derive the decks from $SRC"; exit 1; }
}
ok=1
check_decks ref_adaptive pcg_adaptive
fixed_decks () {   # the fixed steps of both, of FIXED_DT
   local k
   for k in ref pcg; do
      sed -E -e "s#^petsc_options *=.*#petsc_options = \"$WORK/petsc_fixed.cfg\"#" \
             -e "s/^dt_initial *=.*/dt_initial = $FIXED_DT/" "$WORK/${k}_adaptive.toml" > "$WORK/${k}_fixed.toml"
   done
   check_decks ref_fixed pcg_fixed
}

DEVOPT=""
[ -z "$DEVICE" ] || DEVOPT="--device $DEVICE --hypre $HYPRE"

run () {   # NAME (ref_fixed ...) NP [driver options]
   local name=$1 np=$2; shift 2
   local d="$WORK/$name" t rc
   if [ -d "$d" ]; then rm -r "$d"; fi
   mkdir "$d"
   t=$(date +%s)
   # shellcheck disable=SC2086
   $MPIRUN $NPFLAG "$np" $DRIVER --deck "$WORK/$name.toml" --output-dir "$d" \
      --max-steps "$STEPS" "$@" > "$d/run.log" 2>&1 && rc=0 || rc=$?
   echo "   $name: exit $rc in $(( $(date +%s) - t )) s ($np rank(s))"
   if [ "$rc" != 0 ]; then tail -20 "$d/run.log"; echo "FAILED: S-Q1: the run $name"; exit 1; fi
   grep -a -hE "^ *QD stages: |^Device configuration|^hypre: " "$d/run.log" | sed 's/^/      /'
   grep -a -hF "[QD-SOLVER]" "$d/run.log" | cut -c1-400 | sed 's/^/      /' || true
}
ref () {   # fixed|adaptive: the MUMPS run, or the one of REF_DIR
   local name=ref_$1
   if [ -n "$REF_DIR" ]; then
      [ -f "$REF_DIR/$name/${PREFIX}_global.txt" ] || { echo "FAILED: no $REF_DIR/$name"; exit 1; }
      # the same deck but for the path of the options file, and that file
      diff -q <(grep -v '^petsc_options' "$REF_DIR/$name.toml") <(grep -v '^petsc_options' "$WORK/$name.toml") > /dev/null \
         && cmp -s "$REF_DIR/petsc_fixed.cfg" "$WORK/petsc_fixed.cfg" \
         || { echo "FAILED: $REF_DIR/$name.toml is not this call's reference deck"; exit 1; }
      REFRUN="$REF_DIR/$name"; echo "   $name: from $REF_DIR"
   else
      run "$name" "$REF_NP"; REFRUN="$WORK/$name"
   fi
}
pcg_totals () {   # run.log: solves, iterations per solve, seconds per solve
   # "[QD-PCG] step N: S solves, I iterations (..), T s per solve (rank 0), .."
   grep -a -F "[QD-PCG] step" "$1" | awk -v what="$2" '
      { for (i = 1; i <= NF; i++) {
           if ($i == "solves,") s = $(i - 1)
           if ($i == "iterations") it = $(i - 1)
           if ($i == "s" && $(i + 1) == "per") sec = $(i - 1) }
        S += s; I += it; T += s * sec; n++ }
      END { if (S > 0) printf "   S-Q1 %s: %d steps, %d solves, %.2f iterations per solve, %.4g s per solve (rank 0)\n", what, n, S, I / S, T / S
            else { print "FAILED: no [QD-PCG] lines (" what ")"; exit 1 } }'
}

echo "S-Q1: BP5 1000 m, p = $ORDER, $NP rank(s) (MUMPS: ${REF_DIR:-$REF_NP rank(s)}), $STEPS steps; pcg: $PRECOND, guess $GUESS, rel_tol $PCG_TOL${SMOOTHER:+, smoother $SMOOTHER}${DEVICE:+, --device $DEVICE --hypre $HYPRE}"

# ---- The fixed step ----
# FIXED_DT = auto: FIXED_DT_FACTOR times the smallest step that the adaptive
# MUMPS run took.  The steps taken are the differences of the times of rows
# of its step table with consecutive step numbers (the table's time is in
# years; its dt column is the proposal for the next step, not a step taken,
# and a quiet run prints only every 10th row).  A set number does not carry
# over: 0.01 s, near the adaptive steps at p = 1, made the MUMPS run at
# p = 2 grow without bound in 4 steps (Vista job 1187633, Horizon 115873).
REFADAPT=""
if [ "$FIXED_DT" = auto ]; then
   ref adaptive; REFADAPT="$REFRUN"
   YR=31557600   # the driver's year, checked on the next line
   grep -q -E 'seconds_per_year *= *365\.25 *\* *24\.0 *\* *3600\.0 *;' config/bp5_params.hpp \
      || { echo "FAILED: config/bp5_params.hpp: seconds_per_year is not 365.25 * 24.0 * 3600.0"; exit 1; }
   FIXED_DT=$( { grep -a -E '^ +[0-9]+ +[0-9.]+e[+-][0-9]+ +[0-9.]+e[+-][0-9]+ +[0-9.]+e[+-][0-9]+ ' "$REFADAPT/run.log" || true; } \
              | awk -v f="$FIXED_DT_FACTOR" -v yr="$YR" '
                   { if (have && $1 == s0 + 1) { d = ($2 - t0) * yr; if (d > 0 && (!n || d < m)) m = d; n++ }
                     s0 = $1; t0 = $2; have = 1 }
                   END { if (n > 0 && m > 0) printf "%.2e %.3e %d", f * m, m, n }')
   [ -n "$FIXED_DT" ] || { echo "FAILED: no two consecutive rows in the step table of $REFADAPT/run.log"; exit 1; }
   echo "   S-Q1 fixed step: ${FIXED_DT%% *} s = $FIXED_DT_FACTOR x the smallest step taken by the adaptive MUMPS run ($(echo "$FIXED_DT" | cut -d' ' -f2) s, of $(echo "$FIXED_DT" | cut -d' ' -f3) steps seen)"
   FIXED_DT=${FIXED_DT%% *}
fi
fixed_decks

# ---- Gate: fixed steps ----
ref fixed
# shellcheck disable=SC2086
run pcg_fixed "$NP" $DEVOPT
pcg_totals "$WORK/pcg_fixed/run.log" "fixed steps of $FIXED_DT s, pcg_rel_tol $PCG_TOL"
columns () {   # RUN_DIR: the largest relative difference of a single column, no bound
   python3 tests/cycle/compare_runs.py "$REFRUN" "$PREFIX" "$1" "$PREFIX" --tol "$TOL" > "$1/compare_columns.txt" 2>&1 || true
   python3 - "$1/compare_columns.txt" <<'EOF'
import re, sys
worst = (0.0, 'none')
for line in open(sys.argv[1]):
    m = re.match(r'\s*(ok|FAIL)\s+(\S+):.*per column:(.*)', line)
    if m:
        for v in m.group(3).split():
            try:
                x = float(v)
            except ValueError:
                continue
            if x > worst[0]:
                worst = (x, m.group(2))
print("   S-Q1 (no bound) largest relative difference of a single column: %.2e (%s)" % worst)
EOF
}
rc=0
python3 tests/ucerf3d/sq1_compare.py "$REFRUN" "$WORK/pcg_fixed" "$PREFIX" --tol "$TOL" \
   > "$WORK/compare_fixed.txt" 2>&1 || rc=1
grep -E "FAIL|largest measure|no bound|PASSED|FAILED" "$WORK/compare_fixed.txt" | cut -c1-240 || true
columns "$WORK/pcg_fixed"

# ---- Report: other tolerances on the fixed steps ----
REFFIXED="$REFRUN"
for t in $REPORT_TOLS; do
   name="pcg_fixed_tol$t"
   sed -E "s/^pcg_rel_tol *=.*/pcg_rel_tol = $t/" "$WORK/pcg_fixed.toml" > "$WORK/$name.toml"
   grep -q "^pcg_rel_tol = $t\$" "$WORK/$name.toml" || { echo "FAILED: could not set pcg_rel_tol = $t"; exit 1; }
   # shellcheck disable=SC2086
   run "$name" "$NP" $DEVOPT
   pcg_totals "$WORK/$name/run.log" "fixed steps of $FIXED_DT s, pcg_rel_tol $t (no bound)"
   python3 tests/ucerf3d/sq1_compare.py "$REFFIXED" "$WORK/$name" "$PREFIX" --tol "$TOL" > "$WORK/compare_$name.txt" 2>&1 || true
   echo "   S-Q1 (no bound) pcg_rel_tol $t: $(grep -E "largest measure" "$WORK/compare_$name.txt" | sed -E 's/^ +//')"
done

# ---- Report: adaptive steps ----
if [ "$ADAPTIVE" = 1 ]; then
   if [ -n "$REFADAPT" ]; then REFRUN="$REFADAPT"; else ref adaptive; fi
   # shellcheck disable=SC2086
   run pcg_adaptive "$NP" $DEVOPT
   pcg_totals "$WORK/pcg_adaptive/run.log" "adaptive steps"
   echo "   S-Q1 adaptive, last row of the global file (time [s], log10 of the largest slip rate):"
   echo "      mumps $(tail -1 "$REFRUN/${PREFIX}_global.txt")"
   echo "      pcg   $(tail -1 "$WORK/pcg_adaptive/${PREFIX}_global.txt")"
fi

WHERE="host"; [ -z "$DEVICE" ] || WHERE="--device $DEVICE --hypre $HYPRE"
if [ "$rc" = 0 ]; then
   echo "PASSED: S-Q1: BP5 1000 m p = $ORDER, PCG ($WHERE, pcg_rel_tol $PCG_TOL) against MUMPS, fault fields within $TOL, $NP rank(s), $STEPS fixed steps of $FIXED_DT s"
else
   echo "FAILED: S-Q1: BP5 1000 m p = $ORDER, PCG ($WHERE, pcg_rel_tol $PCG_TOL) against MUMPS, fault fields, bound $TOL, $NP rank(s), $STEPS fixed steps of $FIXED_DT s"
fi
exit "$rc"
