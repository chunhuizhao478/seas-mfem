#!/bin/bash
# tests/ucerf3d/test_qd_pilot_timing.sh - UCERF 3-D plan rev5, Q2.1, check
# S-Q2: the time of the QD stage solve on the 2 km pilot.
#
#   test_qd_pilot_timing.sh WORKDIR [ORDER=2] [NP=4] [STEPS=200]
#   (from miniapps/seas; seas_fd_cycle_driver built)
#
# Runs STEPS adaptive QD steps (DP5, one volume solve per stage) of
# ucerf3d/configs/ucerf3d_pilot_qd_A.toml once per starting guess of GUESSES
# ("last projection") and prints, per run, the solves, the iterations per
# solve and the seconds per solve (from the driver's "[QD-PCG] step" lines),
# the AMG setup time and the wall time of the run.  It measures only.  A
# run fails if it does not finish, if its log does not show the path asked
# for (stage operators; the preconditioner aux_h1 and the smoother; the
# guess and its vectors; with DEVICE, the device and hypre on the device),
# or if it has another number of "[QD-PCG] step" lines than STEPS.
#
# Environment:
#   DECK      the source deck [ucerf3d/configs/ucerf3d_pilot_qd_A.toml]
#   MESH      mesh path written into the derived decks [the deck's own]
#   GUESSES   starting guesses, one run each ["last projection"]: last,
#             projection (the deck's pcg_guess_vectors, default 8) or
#             projectionM (M vectors, e.g. projection4 projection16)
#   PCG_TOL   pcg_rel_tol [the deck's]
#   SMOOTHER  pcg_smoother [none: the default, l1 Gauss-Seidel] or
#             l1_jacobi (the device needs it)
#   NORMALS   [fault_geometry] vertex_normals [the deck's]: face or averaged
#   DEVICE    --device value (cuda, debug) [none: host]; HYPRE its --hypre
#             value [device]
#   MPIRUN    launcher [mpirun]; MPIRUN_NP its rank-count option [-np];
#             MPIRUN_NP=none: the launcher is called without a rank count
#             (a bare "ibrun" starts the job's ranks, one per core, pinned)
set -uo pipefail
export LC_ALL=C LANG=C
WORK=${1:-}
ORDER=${2:-2}
NP=${3:-4}
STEPS=${4:-200}
DECK=${DECK:-ucerf3d/configs/ucerf3d_pilot_qd_A.toml}
MESH=${MESH:-}
GUESSES=${GUESSES:-last projection}
PCG_TOL=${PCG_TOL:-}
SMOOTHER=${SMOOTHER:-}
NORMALS=${NORMALS:-}
DEVICE=${DEVICE:-}
HYPRE=${HYPRE:-device}
MPIRUN=${MPIRUN:-mpirun}
NPFLAG=${MPIRUN_NP:--np}
DRIVER=./seas_fd_cycle_driver
[ -x "$DRIVER" ] || { echo "FAILED: $DRIVER not built"; exit 1; }
[ -n "$WORK" ] || { echo "FAILED: empty WORKDIR"; exit 1; }
[ -f "$DECK" ] || { echo "FAILED: no $DECK (run from miniapps/seas)"; exit 1; }
case "$ORDER" in 1|2) ;; *) echo "FAILED: ORDER $ORDER (1 or 2)"; exit 1 ;; esac
case "$NORMALS" in ""|face|averaged) ;; *) echo "FAILED: NORMALS '$NORMALS' (face or averaged)"; exit 1 ;; esac
# the smoother as the driver's [QD-SOLVER] line names it (solver/qd_linear_solver.hpp)
case "$SMOOTHER" in
   "")        SMOOTHER_SAYS="PCG + aux_h1 (1 l1-GS sweep," ;;
   l1_jacobi) SMOOTHER_SAYS="PCG + aux_h1 (2 l1-Jacobi sweeps," ;;
   *) echo "FAILED: SMOOTHER '$SMOOTHER' (none or l1_jacobi)"; exit 1 ;;
esac
mkdir -p "$WORK"

# ---- The decks: one per guess ----
derive () {   # NAME GUESS VECTORS: $WORK/pcg_NAME.toml
   local n=$1 g=$2 m=$3 d="$WORK/pcg_$1.toml" ok=1
   sed -E -e "s/^order *=.*/order = $ORDER/" \
          -e "s/^pcg_guess *=.*/pcg_guess = \"$g\"/" \
          -e "s/^prefix *=.*/prefix = \"pilot_$n\"/" "$DECK" > "$d"
   [ -z "$m" ] || sed -i -E "s/^(pcg_guess = .*)\$/\\1\\npcg_guess_vectors = $m/" "$d"
   [ -z "$MESH" ] || sed -i -E "s#^path *=.*#path = \"$MESH\"#" "$d"
   [ -z "$PCG_TOL" ] || sed -i -E "s/^pcg_rel_tol *=.*/pcg_rel_tol = $PCG_TOL/" "$d"
   [ -z "$SMOOTHER" ] || sed -i -E "s/^(pcg_guess = .*)\$/\\1\\npcg_smoother = \"$SMOOTHER\"/" "$d"
   [ -z "$DEVICE" ] || sed -i -E 's/^\[cycle\]$/[cycle]\ndevice_step = true/' "$d"
   [ -z "$NORMALS" ] || sed -i -E "s/^vertex_normals *=.*/vertex_normals = \"$NORMALS\"/" "$d"
   # every edit took, and the deck is a QD-only PCG deck with stage operators
   grep -q "^order = $ORDER\$" "$d" || ok=0
   grep -q "^pcg_guess = \"$g\"\$" "$d" || ok=0
   grep -q "^prefix = \"pilot_$n\"\$" "$d" || ok=0
   [ -z "$m" ] || grep -q "^pcg_guess_vectors = $m\$" "$d" || ok=0
   grep -q '^solver *= *"pcg"' "$d" || ok=0
   grep -q '^operators *= *"matrix"' "$d" || ok=0
   grep -q '^switching *= *false' "$d" || ok=0
   [ -z "$MESH" ] || grep -q "^path = \"$MESH\"\$" "$d" || ok=0
   [ -z "$PCG_TOL" ] || grep -q "^pcg_rel_tol = $PCG_TOL\$" "$d" || ok=0
   [ -z "$SMOOTHER" ] || grep -q "^pcg_smoother = \"$SMOOTHER\"\$" "$d" || ok=0
   [ -z "$DEVICE" ] || grep -q '^device_step = true$' "$d" || ok=0
   [ -z "$NORMALS" ] || grep -q "^vertex_normals = \"$NORMALS\"\$" "$d" || ok=0
   [ "$ok" = 1 ] || { echo "FAILED: could not derive pcg_$n.toml from $DECK"; exit 1; }
}

DEVOPT=""
[ -z "$DEVICE" ] || DEVOPT="--device $DEVICE --hypre $HYPRE"
LAUNCH="$MPIRUN $NPFLAG $NP"
[ "$NPFLAG" != none ] || LAUNCH="$MPIRUN"

totals () {   # run.log LABEL: solves, iterations per solve, seconds per solve
   # "[QD-PCG] step N: S solves, I iterations (..), T s per solve (rank 0), .."
   grep -a -F "[QD-PCG] step" "$1" | awk -v what="$2" '
      { for (i = 1; i <= NF; i++) {
           if ($i == "solves,") s = $(i - 1)
           if ($i == "iterations") it = $(i - 1)
           if ($i == "s" && $(i + 1) == "per") sec = $(i - 1) }
        S += s; I += it; T += s * sec; n++
        if (sec > mx) { mx = sec; mxn = n } }
      END { if (S > 0) printf "   S-Q2 %s: %d steps, %d solves, %.2f iterations per solve, %.4g s per solve (rank 0), %.4g s in solves; slowest step %d at %.4g s per solve\n", what, n, S, I / S, T / S, T, mxn, mx
            else printf "   S-Q2 %s: no [QD-PCG] step line\n", what }'
}

echo "S-Q2: $DECK, p = $ORDER, $NP rank(s), $STEPS adaptive steps, guesses: $GUESSES${DEVICE:+, device $DEVICE (hypre: $HYPRE)}${SMOOTHER:+, smoother $SMOOTHER}"
echo "   launcher: $LAUNCH"
fail=0
for n in $GUESSES; do
   g=$n; m=""; says="guess: $n"
   case "$n" in
      last|projection) ;;
      projection[1-9]*) g=projection; m=${n#projection}
         case "$m" in *[!0-9]*) echo "FAILED: guess '$n'"; exit 1 ;; esac
         says="guess: projection on $m vectors" ;;
      *) echo "FAILED: guess '$n'"; exit 1 ;;
   esac
   derive "$n" "$g" "$m"
   d="$WORK/pcg_$n"
   if [ -d "$d" ]; then rm -r "$d"; fi
   mkdir "$d"
   t=$(date +%s)
   # shellcheck disable=SC2086
   $LAUNCH $DRIVER --deck "$WORK/pcg_$n.toml" --output-dir "$d" --max-steps "$STEPS" $DEVOPT \
      > "$d/run.log" 2>&1 && rc=0 || rc=$?
   echo "   pcg_$n: exit $rc in $(( $(date +%s) - t )) s"
   if [ "$rc" != 0 ]; then tail -20 "$d/run.log"; echo "FAILED: S-Q2: the run pcg_$n"; fail=1; continue; fi
   grep -a -hE "^ *QD stages: |^Device configuration|^hypre: |^  commit: |^ *TS steps: |^ *step rejections: |^ *final time: " "$d/run.log" | sed 's/^/      /'
   grep -a -hF "[QD-SOLVER]" "$d/run.log" | cut -c1-400 | sed 's/^/      /' || true
   grep -a -q "^ *QD stages: matrix" "$d/run.log" || { echo "FAILED: S-Q2: pcg_$n did not run the stage operators"; fail=1; }
   grep -a -F "[QD-SOLVER]" "$d/run.log" | grep -a -q -F "$SMOOTHER_SAYS" \
      || { echo "FAILED: S-Q2: pcg_$n: the solver line does not say \"$SMOOTHER_SAYS\""; fail=1; }
   grep -a -q "$says" "$d/run.log" || { echo "FAILED: S-Q2: pcg_$n: the solver line does not say \"$says\""; fail=1; }
   # the driver prints "vertex normals averaged (...)" only with averaged normals
   case "$NORMALS" in
      averaged) grep -a -q "^ *vertex normals averaged" "$d/run.log" \
                   || { echo "FAILED: S-Q2: pcg_$n: no averaged vertex normals in the log"; fail=1; } ;;
      face)     ! grep -a -q "^ *vertex normals averaged" "$d/run.log" \
                   || { echo "FAILED: S-Q2: pcg_$n: averaged vertex normals in the log, face asked"; fail=1; } ;;
   esac
   grep -a -h "^ *vertex normals averaged" "$d/run.log" | cut -c1-160 | sed 's/^ */      /' || true
   if [ -n "$DEVICE" ]; then
      grep -a -q "^Device configuration: $DEVICE" "$d/run.log" || { echo "FAILED: S-Q2: pcg_$n did not run on $DEVICE"; fail=1; }
      [ "$HYPRE" != device ] || grep -a -q "^hypre: on the device" "$d/run.log" \
         || { echo "FAILED: S-Q2: pcg_$n: hypre not on the device"; fail=1; }
   fi
   nl=$(grep -a -c -F "[QD-PCG] step" "$d/run.log")
   [ "$nl" = "$STEPS" ] || { echo "FAILED: S-Q2: pcg_$n: $nl step lines, $STEPS asked"; fail=1; }
   totals "$d/run.log" "$n"
done
[ "$fail" = 0 ] || { echo "FAILED: S-Q2 (p = $ORDER, $NP rank(s))"; exit 1; }
echo "PASSED: S-Q2: pilot QD timing, p = $ORDER, $NP rank(s), $STEPS steps, guesses: $GUESSES"
