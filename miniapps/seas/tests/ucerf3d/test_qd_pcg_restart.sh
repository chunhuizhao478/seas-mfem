#!/bin/bash
# test_qd_pcg_restart.sh — UCERF 3-D plan rev5, Q1.3, test U-Q4: with the QD
# stage solve by PCG (projection guess, tolerance rule) a restart from a
# checkpoint repeats the uninterrupted run: the same PCG iterations and
# tolerances in every step after the checkpoint, and the same bits in every
# output row and in the final checkpoint.
#
#   tests/cycle/test_cycle_restart.sh runs the three driver runs (full: 2K
#   steps; split: K steps, then --restart to 2K) and compares the files byte
#   for byte.  This script then compares the [QD-PCG] log lines of steps
#   K+1 .. 2K of the two runs (solves, iterations, tolerances, basis size;
#   the seconds are left out).
#
# Usage (from miniapps/seas, after make -f cycle/cycle.mk seas_fd_cycle_driver):
#   tests/ucerf3d/test_qd_pcg_restart.sh [DECK] [WORKDIR] [K=3] [NP=1]
# Exit code 0 = PASSED.

set -euo pipefail
DECK=${1:-tests/ucerf3d/configs/T-bend_qd_pcg.toml}
WORK=${2:-/tmp/seas_test_qd_pcg_restart}
K=${3:-3}
NP=${4:-1}

tests/cycle/test_cycle_restart.sh "$DECK" "$WORK" "$K" "$NP"

lines() {   # [QD-PCG] lines of steps > K, without the seconds
   grep -F "[QD-PCG] step" "$1" | sed -E 's/, [0-9.]+ s per solve \(rank 0\)//' \
      | awk -v k="$K" '{s=$3; sub(":","",s); if (s+0 > k) print}'
}
lines "$WORK/full/run.log" > "$WORK/pcg_full.txt"
lines "$WORK/split/run2.log" > "$WORK/pcg_split.txt"
n=$(wc -l < "$WORK/pcg_full.txt")
if [ "$n" -ne "$K" ]; then
   echo "FAILED: U-Q4: $n [QD-PCG] lines after step $K in the full run, expected $K"; exit 1
fi
if cmp -s "$WORK/pcg_full.txt" "$WORK/pcg_split.txt"; then
   echo "PASSED: U-Q4: the restart repeats the PCG iterations and tolerances of steps $((K + 1)) to $((2 * K))"
   sed 's/^/   /' "$WORK/pcg_split.txt"
else
   echo "FAILED: U-Q4: the [QD-PCG] lines after the checkpoint differ"
   diff "$WORK/pcg_full.txt" "$WORK/pcg_split.txt" | head -20
   exit 1
fi
