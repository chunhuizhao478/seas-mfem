#!/bin/bash
# Gates of the fault-free wave driver (wave plan rev7, phase W1), on the box of
# wave/configs/w1_box.toml.  Run from miniapps/seas (make test-wave-prop).
#
#   D-1   host: the driver's final U and Udot equal, byte for byte, those of
#         the hand loop (seas_test_wave_prop --reference), with the
#         matrix-free product at orders 2 and 5 and with the assembled
#         product at order 2, on 1, 2 and 4 ranks.
#   D-1r  refusals: a deck with [friction], with [stress], with
#         [nucleation], with an unknown table, without [mesh] order, and a
#         mesh attribute that no boundary list holds each stop the driver with
#         a message.
#   D-1k  the same with Kelvin-Voigt damping ([numerics] kv_eta = 0.1, cfl 0.5): driver
#         against hand loop byte for byte (matrix-free orders 2 and 5,
#         assembled order 2; 1 and 2 ranks), and debug device against host.
#   D-1m  the same with a layered material (two layers, jump at 15 km, a mesh
#         surface): driver against hand loop byte for byte (order 2, 1 and 2
#         ranks); a jump at 10 km (inside elements) and a layer without
#         "interp" each stop the driver with a message.
#   GD0   the debug device against the host (both matrix-free): relative
#         difference of U and of Udot <= 1e-12, orders 2 and 5, on 1, 2 and 4
#         ranks; the log must say the device step ran.
#
# Environment: MPIRUN (default "mpirun"), NP_FLAG (default "-np"),
# W1_WORK (work directory, default a new temporary one), W1_STEPS (default 40),
# W1_COMMIT (the commit named in the driver logs, default "gate-run"),
# W1_TIMEOUT (seconds per program run, default 300; a run that takes longer
# fails its gate).
set -u
MPIRUN="timeout ${W1_TIMEOUT:-300} ${MPIRUN:-mpirun}"
NP_FLAG=${NP_FLAG:--np}
STEPS=${W1_STEPS:-40}
WORK=${W1_WORK:-$(mktemp -d)}
DECK=wave/configs/w1_box.toml
COMMIT=${W1_COMMIT:-gate-run}
mkdir -p "$WORK"
fail=0
say() { echo "[w1-gates] $*"; }
check() { if [ "$1" -eq 0 ]; then say "PASS $2"; else say "FAIL $2"; fail=1; fi; }

./seas_test_wave_prop --write-mesh "$WORK/box.mesh" --n 2 > "$WORK/mesh.log" 2>&1
check $? "mesh written ($(tail -1 "$WORK/mesh.log"))"

drv() {   # drv NP TAG args... : the driver, log to $WORK/TAG.log
   local np=$1 tag=$2; shift 2
   $MPIRUN $NP_FLAG "$np" ./seas_wave_prop_driver --config "$DECK" --mesh "$WORK/box.mesh" \
      --max-steps "$STEPS" --dump-final "$WORK/$tag" --commit "$COMMIT" "$@" > "$WORK/$tag.log" 2>&1
}
pair() {   # pair GATE NP P MF TAG : driver against hand loop on deck $DECK, byte for byte
   local gate=$1 np=$2 p=$3 mf=$4 tag=$5 rc out
   drv "$np" "drv_$tag" --order "$p" --matrix-free "$mf"
   rc=$?
   [ $rc -eq 0 ] || { check $rc "$gate driver run $tag (see $WORK/drv_$tag.log)"; return; }
   $MPIRUN $NP_FLAG "$np" ./seas_test_wave_prop --reference --config "$DECK" \
      --mesh "$WORK/box.mesh" --order "$p" --matrix-free "$mf" --steps "$STEPS" \
      --dump "$WORK/ref_$tag" > "$WORK/ref_$tag.log" 2>&1
   rc=$?
   [ $rc -eq 0 ] || { check $rc "$gate reference run $tag (see $WORK/ref_$tag.log)"; return; }
   out=$($MPIRUN $NP_FLAG "$np" ./seas_test_wave_prop --compare "$WORK/drv_$tag" "$WORK/ref_$tag" 2>&1)
   check $? "$gate $tag: $(echo "$out" | grep '^compare' | sed 's/^compare [^ ]* [^ ]* //')"
}

# ---- D-1
for np in 1 2 4; do
   for case in "2 1" "5 1" "2 0"; do
      set -- $case
      pair D-1 "$np" "$1" "$2" "p${1}_mf${2}_np${np}"
   done
done
grep -q "^  commit: $COMMIT$" "$WORK/drv_p5_mf1_np1.log"
check $? "D-1 the log names the commit it was given"

# ---- D-1r
refuse() {   # refuse NAME PATTERN MESH : deck $WORK/NAME.toml must stop the driver with PATTERN
   local name=$1 pat=$2 mesh=$3
   $MPIRUN $NP_FLAG 1 ./seas_wave_prop_driver --config "$WORK/$name.toml" --mesh "$mesh" \
      --order 2 --max-steps 2 > "$WORK/$name.log" 2>&1
   local rc=$?
   if [ $rc -ne 0 ] && grep -q -- "$pat" "$WORK/$name.log"; then check 0 "D-1r $name refused ($pat)"
   else check 1 "D-1r $name: exit $rc, message '$pat' $(grep -c -- "$pat" "$WORK/$name.log") time(s) (see $WORK/$name.log)"; fi
}
for t in friction stress nucleation; do
   { cat "$DECK"; printf '\n[%s]\nx = 1\n' "$t"; } > "$WORK/with_$t.toml"
   refuse "with_$t" "\[$t\] belongs to a run with a fault" "$WORK/box.mesh"
done
{ cat "$DECK"; printf '\n[sources]\nx = 1\n'; } > "$WORK/with_unknown.toml"
refuse with_unknown "unknown key 'sources'" "$WORK/box.mesh"
sed 's/^absorbing_attrs = \[5\]/absorbing_attrs = [6]/' "$DECK" > "$WORK/attr_missing.toml"
refuse attr_missing "boundary attribute 5 is in neither" "$WORK/box.mesh"
grep -v '^order = ' "$DECK" > "$WORK/no_order.toml"
$MPIRUN $NP_FLAG 1 ./seas_wave_prop_driver --config "$WORK/no_order.toml" --mesh "$WORK/box.mesh" \
   --max-steps 2 > "$WORK/no_order.log" 2>&1
rc=$?
grep -q "\[mesh\] needs path and order" "$WORK/no_order.log" && [ $rc -ne 0 ]
check $? "D-1r no_order refused ([mesh] needs path and order)"

# ---- D-1k
BASE_DECK=$DECK
# cfl 0.5 as in the rupture decks with kv_eta = 0.1: the damping term lowers the
# stable step (at cfl 0.9 this box grows without bound, measured 12-04)
sed 's/^cfl = 0.9$/cfl = 0.5\nkv_eta = 0.1/' "$BASE_DECK" > "$WORK/kv.toml"
grep -q '^kv_eta = 0.1$' "$WORK/kv.toml"
check $? "D-1k deck with kv_eta written"
DECK="$WORK/kv.toml"
for np in 1 2; do
   for case in "2 1" "5 1" "2 0"; do
      set -- $case
      pair D-1k "$np" "$1" "$2" "kv_p${1}_mf${2}_np${np}"
   done
   grep -q "Kelvin-Voigt: eta_bar = 0.1" "$WORK/drv_kv_p5_mf1_np${np}.log"
   check $? "D-1k np${np}: the driver log shows the damping"
   for p in 2 5; do
      drv "$np" "dbg_kv_p${p}_np${np}" --order "$p" --matrix-free 1 --device debug
      rc=$?
      [ $rc -eq 0 ] || { check $rc "D-1k debug-device run p${p}_np${np} (see $WORK/dbg_kv_p${p}_np${np}.log)"; continue; }
      grep -q "device step: yes" "$WORK/dbg_kv_p${p}_np${np}.log"
      check $? "D-1k p${p}_np${np}: the device step ran"
      out=$($MPIRUN $NP_FLAG "$np" ./seas_test_wave_prop --compare "$WORK/drv_kv_p${p}_mf1_np${np}" \
               "$WORK/dbg_kv_p${p}_np${np}" --tol 1e-12 2>&1)
      check $? "D-1k debug against host p${p}_np${np}: $(echo "$out" | grep '^compare' | sed 's/^compare [^ ]* [^ ]* //')"
   done
done

# ---- D-1m
layers() {   # layers JUMP [KEY_TO_DROP] : the base deck plus two layers with a jump at JUMP m
   cat "$BASE_DECK"
   printf '\n[material]\nkind = "depth_profile_1d"\ndepth_axis = "z"\n'
   printf '\n[[material_profile.layer]]\ndepth_top_m = 0.0\ndepth_bot_m = %s\nvp_ms = 4000.0\nvs_ms = 2300.0\nrho_kgm3 = 2500.0\ninterp = "constant"\n' "$1"
   printf '\n[[material_profile.layer]]\ndepth_top_m = %s\ndepth_bot_m = 30000.0\nvp_ms = 6000.0\nvs_ms = 3464.0\nrho_kgm3 = 2670.0\n' "$1"
   [ "${2:-}" = interp ] || printf 'interp = "constant"\n'
}
layers 15000.0 > "$WORK/layered.toml"
DECK="$WORK/layered.toml"
for np in 1 2; do
   pair D-1m "$np" 2 1 "lay_p2_mf1_np${np}"
done
grep -q "material: depth_profile_1d" "$WORK/drv_lay_p2_mf1_np1.log" && grep -q "jumps at depth 15000 m" "$WORK/drv_lay_p2_mf1_np1.log"
check $? "D-1m the driver log shows the layers and the jump at 15000 m"
DECK=$BASE_DECK
layers 10000.0 > "$WORK/layered_cut.toml"
refuse layered_cut "256 elements have vertices above and below the jump" "$WORK/box.mesh"
layers 15000.0 interp > "$WORK/layered_nokey.toml"
refuse layered_nokey "needs interp" "$WORK/box.mesh"

# ---- GD0
for np in 1 2 4; do
   for p in 2 5; do
      tag="p${p}_np${np}"
      drv "$np" "dbg_$tag" --order "$p" --matrix-free 1 --device debug
      rc=$?
      [ $rc -eq 0 ] || { check $rc "GD0 debug-device run $tag (see $WORK/dbg_$tag.log)"; continue; }
      grep -q "device step: yes" "$WORK/dbg_$tag.log"
      check $? "GD0 $tag: the device step ran ($(grep 'Device configuration' "$WORK/dbg_$tag.log"))"
      grep -q "device step: no" "$WORK/drv_p${p}_mf1_np${np}.log"
      check $? "GD0 $tag: the host run is a host run"
      out=$($MPIRUN $NP_FLAG "$np" ./seas_test_wave_prop --compare "$WORK/drv_p${p}_mf1_np${np}" \
               "$WORK/dbg_$tag" --tol 1e-12 2>&1)
      check $? "GD0 $tag: $(echo "$out" | grep '^compare' | sed 's/^compare [^ ]* [^ ]* //')"
   done
done

if [ $fail -eq 0 ]; then say "ALL PASS (work directory $WORK)"; else say "SOME FAILED (work directory $WORK)"; fi
exit $fail
