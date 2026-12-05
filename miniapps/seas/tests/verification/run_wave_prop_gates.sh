#!/bin/bash
# Gates of the fault-free wave driver (wave plan rev7, phases W1 and W2), on the
# box of wave/configs/w1_box.toml (W1) and w2_box_source.toml (W2).  Run from
# miniapps/seas (make test-wave-prop).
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
# Phase W2, the point source (theory: docs/features/cvmsi-wave/theory/point-source.md):
#   U1    net force of the nodal load: |sum b| <= 1e-12 |M|/h, orders 1 to 6,
#         1, 2 and 4 ranks, for a source in an element, on a face, on an edge
#         and on a vertex (seas_test_wave_prop --source-checks).
#   U2    first moment of the nodal load equals M to 1e-12, same cases.
#   U3    the number of elements holding each source equals the count from the
#         mesh's tables, and the load on 2 and on 4 ranks equals the load on 1
#         rank entry by entry to 1e-13.
#   U4    no source: the W1 gates above run through the operator with the
#         source hook (driver against hand loop, byte for byte).  That the
#         bytes are those of the commit before the hook is a one-off check
#         recorded in the implementation doc (the script has no old binary).
#   U5    the source tool: python3 scripts/wave/test_make_source.py (needs
#         pyproj).
#   S-1   the driver with the two sources of w2_box_source.toml against the
#         hand loop, byte for byte (matrix-free orders 2 and 5, assembled order
#         2; 1, 2 and 4 ranks); the log names both sources and their element
#         counts (1 and 48).
#   S-1r  refusals: a source without stf, with another stf, with t0 < 0, with
#         an unknown key, with five tensor components, and outside the mesh
#         each stop the driver with a message.
#   GD1   the same deck on the debug device against the host: relative
#         difference of U and of Udot <= 1e-12, orders 2 and 5, 1, 2 and 4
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

# ============================================================ phase W2
# ---- U1, U2, U3
for p in 1 2 3 4 5 6; do
   for np in 1 2 4; do
      $MPIRUN $NP_FLAG "$np" ./seas_test_wave_prop --source-checks --mesh "$WORK/box.mesh" \
         --order "$p" --dump-load "$WORK/load_p${p}_np${np}" > "$WORK/sc_p${p}_np${np}.log" 2>&1
      rc=$?
      npass=$(grep -c '^PASS' "$WORK/sc_p${p}_np${np}.log")
      nfail=$(grep -c '^FAIL' "$WORK/sc_p${p}_np${np}.log")
      [ $rc -eq 0 ] && [ "$npass" -eq 13 ] && [ "$nfail" -eq 0 ]
      check $? "U1 U2 U3 p${p}_np${np}: $npass of 13 checks pass, $nfail fail; largest: $(grep '^PASS U1\|^FAIL U1' "$WORK/sc_p${p}_np${np}.log" | sed 's/.*ratio \([^ ]*\).*/\1/' | sort -g | tail -1) (U1 ratio), $(grep '^PASS U2\|^FAIL U2' "$WORK/sc_p${p}_np${np}.log" | sed 's/.*= \([^ ]*\) (needs.*/\1/' | sort -g | tail -1) (U2) (see $WORK/sc_p${p}_np${np}.log)"
   done
   for np in 2 4; do
      out=$(./seas_test_wave_prop --compare-load "$WORK/load_p${p}_np1" 1 "$WORK/load_p${p}_np${np}" "$np" 2>&1)
      check $? "U3 p${p}: load on $np ranks against 1 rank: $(echo "$out" | grep '^compare-load' | sed 's/^compare-load .*rank(s)): //')"
   done
done

# ---- U5
out=$(python3 scripts/wave/test_make_source.py 2>&1)
check $? "U5 source tool: $(echo "$out" | grep -c '^PASS') checks pass, $(echo "$out" | grep -c '^FAIL') fail ($(echo "$out" | tail -1))"
echo "$out" > "$WORK/u5.log"

# ---- S-1
DECK=wave/configs/w2_box_source.toml
for np in 1 2 4; do
   for case in "2 1" "5 1" "2 0"; do
      set -- $case
      pair S-1 "$np" "$1" "$2" "src_p${1}_mf${2}_np${np}"
   done
   grep -q "point source 1: .*held by 1 element(s)" "$WORK/drv_src_p5_mf1_np${np}.log" \
      && grep -q "point source 2: .*held by 48 element(s)" "$WORK/drv_src_p5_mf1_np${np}.log"
   check $? "S-1 np${np}: the driver log names both sources, held by 1 and by 48 elements"
done
grep -q "sources 2," "$WORK/ref_src_p5_mf1_np1.log"
check $? "S-1 the hand loop read both sources"
# the sources moved something
awk '/^  step '"$STEPS"' /{ if ($6 + 0 > 0 && $8 + 0 > 0) ok = 1 } END { exit ok ? 0 : 1 }' "$WORK/drv_src_p5_mf1_np1.log"
check $? "S-1 the state after $STEPS steps is not zero ($(grep "^  step $STEPS " "$WORK/drv_src_p5_mf1_np1.log" | sed 's/^ *//'))"

# ---- S-1r
refuse2() {   # refuse2 NAME PATTERN : as refuse, gate S-1r
   local name=$1 pat=$2
   $MPIRUN $NP_FLAG 1 ./seas_wave_prop_driver --config "$WORK/$name.toml" --mesh "$WORK/box.mesh" \
      --order 2 --max-steps 2 > "$WORK/$name.log" 2>&1
   local rc=$?
   if [ $rc -ne 0 ] && grep -q -- "$pat" "$WORK/$name.log"; then check 0 "S-1r $name refused ($pat)"
   else check 1 "S-1r $name: exit $rc, message '$pat' $(grep -c -- "$pat" "$WORK/$name.log") time(s) (see $WORK/$name.log)"; fi
}
grep -v '^stf = ' "$DECK" > "$WORK/src_no_stf.toml"
refuse2 src_no_stf "needs stf"
sed 's/^stf = "brune"$/stf = "ricker"/' "$DECK" > "$WORK/src_ricker.toml"
refuse2 src_ricker "only \"brune\" is implemented"
sed 's/^t0 = 0.1$/t0 = -0.1/' "$DECK" > "$WORK/src_t0.toml"
refuse2 src_t0 "must be >= 0"
sed 's/^t0 = 0.1$/t0 = 0.1\nrise_time = 1.0/' "$DECK" > "$WORK/src_key.toml"
refuse2 src_key "unknown key 'rise_time'"
sed 's/^moment_tensor = \[0.8e16, /moment_tensor = [/' "$DECK" > "$WORK/src_five.toml"
refuse2 src_five "needs moment_tensor = \[6 numbers\]"
sed 's/^x = \[0.0, 0.0, -15000.0\]$/x = [0.0, 0.0, 100.0]/' "$DECK" > "$WORK/src_outside.toml"
refuse2 src_outside "is in no element of the mesh"

# ---- GD1
for np in 1 2 4; do
   for p in 2 5; do
      tag="src_p${p}_np${np}"
      drv "$np" "dbg_$tag" --order "$p" --matrix-free 1 --device debug
      rc=$?
      [ $rc -eq 0 ] || { check $rc "GD1 debug-device run $tag (see $WORK/dbg_$tag.log)"; continue; }
      grep -q "device step: yes" "$WORK/dbg_$tag.log"
      check $? "GD1 $tag: the device step ran ($(grep 'Device configuration' "$WORK/dbg_$tag.log"))"
      grep -q "device step: no" "$WORK/drv_src_p${p}_mf1_np${np}.log"
      check $? "GD1 $tag: the host run is a host run"
      out=$($MPIRUN $NP_FLAG "$np" ./seas_test_wave_prop --compare "$WORK/drv_src_p${p}_mf1_np${np}" \
               "$WORK/dbg_$tag" --tol 1e-12 2>&1)
      check $? "GD1 $tag: $(echo "$out" | grep '^compare' | sed 's/^compare [^ ]* [^ ]* //')"
   done
done
DECK=$BASE_DECK

if [ $fail -eq 0 ]; then say "ALL PASS (work directory $WORK)"; else say "SOME FAILED (work directory $WORK)"; fi
exit $fail
