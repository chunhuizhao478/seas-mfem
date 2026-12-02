#!/usr/bin/env python3
# compare_damage_solves.py — G2 per-solve gate (G2_PLAN.md 10.3): compare the
# damage d of two solves of the same dumped problem (pff_driver --dump-damage-step
# writes <out>/damage_dump/d.<rank>.txt; --damage-input writes
# <out>/damage_solve/d.<rank>.txt), matching dofs by their coordinates.
# Usage: compare_damage_solves.py REF_DIR OTHER_DIR [TOL]   (exit 1 above TOL, default 1e-8)
# Gated: max |d| difference. Reported: the active-set sizes and their symmetric
# difference (|r_I| at exit is in each run's log).
import glob, sys

def load(d):
    files = sorted(glob.glob(f"{d}/d.*.txt"))
    if not files:
        sys.exit(f"no d.<rank>.txt in {d}")
    v = {}
    for f in files:
        for line in open(f):
            x, y, z, dv, act = line.split()
            # coordinates as written (17 digits) are exact keys: the same doubles
            # for the same mesh file on any partition (damage_dump.hpp)
            v[(x, y, z)] = (float(dv), int(act))
    return v

ref, oth = load(sys.argv[1]), load(sys.argv[2])
tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
missing = set(ref) ^ set(oth)
if missing:
    sys.exit(f"dof sets differ: {len(missing)} coordinates in one solve only")
diff = max(abs(ref[k][0] - oth[k][0]) for k in ref)
dmax = max(abs(v[0]) for v in ref.values())
na, nb = sum(v[1] for v in ref.values()), sum(v[1] for v in oth.values())
sym = sum(1 for k in ref if ref[k][1] != oth[k][1])
print(f"{len(ref)} dofs, max |d| = {dmax:.6g}, max |d_other - d_ref| = {diff:.3e} (gate {tol:g}); "
      f"active {na} / {nb}, symmetric difference {sym} (reported)")
sys.exit(0 if diff <= tol else 1)
