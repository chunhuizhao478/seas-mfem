#!/usr/bin/env python3
# sq1_compare.py — UCERF 3-D plan rev5, Q1.5, check S-Q1: the fault fields of
# two cycle-driver runs with the same step times (tests/ucerf3d/
# test_qd_pcg_bp5.sh: MUMPS and PCG on fixed steps).
#
#   python3 tests/ucerf3d/sq1_compare.py DIR_A DIR_B PREFIX [--tol T]
#
# DIR_A is the reference.  A fault field is a vector with a strike and a dip
# component.  Its difference is measured against the size of the vector, not
# of each component: BP5 is strike slip, the dip components are 1e-4 of the
# strike components or less, and their own relative difference says nothing
# about the solve (tests/cycle/compare_runs.py measures every column by
# itself; the test prints that table too, without a bound).
#
#   measure of a field in a file =
#        max over rows and points |f_A - f_B|  /  max over rows and points |f_A|
#   with |.| the length of the (strike, dip) vector
#
#   PREFIX_fltst_*.txt    slip, slip rate (10^ of the log10 columns), shear
#                         traction: vectors; state (10^ of the log10 column).
#                         Printed without a bound: the traction change (the
#                         traction minus its first row), which the prestress
#                         of about 20 MPa does not hide but which the 13
#                         digits of the files limit (see below)
#   PREFIX_profile_{strike,depth}_{slip,stress}_{2,3}.txt
#                         slip and shear traction along the two profiles:
#                         vectors (file _2 strike, file _3 dip), all points
#   PREFIX_global.txt     the largest slip rate (10^ of the log10 column)
# The times (column 0) and the row counts must be equal.
# Exit code 0 = every measure <= T (default 1e-8).

import argparse
import glob
import math
import os
import sys


def table(path):
    out = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith('#'):
                out.append([float(v) for v in s.split()])
    return out


def measure(a, b):
    """a, b: lists of vectors (tuples).  max |a - b| / max |a|; inf if any
    entry of a or b is not finite (max() would skip a NaN)."""
    if not all(math.isfinite(x) for u in a for x in u) or not all(math.isfinite(x) for v in b for x in v):
        return math.inf
    d = max((math.sqrt(sum((x - y) ** 2 for x, y in zip(u, v))) for u, v in zip(a, b)), default=0.0)
    s = max((math.sqrt(sum(x * x for x in u)) for u in a), default=0.0)
    if not (math.isfinite(d) and math.isfinite(s)):
        return math.inf
    return d / s if s > 0 else d


def same_times(ta, tb, name):
    if len(ta) != len(tb):
        print(f"  FAIL {name}: {len(ta)} rows vs {len(tb)}")
        return False
    if any(x[0] != y[0] for x, y in zip(ta, tb)):
        print(f"  FAIL {name}: the times differ")
        return False
    if not ta:
        print(f"  FAIL {name}: no rows")
        return False
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dir_a')
    ap.add_argument('dir_b')
    ap.add_argument('prefix')
    ap.add_argument('--tol', type=float, default=1e-8)
    args = ap.parse_args()
    pa = os.path.join(args.dir_a, args.prefix)
    pb = os.path.join(args.dir_b, args.prefix)
    ok = True
    worst = (0.0, '')
    info = (0.0, '')
    nfiles = 0

    def report(name, vals):
        nonlocal ok, worst
        good = all(v <= args.tol for _, v in vals)
        ok = ok and good
        for what, v in vals:
            if v > worst[0]:
                worst = (v, f"{name} {what}")
        print(f"  {'ok  ' if good else 'FAIL'} {name}: " + ", ".join(f"{w} {v:.1e}" for w, v in vals))

    # stations on the fault
    stations = sorted(glob.glob(pa + '_fltst_*.txt'))
    if not stations:
        print(f"  FAIL no {pa}_fltst_*.txt"); ok = False
    for fa in stations:
        name = os.path.basename(fa)[len(args.prefix) + 1:]
        fb = pb + '_' + name
        if not os.path.exists(fb):
            print(f"  FAIL {name}: not in {args.dir_b}"); ok = False; continue
        ta, tb = table(fa), table(fb)
        nfiles += 1
        if not same_times(ta, tb, name):
            ok = False; continue
        # time, slip_strike, slip_dip, log10 V_strike, log10 V_dip, tau_strike, tau_dip, log10 state
        if any(len(r) != 8 for r in ta + tb):
            print(f"  FAIL {name}: not 8 columns"); ok = False; continue
        vals = [
            ('slip', measure([(r[1], r[2]) for r in ta], [(r[1], r[2]) for r in tb])),
            ('slip rate', measure([(10 ** r[3], 10 ** r[4]) for r in ta], [(10 ** r[3], 10 ** r[4]) for r in tb])),
            ('traction', measure([(r[5], r[6]) for r in ta], [(r[5], r[6]) for r in tb])),
            ('state', measure([(10 ** r[7],) for r in ta], [(10 ** r[7],) for r in tb])),
        ]
        # no bound: the files hold 13 digits of a traction of about 20 MPa
        # (1e-11 MPa), and the change at a quiet station is 1e-4 to 1e-3 MPa
        # in a short run, so one unit of the last digit is already 1e-8 to
        # 1e-7 of the change
        dchange = measure([(r[5] - ta[0][5], r[6] - ta[0][6]) for r in ta],
                          [(r[5] - tb[0][5], r[6] - tb[0][6]) for r in tb])
        if dchange > info[0]:
            info = (dchange, name)
        report(name, vals)

    # profiles
    for kind in ('strike', 'depth'):
        for q in ('slip', 'stress'):
            tabs = []
            for run in (pa, pb):
                pair = []
                for comp in ('2', '3'):
                    f = f"{run}_profile_{kind}_{q}_{comp}.txt"
                    pair.append(table(f) if os.path.exists(f) else None)
                tabs.append(pair)
            name = f"profile_{kind}_{q}_2/_3"
            if any(t is None for pair in tabs for t in pair):
                print(f"  FAIL {name}: a file is missing"); ok = False; continue
            nfiles += 2
            (a2, a3), (b2, b3) = tabs
            if not (same_times(a2, b2, name) and same_times(a3, b3, name) and len(a2) == len(a3)):
                ok = False; continue
            if any(len(r) != len(a2[0]) for r in a2 + a3 + b2 + b3):
                print(f"  FAIL {name}: the column counts differ"); ok = False; continue
            # the first row holds the point coordinates: equal, not a field
            if a2[0] != b2[0] or a3[0] != b3[0]:
                print(f"  FAIL {name}: the point rows differ"); ok = False; continue
            va = [(x, y) for r2, r3 in zip(a2[1:], a3[1:]) for x, y in zip(r2[2:], r3[2:])]
            vb = [(x, y) for r2, r3 in zip(b2[1:], b3[1:]) for x, y in zip(r2[2:], r3[2:])]
            report(name, [(f"{len(a2) - 1} rows x {len(a2[0]) - 2} points", measure(va, vb))])

    # the largest slip rate
    fa, fb = pa + '_global.txt', pb + '_global.txt'
    if os.path.exists(fa) and os.path.exists(fb):
        ta, tb = table(fa), table(fb)
        nfiles += 1
        if same_times(ta, tb, 'global'):
            report('global', [('largest slip rate', measure([(10 ** r[1],) for r in ta], [(10 ** r[1],) for r in tb]))])
        else:
            ok = False
    else:
        print("  FAIL global: a file is missing"); ok = False

    print(f"  largest measure: {worst[0]:.2e} ({worst[1]}); bound {args.tol:g}")
    print(f"  no bound: largest difference of the traction change over the largest change: {info[0]:.2e} ({info[1]})")
    print(f"{'PASSED' if ok else 'FAILED'}: fault fields of {nfiles} files compared")
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
