#!/usr/bin/env python3
"""Gate U5 of the wave plan (rev7, phase W2): the source tool.

Run:  python3 test_make_source.py        (exit code 0 = all pass)

  1. (T1.5) against (T1.6) for 200 random mechanisms: relative difference <= 1e-14.
  2. Mw = 5 gives M0 = 3.981e16 N m.
  3. The measured grid convergence against the closed form of T2.2: within
     0.01 degrees at five points of UTM zone 11.
  4. The sign: at the source position of the SeisSol deck of the Manhattan
     Beach event (UTM 11N easting 364,957 m, northing 3,747,278 m; plan rev7,
     section 4) the tool measures -0.813 degrees, the value in that deck's
     source file, within 0.01 degrees.
  5. The rotation: a vertical strike-slip plane with true strike alpha gives,
     in the mesh frame, the tensor of a plane with grid azimuth alpha - gamma.
  6. The catalogue map (T1.7): a tensor built in up, south, east from the
     normal and slip vectors turned into that frame (not with the component
     table) comes back as (T1.5); and M0 = sqrt(M:M/2).  No published
     catalogue solution is used: none was at hand to copy from reliably.
  7. The deck table holds the numbers of the record bit for bit, and the
     worked corner frequency 0.724 Hz (Mw 5, 3 MPa, 3500 m/s).
"""
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_source as ms

fails = 0


def check(ok, what):
    global fails
    print(("PASS " if ok else "FAIL ") + what)
    fails += not ok


# 1
rng = np.random.default_rng(20261204)
worst = 0.0
for _ in range(200):
    st, di, ra = rng.uniform(0, 360), rng.uniform(0.5, 90), rng.uniform(-180, 180)
    a, b = ms.tensor_ned(1.0, st, di, ra), ms.tensor_ned_components(1.0, st, di, ra)
    worst = max(worst, np.abs(a - b).max() / np.abs(a).max())
    assert abs(np.trace(a)) < 1e-14
check(worst <= 1e-14, "U5.1 (T1.5) against (T1.6), 200 random mechanisms: largest relative difference %.2e (needs <= 1e-14)" % worst)

# 2
m0 = ms.moment_from_mw(5.0)
check(abs(m0 - 3.981e16) <= 0.0005e16, "U5.2 Mw 5 gives M0 = %.4e N m (needs 3.981e16)" % m0)

# 3
worst = 0.0
for lat, lon in [(34.0, -120.0), (33.86, -118.46), (36.0, -114.5), (32.5, -117.0), (35.0, -119.0)]:
    _, _, g = ms.project(lat, lon, 32611)
    worst = max(worst, abs(g - ms.gamma_closed_form(lat, lon, -117.0)))
check(worst <= 0.01, "U5.3 measured grid convergence against the closed form, 5 points: largest difference %.5f deg (needs <= 0.01)" % worst)

# 4
from pyproj import Transformer
lon, lat = Transformer.from_crs("EPSG:32611", "EPSG:4326", always_xy=True).transform(364957.0, 3747278.0)
e, n, g = ms.project(lat, lon, 32611)
check(abs(g - (-0.813)) <= 0.01 and abs(e - 364957.0) < 1e-3 and abs(n - 3747278.0) < 1e-3,
      "U5.4 at the SeisSol deck's source (lat %.4f, lon %.4f): grid convergence %.4f deg (needs -0.813 within 0.01)" % (lat, lon, g))

# 5
alpha, gamma = 40.0, -1.68
m = ms.to_mesh_frame(ms.tensor_ned(1.0, alpha, 90.0, 0.0), gamma)
az = math.radians(alpha - gamma)                      # grid azimuth of the strike
s_enu = np.array([math.sin(az), math.cos(az), 0.0])   # along strike: east, north, up
# normal (T1.3) at dip 90: (-sin(phi), cos(phi)) in north, east, which is the
# azimuth phi + 90 degrees
azn = az + math.pi / 2
n_enu = np.array([math.sin(azn), math.cos(azn), 0.0])
ref = np.outer(s_enu, n_enu) + np.outer(n_enu, s_enu)
d5 = np.abs(m - ref).max()
check(d5 <= 1e-14, "U5.5 strike 40 with gamma -1.68 is the plane of grid azimuth 41.68: largest difference %.2e (needs <= 1e-14)" % d5)

# 6
# The tensor built directly in the catalogue frame (up, south, east) from the
# vectors: up = -down, south = -north, east = east.  This uses the relation
# between the unit vectors, not the component table (T1.7) that the tool holds.
n_ned, s_ned = ms.normal_slip_ned(40.0, 60.0, 30.0)
to_use = lambda v: np.array([-v[2], -v[0], v[1]])      # (r, theta, phi)
n_c, s_c = to_use(n_ned), to_use(s_ned)
mc = 2.5e16 * (np.outer(s_c, n_c) + np.outer(n_c, s_c))
back = ms.tensor_ned_from_catalogue(mc[0, 0], mc[1, 1], mc[2, 2], mc[0, 1], mc[0, 2], mc[1, 2])
mn = ms.tensor_ned(2.5e16, 40.0, 60.0, 30.0)
d6 = np.abs(back - mn).max() / 2.5e16
check(d6 <= 1e-15 and abs(ms.scalar_moment(mn) / 2.5e16 - 1.0) <= 1e-14,
      "U5.6 catalogue map (T1.7) against the tensor built in the catalogue frame from the vectors, "
      "and M0 = sqrt(M:M/2): differences %.1e, %.1e" % (d6, abs(ms.scalar_moment(mn) / 2.5e16 - 1.0)))

# 7
with tempfile.TemporaryDirectory() as d:
    tj, tt = os.path.join(d, "s.json"), os.path.join(d, "s.toml")
    r = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_source.py"),
                        "--mw", "5", "--lat", "33.86", "--lon", "-118.46", "--depth-km", "12.82",
                        "--strike", "40", "--dip", "60", "--rake", "30", "--vs", "3500",
                        "--origin-en", "300000", "3700000", "--out-toml", tt, "--out-json", tj],
                       capture_output=True, text=True)
    ok = r.returncode == 0
    if ok:
        rec = json.load(open(tj))
        import tomllib
        tab = tomllib.load(open(tt, "rb"))["source"]["point"][0]
        mm = np.array(rec["m_mesh_nm"])
        six = [mm[0, 0], mm[1, 1], mm[2, 2], mm[0, 1], mm[0, 2], mm[1, 2]]
        ok = (tab["moment_tensor"] == six and tab["x"] == rec["x_mesh_m"] and tab["f_c"] == rec["f_c_hz"]
              and tab["stf"] == "brune" and abs(rec["f_c_hz"] - 0.724) < 0.0005
              and abs(tab["x"][2] + 12820.0) < 1e-9)
    check(ok, "U5.7 the deck table equals the record bit for bit; f_c = %s Hz (needs 0.724)" %
          (("%.4f" % rec["f_c_hz"]) if r.returncode == 0 else "tool failed: " + r.stderr[-300:]))
    # no mechanism, and both mechanisms: refused
    r1 = subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "make_source.py"),
                         "--mw", "5", "--lat", "33.86", "--lon", "-118.46", "--depth-km", "12.82",
                         "--vs", "3500", "--origin-en", "0", "0"], capture_output=True, text=True)
    check(r1.returncode != 0 and "no default mechanism" in r1.stderr, "U5.8 a call without a mechanism is refused")

print("test_make_source: %s" % ("ALL PASS" if fails == 0 else "%d FAIL" % fails))
sys.exit(1 if fails else 0)
