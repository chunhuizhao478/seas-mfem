#!/usr/bin/env python3
"""make_source.py: a point source for seas_wave_prop_driver from a magnitude,
a position and a mechanism (wave plan rev7, section 5.1; phase W2).

Theory: miniapps/seas/docs/features/cvmsi-wave/theory/point-source.md
(T1 moment and tensor, T2 mesh frame, T3 time function, T8 size check).

  input    --mw MW | --m0 M0              magnitude, or the moment in N m
           --lat LAT --lon LON --depth-km D
           --strike S --dip D --rake R    degrees (Aki and Richards), or
           --mrr .. --mtt .. --mpp .. --mrt .. --mrp .. --mtp ..
                                           catalogue tensor (up, south, east), N m
           --fc FC | --vs VS [--stress-drop-mpa 3]
                                           corner frequency, or the shear speed
                                           at the source for f_c = 0.49 vs (dsigma/M0)^(1/3)
           --t0 0                          origin time, s
           --epsg 32611                    the map projection of the mesh (UTM 11N)
           --origin-en E0 N0               the mesh origin in that projection, m
           --fmax F                        highest frequency of the mesh (for the
                                           size warning; needs --vs)
  output   stdout or --out-toml FILE       the [[source.point]] table of the deck
           --out-json FILE                 a record of the inputs and every
                                           intermediate value

A mechanism is required: there is no default.  The moment comes from --mw
(T1.1, the IASPEI constant 9.1), from --m0, or from the catalogue tensor
itself.  Needs pyproj for the projection.
"""
import argparse
import json
import math
import sys

import numpy as np

R_NED_TO_ENU = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])   # (T2.1)


def moment_from_mw(mw):
    """Scalar moment in N m (theory T1.1)."""
    return 10.0 ** (1.5 * mw + 9.1)


def normal_slip_ned(strike_deg, dip_deg, rake_deg):
    """Unit normal and slip vector in north, east, down (theory T1.3, T1.4)."""
    ph, de, la = np.radians([strike_deg, dip_deg, rake_deg])
    n = np.array([-np.sin(de) * np.sin(ph), np.sin(de) * np.cos(ph), -np.cos(de)])
    s = np.array([np.cos(la) * np.cos(ph) + np.cos(de) * np.sin(la) * np.sin(ph),
                  np.cos(la) * np.sin(ph) - np.cos(de) * np.sin(la) * np.cos(ph),
                  -np.sin(la) * np.sin(de)])
    return n, s


def tensor_ned(m0, strike_deg, dip_deg, rake_deg):
    """M = M0 (s n^T + n s^T) in north, east, down (theory T1.5)."""
    n, s = normal_slip_ned(strike_deg, dip_deg, rake_deg)
    return m0 * (np.outer(s, n) + np.outer(n, s))


def tensor_ned_components(m0, strike_deg, dip_deg, rake_deg):
    """The same tensor from the six listed components (theory T1.6); the
    second form used by the test."""
    ph, de, la = np.radians([strike_deg, dip_deg, rake_deg])
    sd, cd, s2d, c2d = np.sin(de), np.cos(de), np.sin(2 * de), np.cos(2 * de)
    sl, cl = np.sin(la), np.cos(la)
    sp, cp, s2p, c2p = np.sin(ph), np.cos(ph), np.sin(2 * ph), np.cos(2 * ph)
    mxx = -m0 * (sd * cl * s2p + s2d * sl * sp * sp)
    mxy = m0 * (sd * cl * c2p + 0.5 * s2d * sl * s2p)
    mxz = -m0 * (cd * cl * cp + c2d * sl * sp)
    myy = m0 * (sd * cl * s2p - s2d * sl * cp * cp)
    myz = -m0 * (cd * cl * sp - c2d * sl * cp)
    mzz = m0 * s2d * sl
    return np.array([[mxx, mxy, mxz], [mxy, myy, myz], [mxz, myz, mzz]])


def tensor_ned_from_catalogue(mrr, mtt, mpp, mrt, mrp, mtp):
    """Up, south, east components to north, east, down (theory T1.7)."""
    mxx, myy, mzz = mtt, mpp, mrr
    mxy, mxz, myz = -mtp, mrt, -mrp
    return np.array([[mxx, mxy, mxz], [mxy, myy, myz], [mxz, myz, mzz]])


def scalar_moment(m):
    """M0 = sqrt(M:M / 2) (theory T1.8)."""
    return math.sqrt(0.5 * float(np.sum(m * m)))


def grid_rotation(gamma_deg):
    """G(gamma) (theory T2.3)."""
    g = math.radians(gamma_deg)
    c, s = math.cos(g), math.sin(g)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def to_mesh_frame(m_ned, gamma_deg):
    """M = Q M_NED Q^T, Q = R G(gamma) (theory T2.4)."""
    q = R_NED_TO_ENU @ grid_rotation(gamma_deg)
    return q @ m_ned @ q.T


def project(lat, lon, epsg):
    """Easting, northing (m) and the grid convergence gamma (degrees), measured
    from the projection: the grid azimuth of a small step to true north is
    -gamma (theory T2.2)."""
    from pyproj import Transformer
    tr = Transformer.from_crs("EPSG:4326", "EPSG:%d" % epsg, always_xy=True)
    e, n = tr.transform(lon, lat)
    dlat = 1e-4   # about 11 m
    e1, n1 = tr.transform(lon, lat + dlat)
    e0, n0 = tr.transform(lon, lat - dlat)
    gamma = -math.degrees(math.atan2(e1 - e0, n1 - n0))
    return e, n, gamma


def gamma_closed_form(lat, lon, lon0):
    """tan(gamma) = tan(lon - lon0) sin(lat), first order (theory T2.2)."""
    return math.degrees(math.atan(math.tan(math.radians(lon - lon0)) * math.sin(math.radians(lat))))


def corner_frequency(m0, vs, stress_drop_pa):
    """f_c = 0.49 vs (dsigma / M0)^(1/3) (theory T3.5)."""
    return 0.49 * vs * (stress_drop_pa / m0) ** (1.0 / 3.0)


def rupture_area_km2(mw):
    """Hanks and Bakun 2002 (theory T8.1)."""
    return 10.0 ** (mw - 3.98) if mw <= 6.71 else 10.0 ** (0.75 * (mw - 3.07))


def toml_block(x, m, t0, fc):
    """The deck table.  Numbers with 17 digits, so the deck holds the values
    of the JSON record bit for bit."""
    f = lambda v: repr(float(v))
    six = [m[0, 0], m[1, 1], m[2, 2], m[0, 1], m[0, 2], m[1, 2]]
    return ("[[source.point]]\n"
            "x = [%s]\n"
            "moment_tensor = [%s]\n"
            "t0 = %s\n"
            "stf = \"brune\"\n"
            "f_c = %s\n") % (", ".join(f(v) for v in x), ", ".join(f(v) for v in six), f(t0), f(fc))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mw", type=float)
    ap.add_argument("--m0", type=float)
    ap.add_argument("--lat", type=float, required=True)
    ap.add_argument("--lon", type=float, required=True)
    ap.add_argument("--depth-km", type=float, required=True)
    for k in ("strike", "dip", "rake", "mrr", "mtt", "mpp", "mrt", "mrp", "mtp"):
        ap.add_argument("--" + k, type=float)
    ap.add_argument("--fc", type=float)
    ap.add_argument("--vs", type=float)
    ap.add_argument("--stress-drop-mpa", type=float, default=3.0)
    ap.add_argument("--t0", type=float, default=0.0)
    ap.add_argument("--epsg", type=int, default=32611)
    ap.add_argument("--origin-en", type=float, nargs=2, required=True, metavar=("E0", "N0"))
    ap.add_argument("--fmax", type=float)
    ap.add_argument("--out-toml")
    ap.add_argument("--out-json")
    a = ap.parse_args(argv)

    sdr = [a.strike, a.dip, a.rake]
    cat = [a.mrr, a.mtt, a.mpp, a.mrt, a.mrp, a.mtp]
    has_sdr, has_cat = all(v is not None for v in sdr), all(v is not None for v in cat)
    if any(v is not None for v in sdr) and not has_sdr:
        ap.error("--strike, --dip and --rake go together")
    if any(v is not None for v in cat) and not has_cat:
        ap.error("the six catalogue components go together")
    if has_sdr == has_cat:
        ap.error("give the mechanism once: --strike --dip --rake, or the six catalogue "
                 "components (there is no default mechanism)")
    if a.depth_km < 0.0:
        ap.error("--depth-km is positive down")
    if a.t0 < 0.0:
        ap.error("--t0 must be >= 0")

    rec = {"inputs": {k: v for k, v in vars(a).items() if v is not None}}
    if has_sdr:
        if (a.mw is None) == (a.m0 is None):
            ap.error("with strike, dip and rake give --mw or --m0 (one of them)")
        if not 0.0 < a.dip <= 90.0:
            ap.error("--dip must be in (0, 90]")
        m0 = moment_from_mw(a.mw) if a.mw is not None else a.m0
        m_ned = tensor_ned(m0, a.strike, a.dip, a.rake)
        rec["moment_source"] = "T1.1 from --mw (constant 9.1)" if a.mw is not None else "--m0"
    else:
        if a.mw is not None or a.m0 is not None:
            ap.error("a catalogue tensor carries its own moment: leave out --mw and --m0")
        m_ned = tensor_ned_from_catalogue(*cat)
        m0 = scalar_moment(m_ned)
        rec["moment_source"] = "the catalogue tensor, sqrt(M:M/2)"
    if not m0 > 0.0:
        ap.error("the moment must be > 0")
    mw = (math.log10(m0) - 9.1) / 1.5

    e, n, gamma = project(a.lat, a.lon, a.epsg)
    m = to_mesh_frame(m_ned, gamma)
    x = [e - a.origin_en[0], n - a.origin_en[1], -1000.0 * a.depth_km]   # (T2.5)

    if a.fc is not None:
        if a.fc <= 0.0:
            ap.error("--fc must be > 0")
        fc = a.fc
        rec["fc_source"] = "--fc"
    else:
        if a.vs is None:
            ap.error("give --fc, or --vs (the shear speed at the source) for the Brune corner frequency")
        fc = corner_frequency(m0, a.vs, 1e6 * a.stress_drop_mpa)
        rec["fc_source"] = "T3.5 from --vs and --stress-drop-mpa"

    area = rupture_area_km2(mw)
    rec.update({"m0_nm": m0, "mw_from_m0": mw, "easting_m": e, "northing_m": n,
                "grid_convergence_deg": gamma, "m_ned_nm": m_ned.tolist(), "m_mesh_nm": m.tolist(),
                "x_mesh_m": x, "t0_s": a.t0, "f_c_hz": fc, "rupture_area_km2": area,
                "rupture_size_km": math.sqrt(area)})
    if a.fmax is not None:
        if a.vs is None:
            ap.error("--fmax needs --vs")
        half = 0.5 * a.vs / a.fmax / 1000.0
        rec["half_shortest_wavelength_km"] = half
        if math.sqrt(area) > half:
            print("WARNING: rupture size sqrt(A) = %.2f km is above half the shortest wavelength "
                  "%.2f km (vs %.0f m/s, fmax %.2f Hz): one point is a rough model of this "
                  "event (theory T8)" % (math.sqrt(area), half, a.vs, a.fmax), file=sys.stderr)

    block = toml_block(x, m, a.t0, fc)
    rec["toml"] = block
    if a.out_toml:
        with open(a.out_toml, "w") as f:
            f.write(block)
    else:
        sys.stdout.write(block)
    if a.out_json:
        with open(a.out_json, "w") as f:
            json.dump(rec, f, indent=1)
    print("M0 = %.6e N m (Mw %.3f), f_c = %.4f Hz, grid convergence %.4f deg, x = (%.3f, %.3f, %.3f) m"
          % (m0, mw, fc, gamma, x[0], x[1], x[2]), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
