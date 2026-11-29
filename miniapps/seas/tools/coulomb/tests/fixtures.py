"""Writers for small synthetic input files with known geometry.

They follow the layouts the readers assume (see the reader docstrings). They
test the parsing and geometry logic; whether real USGS / SRCMOD / CFM files
follow the same layout is checked on the real files (plan C1 gates, Mac).
"""
import json

import numpy as np

from coulomb import geo


def grid_plane(lon0, lat0, top_km, strike, dip, nx, nz, dx_km, dz_km, ref_point):
    """Patch reference points (lon, lat, depth km) of an nx x nz grid whose
    top-left corner (along -strike end, top edge) is at (lon0, lat0, top_km)."""
    x0, y0 = geo.lonlat_to_utm(lon0, lat0)
    a, d, _, _ = geo.fault_vectors(strike, dip, 0.0)
    origin = np.array([x0, y0, -top_km * 1e3])
    pts = []
    for j in range(nz):
        for i in range(nx):
            off_z = j + (0.5 if ref_point == "center" else 0.0)
            p = origin + (i + 0.5) * dx_km * 1e3 * a + off_z * dz_km * 1e3 * d
            pts.append(p)
    pts = np.array(pts)
    lon, lat = geo.utm_to_lonlat(pts[:, 0], pts[:, 1])
    return lon, lat, -pts[:, 2] / 1e3


def write_param(path, segs):
    """segs: list of dicts with lon0, lat0, top, strike, dip, rake, nx, nz, dx, dz,
    slip_cm (array nx*nz), mu (Pa), ref_point."""
    out = [f"#Total number of fault_segments=     {len(segs)}"]
    for k, s in enumerate(segs, start=1):
        out.append(f"#Fault_segment =   {k} nx(Along-strike)=   {s['nx']} Dx=  {s['dx']:.2f}km "
                   f"ny(downdip)=   {s['nz']} Dy=  {s['dz']:.2f}km")
        out.append(f"#Boundary of Fault_segment     {k}. EQ in cell (1,1). Lon:  {s['lon0']:.4f}   Lat:  {s['lat0']:.4f}")
        out.append("#Lon.  Lat.  Depth")
        bl, bt, bd = grid_plane(s["lon0"], s["lat0"], s["top"], s["strike"], s["dip"], 1, 1,
                                s["nx"] * s["dx"], s["nz"] * s["dz"], "top")
        sd = s["nz"] * s["dz"] * np.sin(np.radians(s["dip"]))
        for dd in (s["top"], s["top"], s["top"] + sd, s["top"] + sd, s["top"]):
            out.append(f"  {bl[0]:.5f}  {bt[0]:.5f}  {dd:.4f}")
        out.append("#Lat. Lon. depth slip rake strike dip t_rup t_ris t_fal mo")
        lon, lat, dep = grid_plane(s["lon0"], s["lat0"], s["top"], s["strike"], s["dip"],
                                   s["nx"], s["nz"], s["dx"], s["dz"], s["ref_point"])
        area = s["dx"] * s["dz"] * 1e10  # cm^2
        for q in range(len(lon)):
            sl = s["slip_cm"][q]
            mo = s["mu"] * 10.0 * area * sl          # dyne-cm: mu[dyne/cm^2] = 10 * mu[Pa]
            out.append(f"{lat[q]:.6f} {lon[q]:.6f} {dep[q]:.6f} {sl:.4f} {s['rake']:.2f} "
                       f"{s['strike']:.2f} {s['dip']:.2f} 1.0 1.0 1.0 {mo:.6e}")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def write_fsp(path, segs, layers, mo_header, with_top=True):
    """Multi-segment .fsp with a velocity block. layers: [(top_km, vp, vs, rho)]."""
    out = ["% ----------------------------------  FINITE-SOURCE RUPTURE MODEL  --------------------------------",
           "% Event : synthetic test",
           "% Loc  : LAT = 35.70  LON = -117.50  DEP = 8.0",
           f"% Size : LEN = 60 km  WID = 15 km  Mw = 7.1  Mo = {mo_header:.4e} Nm",
           "% Mech : STRK = 320 DIP = 90 RAKE = 180  Htop = 0.0 km",
           "% Invs : Nx = 0  Nz = 0",
           "% VELOCITY-DENSITY STRUCTURE",
           f"% No. of layers = {len(layers)}",
           "%",
           "% DEPTH P-VEL S-VEL DENS QP QS",
           "% [km] [km/s] [km/s] [g/cm^3]",
           ]
    for t, vp, vs, rho in layers:
        out.append(f"% {t:7.2f} {vp:6.2f} {vs:6.2f} {rho:6.2f} 1000.0 500.0")
    out.append("%")
    out.append(f"% Multi-Segment Model: Nsg = {len(segs)}")
    for k, s in enumerate(segs, start=1):
        out.append(f"% SEGMENT # {k}: STRIKE = {s['strike']:.1f} deg DIP = {s['dip']:.1f} deg")
        out.append(f"% LEN = {s['nx'] * s['dx']:.2f} km WID = {s['nz'] * s['dz']:.2f} km")
        if with_top:
            out.append(f"% depth to top: Z2top = {s['top']:.3f} km")
        out.append(f"% Dx = {s['dx']:.3f} km Dz = {s['dz']:.3f} km")
        out.append(f"% Nsbfs = {s['nx'] * s['nz']} subfaults")
        out.append("%   LAT   LON   X==EW   Y==NS   Z   SLIP   RAKE   TRUP")
        out.append("% ----------------------------------------------------")
        lon, lat, dep = grid_plane(s["lon0"], s["lat0"], s["top"], s["strike"], s["dip"],
                                   s["nx"], s["nz"], s["dx"], s["dz"], s["ref_point"])
        for q in range(len(lon)):
            out.append(f"{lat[q]:.6f} {lon[q]:.6f} 0.0 0.0 {dep[q]:.6f} {s['slip_m'][q]:.4f} {s['rake']:.1f} 1.0")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def write_comcat(path):
    d = {"type": "Feature", "id": "ci00000001",
         "properties": {"products": {
             "origin": [{"properties": {"latitude": "35.77", "longitude": "-117.599",
                                        "depth": "8.0", "magnitude": "7.1"}}],
             "moment-tensor": [{"properties": {
                 "nodal-plane-1-strike": "321", "nodal-plane-1-dip": "81", "nodal-plane-1-rake": "-173",
                 "nodal-plane-2-strike": "229", "nodal-plane-2-dip": "83", "nodal-plane-2-rake": "-9",
                 "scalar-moment": "5.4e19"}}],
             "finite-fault": [{"properties": {"scalar-moment": "5.6e19"},
                               "contents": {"basic_inversion.param": {"url": "https://example.invalid/p"}}}]}}}
    with open(path, "w") as f:
        json.dump(d, f)


def write_tsurf(path, objects, zpositive="Elevation"):
    """objects: list of (name, verts (N,3) with z in the file's sign, tris (M,3) 0-based).
    Uses 1-based VRTX ids; adds one ATOM duplicate of vertex 1 used by the last triangle."""
    out = []
    for name, v, t in objects:
        out += ["GOCAD TSurf 1", "HEADER {", f"name:{name}", "}",
                "GOCAD_ORIGINAL_COORDINATE_SYSTEM", "NAME Default", "AXIS_NAME \"X\" \"Y\" \"Z\"",
                "AXIS_UNIT \"m\" \"m\" \"m\"", f"ZPOSITIVE {zpositive}", "END_ORIGINAL_COORDINATE_SYSTEM", "TFACE"]
        for i, p in enumerate(v, start=1):
            out.append(f"VRTX {i} {p[0]:.3f} {p[1]:.3f} {p[2]:.3f}")
        atom = len(v) + 1
        out.append(f"ATOM {atom} 1")
        for k, tri in enumerate(t):
            ids = [int(q) + 1 for q in tri]
            if k == len(t) - 1 and 1 in ids:
                ids[ids.index(1)] = atom
            out.append("TRGL " + " ".join(map(str, ids)))
        out.append("END")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def write_sections(path, sections):
    """sections: list of dicts id, name, lonlat [(lon, lat)], dip, dipdir, rake, up, low, rate."""
    feats = []
    for s in sections:
        props = {"FaultID": s["id"], "FaultName": s["name"], "DipDeg": s["dip"], "Rake": s["rake"],
                 "UpDepth": s["up"], "LowDepth": s["low"], "SlipRate": s["rate"]}
        if s.get("dipdir") is not None:
            props["DipDir"] = s["dipdir"]
        feats.append({"type": "Feature", "id": s["id"], "properties": props,
                      "geometry": {"type": "LineString", "coordinates": [list(p) for p in s["lonlat"]]}})
    with open(path, "w") as f:
        json.dump({"type": "FeatureCollection", "features": feats}, f)


def write_sections_xml(path, sections):
    """UCERF3-style fault_sections.xml (layout of the FM3.1 file): same dicts as write_sections."""
    out = ['<?xml version="1.0" encoding="UTF-8"?>', "", "<OpenSHA>", "  <FaultSectionPrefDataList>"]
    for k, s in enumerate(sections):
        out.append(f'    <i{k} sectionId="{s["id"]}" sectionName="{s["name"]}, Subsection 0" '
                   f'aveLongTermSlipRate="{s["rate"]}" slipRateStdDev="0.0" aveDip="{s["dip"]}" aveRake="{s["rake"]}" '
                   f'aveUpperDepth="{s["up"]}" aveLowerDepth="{s["low"]}" aseismicSlipFactor="0.0" couplingCoeff="1.0" '
                   f'dipDirection="{s["dipdir"]}" parentSectionName="{s["name"]}" parentSectionId="1" connector="false">')
        out += ['      <ZonePolygon name="Unnamed Region">', "        <LocationList>",
                '          <Location Latitude="0.0" Longitude="0.0" Depth="0.0"/>', "        </LocationList>",
                "      </ZonePolygon>", f'      <FaultTrace name="{s["name"]} 1">']
        for lon, lat in s["lonlat"]:
            out.append(f'        <Location Latitude="{float(lat)!r}" Longitude="{float(lon)!r}" Depth="0.0"/>')
        out += ["      </FaultTrace>", f"    </i{k}>"]
    out += ["  </FaultSectionPrefDataList>", "</OpenSHA>"]
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def write_comcat_no_ffm(path):
    """Manhattan-Beach-like event (values from ComCat ci41581136, 29 Nov 2026): preferred CI tensor
    without nodal planes, two USGS tensors, a CI first-motion mechanism, no finite-fault product."""
    def mt(src, typ, m0, dep, planes):
        p = {"derived-magnitude-type": typ, "scalar-moment": str(m0), "derived-depth": str(dep)}
        for k, (s, d, r) in enumerate(planes, start=1):
            p.update({f"nodal-plane-{k}-strike": str(s), f"nodal-plane-{k}-dip": str(d), f"nodal-plane-{k}-rake": str(r)})
        return {"source": src, "properties": p}
    fm = {"source": "ci", "properties": {"nodal-plane-1-strike": "328", "nodal-plane-1-dip": "70",
                                         "nodal-plane-1-rake": "151", "nodal-plane-2-strike": "69",
                                         "nodal-plane-2-dip": "63", "nodal-plane-2-rake": "23"}}
    d = {"type": "Feature", "id": "ci41581136",
         "properties": {"products": {
             "origin": [{"properties": {"latitude": "33.85717", "longitude": "-118.45983",
                                        "depth": "12.82", "magnitude": "5.01"}}],
             "moment-tensor": [mt("ci", "Mw", 3.724e16, 8, []),
                               mt("us", "Mww", 5.49e16, 17.5, [(106.2, 48.07, 78.4), (303.29, 43.21, 102.62)]),
                               mt("us", "Mwr", 2.95e16, 8, [(101.25, 45.89, 71.95), (306.34, 46.95, 107.73)])],
             "focal-mechanism": [fm]}}}
    with open(path, "w") as f:
        json.dump(d, f)
