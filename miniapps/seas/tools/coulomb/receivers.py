"""Plan Step 3: receiver patches (centroid x_r, normal n, slip direction s).

Two receiver geometries:
  * SCEC CFM GoCAD TSurf surfaces (.ts): one patch per triangle; rake from the
    nearest fault section (UCERF3 / OpenSHA GeoJSON) within a tolerance.
  * Fault sections alone (OpenSHA GeoJSON): planar rectangles down dip.
Frame: UTM 11N metres, z up.
"""
import json
from dataclasses import dataclass, field

import numpy as np

from . import geo


# ------------------------------------------------------------- GoCAD TSurf
@dataclass
class TSurf:
    name: str
    verts: np.ndarray   # (Nv, 3) m, z up
    tris: np.ndarray    # (Nt, 3) int indices into verts
    header: dict = field(default_factory=dict)


def read_tsurf(path, src_crs=None, zone=11):
    """All 'GOCAD TSurf' objects in a file. Handles VRTX/PVRTX, ATOM/PATOM,
    several TFACE blocks, HEADER{...} and ZPOSITIVE Depth (then z -> -z).
    src_crs: the file's horizontal CRS when it is not WGS84 UTM `zone`; CFM 7.0
    is 'EPSG:26711' (UTM 11N, NAD27; CFM7.0 README), about 212 m from WGS84 in
    southern California. Vertices are then converted with geo.datum_to_wgs84_utm
    and each TSurf.header gets '_datum_transform' (what PROJ used)."""
    objs = []
    cur = None
    in_header = False
    zsign = 1.0
    with open(path) as f:
        for raw in f:
            ln = raw.strip()
            if not ln:
                continue
            if ln.upper().startswith("GOCAD TSURF"):
                cur = {"name": "", "ids": {}, "verts": [], "tris": [], "header": {}}
                zsign = 1.0
                continue
            if cur is None:
                continue
            if ln.startswith("HEADER") and "{" in ln:
                in_header = "}" not in ln
                body = ln.split("{", 1)[1].rstrip("}")
                for part in body.split(";"):
                    if ":" in part:
                        k, v = part.split(":", 1); cur["header"][k.strip()] = v.strip()
                continue
            if in_header:
                if ln.startswith("}"):
                    in_header = False
                elif ":" in ln:
                    k, v = ln.split(":", 1); cur["header"][k.strip()] = v.strip()
                continue
            tok = ln.split()
            key = tok[0].upper()
            if key == "ZPOSITIVE":
                zsign = -1.0 if tok[1].lower() == "depth" else 1.0
            elif key in ("VRTX", "PVRTX"):
                cur["ids"][int(tok[1])] = len(cur["verts"])
                cur["verts"].append([float(tok[2]), float(tok[3]), zsign * float(tok[4])])
            elif key in ("ATOM", "PATOM"):
                cur["ids"][int(tok[1])] = cur["ids"][int(tok[2])]
            elif key == "TRGL":
                cur["tris"].append([cur["ids"][int(t)] for t in tok[1:4]])
            elif key == "END":
                name = cur["header"].get("name", "") or f"object{len(objs)}"
                objs.append(TSurf(name=name, verts=np.array(cur["verts"], float),
                                  tris=np.array(cur["tris"], int).reshape(-1, 3), header=cur["header"]))
                cur = None
    if cur is not None and cur["tris"]:
        raise ValueError(f"{path}: TSurf object without END")
    if src_crs is not None:
        for o in objs:
            if len(o.verts):
                x, y, info = geo.datum_to_wgs84_utm(o.verts[:, 0], o.verts[:, 1], src_crs, zone)
                o.verts = np.stack([x, y, o.verts[:, 2]], 1)
                o.header["_datum_transform"] = info
    return objs


# ------------------------------------------------ fault sections (GeoJSON)
@dataclass
class Section:
    sid: int
    name: str
    dip: float        # deg
    dipdir: float     # deg azimuth
    rake: float       # deg
    updepth: float    # km
    lowdepth: float   # km
    slip_rate: float  # mm/yr (nan if absent)
    trace_xy: np.ndarray  # (Np, 2) UTM m
    trace_depth: np.ndarray  # (Np,) km (UpDepth if not given)


def _trace_strike(xy):
    """Length-weighted mean strike of a polyline (deg)."""
    d = np.diff(xy, axis=0)
    v = d.sum(axis=0)
    return float(np.degrees(np.arctan2(v[0], v[1])) % 360.0)


def read_fault_geojson(path, zone=11):
    """OpenSHA fault-section GeoJSON (opensha.org/Geospatial-File-Formats):
    DipDeg, Rake, UpDepth, LowDepth (km), optional DipDir (default trace
    strike + 90), SlipRate (mm/yr), FaultName; id = Feature id or FaultID.
    Geometry LineString [lon, lat(, depth km positive down)]; a
    MultiLineString is read as upper and lower traces (only the upper is used
    here, flagged in Section.name)."""
    with open(path) as f:
        fc = json.load(f)
    out = []
    for ft in fc["features"]:
        p = ft["properties"]
        g = ft["geometry"]
        if g["type"] == "GeometryCollection":
            g = next(x for x in g["geometries"] if "LineString" in x["type"])
        coords = g["coordinates"][0] if g["type"] == "MultiLineString" else g["coordinates"]
        c = np.array(coords, float)
        x, y = geo.lonlat_to_utm(c[:, 0], c[:, 1], zone)
        xy = np.stack([x, y], 1)
        up = float(p["UpDepth"])
        dep = c[:, 2] if c.shape[1] > 2 else np.full(len(c), up)
        sid = ft.get("id", p.get("FaultID"))
        dipdir = p.get("DipDir")
        if dipdir is None:
            dipdir = (_trace_strike(xy) + 90.0) % 360.0
        out.append(Section(sid=int(sid), name=str(p.get("FaultName", sid)), dip=float(p["DipDeg"]),
                           dipdir=float(dipdir), rake=float(p["Rake"]), updepth=up,
                           lowdepth=float(p["LowDepth"]), slip_rate=float(p.get("SlipRate", np.nan)),
                           trace_xy=xy, trace_depth=dep))
    return out


def read_fault_sections_xml(path, zone=11):
    """UCERF3 (old OpenSHA) fault_sections.xml, e.g. from
    branch_averaged_ucerf3_sol_FM3_1.zip (Zenodo 5519802). Layout (checked on
    the FM3.1 file, 2606 sections): <OpenSHA><FaultSectionPrefDataList> holds
    one element per section (tag i0, i1, ...), attributes sectionId,
    sectionName, aveLongTermSlipRate (mm/yr), aveDip, aveRake, aveUpperDepth,
    aveLowerDepth (km), dipDirection (deg), parentSectionName; child
    <FaultTrace> with <Location Latitude Longitude Depth/> points. The
    <ZonePolygon> child is the parent fault's zone and is not used."""
    import xml.etree.ElementTree as ET
    root = ET.parse(path).getroot()
    lst = root.find("FaultSectionPrefDataList")
    if lst is None:
        raise ValueError(f"{path}: no FaultSectionPrefDataList element")
    out = []
    for el in lst:
        a = el.attrib
        tr = el.find("FaultTrace")
        if tr is None:
            raise ValueError(f"{path}: section {a.get('sectionId')} has no FaultTrace")
        locs = [(float(l.get("Longitude")), float(l.get("Latitude")), float(l.get("Depth", "0")))
                for l in tr.findall("Location")]
        c = np.array(locs, float)
        x, y = geo.lonlat_to_utm(c[:, 0], c[:, 1], zone)
        out.append(Section(sid=int(a["sectionId"]), name=a.get("sectionName", a["sectionId"]),
                           dip=float(a["aveDip"]), dipdir=float(a["dipDirection"]), rake=float(a["aveRake"]),
                           updepth=float(a["aveUpperDepth"]), lowdepth=float(a["aveLowerDepth"]),
                           slip_rate=float(a.get("aveLongTermSlipRate", "nan")),
                           trace_xy=np.stack([x, y], 1), trace_depth=c[:, 2]))
    return out


def read_sections(path, zone=11):
    """Fault sections from .xml (UCERF3 / old OpenSHA) or .geojson/.json (OpenSHA GeoJSON)."""
    if str(path).lower().endswith(".xml"):
        return read_fault_sections_xml(path, zone)
    return read_fault_geojson(path, zone)


# ---------------------------------------------------------------- patches
@dataclass
class ReceiverSet:
    x: np.ndarray        # (N, 3) centroids, m
    n: np.ndarray        # (N, 3) unit normals into the hanging wall
    s: np.ndarray        # (N, 3) unit slip directions (nan if no rake)
    strike: np.ndarray
    dip: np.ndarray
    rake: np.ndarray     # nan where unmatched
    area: np.ndarray     # m^2
    fault: np.ndarray    # (N,) object name
    section: np.ndarray  # (N,) matched section id, -1 if none
    slip_rate: np.ndarray

    @property
    def n_patches(self):
        return len(self.area)

    def subset(self, mask):
        return ReceiverSet(**{k: getattr(self, k)[mask] for k in self.__dataclass_fields__})


def _point_section_dist(x, sec):
    """3-D distance from points x (N,3) to a section's dipping surface: each
    trace piece swept down dip (toward DipDir at DipDeg) without a lower limit,
    so CFM surfaces deeper than the section's LowDepth still match."""
    best = np.full(len(x), np.inf)
    dd = np.radians(sec.dip)
    dv = geo.azimuth_vector(sec.dipdir)
    d = np.array([dv[0] * np.cos(dd), dv[1] * np.cos(dd), -np.sin(dd)])
    for k in range(len(sec.trace_xy) - 1):
        p0 = np.array([*sec.trace_xy[k], -sec.trace_depth[k] * 1e3])
        p1 = np.array([*sec.trace_xy[k + 1], -sec.trace_depth[k + 1] * 1e3])
        e = p1 - p0
        L = np.linalg.norm(e)
        if L == 0:
            continue
        e /= L
        d2 = d - (d @ e) * e                     # down-dip direction orthogonal to the piece
        d2 /= np.linalg.norm(d2)
        r = x - p0
        u = np.clip(r @ e, 0.0, L)
        v = np.maximum(r @ d2, 0.0)
        q = p0 + u[:, None] * e + v[:, None] * d2
        best = np.minimum(best, np.linalg.norm(x - q, axis=1))
    return best


def match_sections(x, sections, tol_m):
    """Nearest section surface for each point (3-D, see _point_section_dist);
    -1 beyond tol_m."""
    best = np.full(len(x), np.inf); idx = np.full(len(x), -1)
    for k, sec in enumerate(sections):
        if len(sec.trace_xy) < 2:
            continue
        dist = _point_section_dist(x, sec)
        upd = dist < best
        best[upd] = dist[upd]; idx[upd] = k
    idx[best > tol_m] = -1
    return idx, best


def orient_normals(n, dipdir_deg):
    """Flip normals so their horizontal part points to the dip direction
    (then eq. 3 holds and n points into the hanging wall); for near-horizontal
    triangles (|n_h| < 0.1) use n_z > 0. dipdir nan -> n_z >= 0."""
    n = n.copy()
    dv = geo.azimuth_vector(np.nan_to_num(dipdir_deg))
    h = np.linalg.norm(n[:, :2], axis=1)
    use_dd = (h >= 0.1) & np.isfinite(dipdir_deg)
    flip = np.where(use_dd, np.sum(n * dv, 1) < 0, n[:, 2] < 0)
    n[flip] *= -1.0
    return n


def tsurf_patches(objs, sections, tol_km=5.0):
    """One receiver patch per CFM triangle; rake, dip direction and slip rate
    from the nearest section surface (3-D distance) within tol_km, else rake
    nan and section -1 (flagged, never filled in)."""
    xs, ns, areas, names = [], [], [], []
    for o in objs:
        v = o.verts[o.tris]
        c = v.mean(axis=1)
        cr = np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])
        a = 0.5 * np.linalg.norm(cr, axis=1)
        keep = a > 0
        xs.append(c[keep]); ns.append(cr[keep] / (2 * a[keep])[:, None]); areas.append(a[keep])
        names += [o.name] * int(keep.sum())
    x = np.concatenate(xs); n = np.concatenate(ns); area = np.concatenate(areas)
    idx, _ = match_sections(x, sections, tol_km * 1e3)
    has = idx >= 0
    pick = lambda attr: np.array([getattr(sections[k], attr) if k >= 0 else np.nan for k in idx], float)
    rake, dipdir, rate = pick("rake"), pick("dipdir"), pick("slip_rate")
    n = orient_normals(n, dipdir)
    strike, dip = geo.strike_dip_from_normal(n)
    _, _, _, s = geo.fault_vectors(strike, dip, np.nan_to_num(rake))
    s[~has] = np.nan
    sid = np.array([sections[k].sid if k >= 0 else -1 for k in idx], int)
    return ReceiverSet(x=x, n=n, s=s, strike=strike, dip=dip, rake=np.where(has, rake, np.nan),
                       area=area, fault=np.array(names, dtype=object), section=sid, slip_rate=rate)


def section_patches(sections, patch_km=2.0):
    """Planar rectangles for each section: trace pieces of about patch_km
    along strike, rows of about patch_km down dip from UpDepth to LowDepth,
    dipping toward DipDir at DipDeg. Uses the upper trace only."""
    X, N, S, ST, DP, RK, AR, NM, SID, RT = ([] for _ in range(10))
    for sec in sections:
        dz_total = (sec.lowdepth - sec.updepth) * 1e3
        if dz_total <= 0:
            continue
        w = dz_total / np.sin(np.radians(sec.dip))
        nz = max(1, int(round(w / (patch_km * 1e3))))
        for p0, p1 in zip(sec.trace_xy[:-1], sec.trace_xy[1:]):
            seg = p1 - p0
            L = float(np.linalg.norm(seg))
            if L == 0:
                continue
            strike = float(np.degrees(np.arctan2(seg[0], seg[1])) % 360.0)
            # keep the right-hand rule with the section's dip direction
            if np.cos(np.radians(strike + 90.0 - sec.dipdir)) < 0:
                strike = (strike + 180.0) % 360.0
                p0, p1 = p1, p0
            a, d, n, s = geo.fault_vectors(strike, sec.dip, sec.rake)
            nx = max(1, int(round(L / (patch_km * 1e3))))
            top0 = np.array([p0[0], p0[1], -sec.updepth * 1e3])
            for i in range(nx):
                for j in range(nz):
                    c = top0 + (i + 0.5) * (L / nx) * a + (j + 0.5) * (w / nz) * d
                    X.append(c); N.append(n); S.append(s); ST.append(strike); DP.append(sec.dip)
                    RK.append(sec.rake); AR.append((L / nx) * (w / nz)); NM.append(sec.name)
                    SID.append(sec.sid); RT.append(sec.slip_rate)
    A = lambda v: np.array(v, float)
    return ReceiverSet(x=A(X).reshape(-1, 3), n=A(N).reshape(-1, 3), s=A(S).reshape(-1, 3), strike=A(ST),
                       dip=A(DP), rake=A(RK), area=A(AR), fault=np.array(NM, dtype=object),
                       section=np.array(SID, int), slip_rate=A(RT))


def select(rcv, src, radius_km=100.0, rate_min=1.0):
    """Plan 4.2 selection rule: receivers within radius_km of any source patch
    corner or centroid (coarse; fine for a 100 km rule), and on sections
    slipping at least rate_min mm/yr (patches with no slip rate are dropped
    unless rate_min <= 0)."""
    pts = np.concatenate([src.corners.reshape(-1, 3), src.centroid])
    d = np.full(rcv.n_patches, np.inf)
    for p in np.array_split(pts, max(1, len(pts) // 256)):
        d = np.minimum(d, np.min(np.linalg.norm(rcv.x[:, None, :] - p[None], axis=2), axis=1))
    keep = d <= radius_km * 1e3
    if rate_min > 0:
        keep &= np.nan_to_num(rcv.slip_rate, nan=-1.0) >= rate_min
    return rcv.subset(keep), d
