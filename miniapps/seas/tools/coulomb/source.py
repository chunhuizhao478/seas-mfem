"""Plan Step 1 (read the event) and Step 2 (source patches and slip).

Every source ends as a SourceModel: rectangles split into two triangles
(plan eq. 10: T1 = (P1, P2, P3), T2 = (P1, P3, P4)), each with a slip vector
du = D * s (plan eq. 11), in the UTM 11N frame (m, z up).

File-format facts that could not be checked from the cloud (the proxy blocks
USGS, Zenodo and SRCMOD) are not guessed silently:
  * which point of a subfault the listed lat/lon/depth is (centre or top
    centre) is detected per segment from the segment's top depth, and an
    explicit ref_point="center"/"top" is required when it cannot be detected;
  * units are stated per reader and checked by the moment gate (plan C1).
"""
import json
import re
from dataclasses import dataclass, field

import numpy as np

from . import geo

DYNE_CM = 1.0e-7  # N m


def moment_from_mw(mw):
    """Plan eq. (8), Hanks-Kanamori, N m."""
    return 10.0 ** (1.5 * mw + 9.1)


# --------------------------------------------------------------------- event
@dataclass
class Event:
    event_id: str
    lon: float
    lat: float
    depth_km: float
    mag: float
    planes: list = field(default_factory=list)   # [(strike, dip, rake), ...]
    m0_nm: float = None                           # moment-tensor scalar moment
    ffm_m0_nm: float = None                       # finite-fault product moment
    ffm_files: dict = field(default_factory=dict)  # name -> url
    mechanisms: list = field(default_factory=list)  # every moment-tensor / focal-mechanism product, see read_comcat_event


def _num(props, key):
    v = props.get(key)
    return None if v in (None, "") else float(v)


def read_comcat_event(path_or_dict):
    """ComCat event detail GeoJSON (fdsnws/event/1/query?eventid=..&format=geojson).
    Uses the preferred (first) product of each type."""
    d = path_or_dict
    if not isinstance(d, dict):
        with open(path_or_dict) as f:
            d = json.load(f)
    prods = d["properties"]["products"]
    o = prods["origin"][0]["properties"]
    ev = Event(event_id=d.get("id", ""), lon=float(o["longitude"]),
               lat=float(o["latitude"]), depth_km=float(o["depth"]),
               mag=float(o["magnitude"]))
    # every moment-tensor and focal-mechanism product (solutions can disagree;
    # the preferred one may have no nodal planes filled in)
    for ptype in ("moment-tensor", "focal-mechanism"):
        for prod in prods.get(ptype, []):
            p = prod["properties"]
            planes = []
            for k in (1, 2):
                st, di, ra = (_num(p, f"nodal-plane-{k}-{q}") for q in ("strike", "dip", "rake"))
                if None not in (st, di, ra):
                    planes.append((st, di, ra))
            ev.mechanisms.append({
                "product": ptype, "source": prod.get("source", p.get("eventsource", "")),
                "type": p.get("derived-magnitude-type", p.get("beachball-type", "")),
                "mw": _num(p, "derived-magnitude"), "m0_nm": _num(p, "scalar-moment"),
                "depth_km": _num(p, "derived-depth"), "planes": planes})
    for m in ev.mechanisms:          # backward compatible: first product with planes
        if m["product"] == "moment-tensor" and m["planes"] and not ev.planes:
            ev.planes = list(m["planes"])
    mts = prods.get("moment-tensor", [])
    if mts:
        ev.m0_nm = _num(mts[0]["properties"], "scalar-moment")
    for ff in prods.get("finite-fault", [])[:1]:
        ev.ffm_m0_nm = _num(ff["properties"], "scalar-moment")
        ev.ffm_files = {k: v.get("url") for k, v in ff.get("contents", {}).items()}
    return ev


# -------------------------------------------------------------------- source
@dataclass
class SourceModel:
    """Rectangular patches, each also stored as two triangles."""
    corners: np.ndarray    # (Np, 4, 3) P1..P4, m
    strike: np.ndarray     # (Np,)
    dip: np.ndarray
    rake: np.ndarray
    slip: np.ndarray       # (Np,) m
    mu: np.ndarray         # (Np,) Pa, rigidity used for moment
    segment: np.ndarray    # (Np,) int
    moment_listed: np.ndarray = None  # (Np,) N m, if the file lists it
    meta: dict = field(default_factory=dict)

    @property
    def n(self):
        return len(self.slip)

    @property
    def area(self):
        c = self.corners
        return np.linalg.norm(np.cross(c[:, 1] - c[:, 0], c[:, 3] - c[:, 0]), axis=1)

    @property
    def centroid(self):
        return self.corners.mean(axis=1)

    def slip_vectors(self):
        """Plan eq. (11): du = D s, hanging wall relative to footwall."""
        _, _, _, s = geo.fault_vectors(self.strike, self.dip, self.rake)
        return self.slip[:, None] * s

    def triangles(self):
        """(2Np, 3, 3) triangles T1=(P1,P2,P3), T2=(P1,P3,P4), and (2Np, 3) slip vectors."""
        c = self.corners
        t1 = np.stack([c[:, 0], c[:, 1], c[:, 2]], 1)
        t2 = np.stack([c[:, 0], c[:, 2], c[:, 3]], 1)
        tris = np.stack([t1, t2], 1).reshape(-1, 3, 3)
        du = np.repeat(self.slip_vectors(), 2, axis=0)
        return tris, du

    def moment(self):
        """sum_k mu_k A_k D_k (N m), with each patch's own rigidity."""
        return float(np.sum(self.mu * self.area * self.slip))


def rect_corners(ref_xyz, strike, dip, dx, dz, ref_point):
    """Plan eq. (10). ref_point 'top' = top centre c0, 'center' = patch centre.
    dx, dz along strike / down dip (m). Returns (N, 4, 3)."""
    ref = np.atleast_2d(np.asarray(ref_xyz, float))
    a, d, _, _ = geo.fault_vectors(strike, dip, 0.0)
    a = np.atleast_2d(a); d = np.atleast_2d(d)
    dx = np.broadcast_to(np.asarray(dx, float), (len(ref),))[:, None]
    dz = np.broadcast_to(np.asarray(dz, float), (len(ref),))[:, None]
    if ref_point == "top":
        c0 = ref
    elif ref_point == "center":
        c0 = ref - 0.5 * dz * d
    else:
        raise ValueError(f"ref_point must be 'top' or 'center', got {ref_point!r}")
    p1 = c0 - 0.5 * dx * a
    p2 = c0 + 0.5 * dx * a
    return np.stack([p1, p2, p2 + dz * d, p1 + dz * d], 1)


def detect_ref_point(depths_km, top_km, dz_km, dip_deg, tol=0.25):
    """Decide whether listed depths are patch top centres or centres, from the
    segment's top depth. Raises if neither fits (no silent guess)."""
    zmin = float(np.min(depths_km))
    sd = dz_km * np.sin(np.radians(dip_deg))
    if abs(zmin - top_km) <= tol * sd:
        return "top"
    if abs(zmin - (top_km + 0.5 * sd)) <= tol * sd:
        return "center"
    raise ValueError(
        f"cannot tell the subfault reference point: shallowest listed depth {zmin:.3f} km, "
        f"segment top {top_km:.3f} km, half patch height {0.5 * sd:.3f} km; pass ref_point explicitly")


def wells_coppersmith_size(mw):
    """Rupture length and width (km) from Wells & Coppersmith (1994), all slip
    types: log10 RA = -3.49 + 0.91 M (km^2), log10 RW = -1.01 + 0.32 M (km);
    L = RA / RW. M 5.0 -> RA 11.5 km^2, W 3.9 km, L 3.0 km."""
    area = 10.0 ** (-3.49 + 0.91 * mw)
    width = 10.0 ** (-1.01 + 0.32 * mw)
    return area / width, width


def mechanism_sources(ev, mu=30e9, zone=11):
    """No finite-fault model: one uniform rectangle per nodal plane of every
    mechanism product, centred on the hypocentre, sized by Wells & Coppersmith
    (1994) from the product's own Mw (from its scalar moment if given, else
    the event magnitude). Returns [(label, SourceModel)], an ensemble: both
    planes of each solution, since the fault plane is not known."""
    out = []
    for m in ev.mechanisms:
        if m["m0_nm"]:
            mw = (np.log10(m["m0_nm"]) - 9.1) / 1.5
        elif m["mw"]:
            mw = m["mw"]
        else:
            mw = ev.mag
        L, W = wells_coppersmith_size(mw)
        for k, (st, di, ra) in enumerate(m["planes"], start=1):
            src = uniform_rectangle(ev.lon, ev.lat, ev.depth_km, st, di, ra, L, W, mw, mu=mu, zone=zone)
            src.meta.update({"mechanism": m, "plane": k, "length_km": L, "width_km": W})
            out.append((f"{m['source']} {m['product']} {m['type']} plane {k} ({st:.0f}/{di:.0f}/{ra:.0f}) Mw {mw:.2f}", src))
    return out


def uniform_rectangle(lon, lat, depth_km, strike, dip, rake, length_km, width_km,
                      mw, mu=30e9, zone=11):
    """One uniform-slip rectangle centred on the hypocentre (plan 5.2, no FFM).
    The top is clipped at the surface (the rectangle is shifted down, not cut).
    Slip from plan eq. (9): D = M0 / (mu L W)."""
    x, y = geo.lonlat_to_utm(lon, lat, zone)
    _, d, _, _ = geo.fault_vectors(strike, dip, 0.0)
    L, W = length_km * 1e3, width_km * 1e3
    centre = np.array([x, y, -depth_km * 1e3])
    top = centre - 0.5 * W * d
    if top[2] > 0.0:                      # above ground: shift down dip
        top = top - (top[2] / d[2]) * d   # d_z < 0
    c = rect_corners(top, strike, dip, L, W, "top")
    D = moment_from_mw(mw) / (mu * L * W)
    return SourceModel(corners=c, strike=np.array([strike], float), dip=np.array([dip], float),
                       rake=np.array([rake], float), slip=np.array([D]), mu=np.array([mu]),
                       segment=np.array([0]), meta={"kind": "uniform", "mw": mw})


# ------------------------------------------------------- USGS FFM .param
_SEG_RE = re.compile(r"#\s*Fault_segment\s*=\s*(\d+)\s+nx\(Along-strike\)\s*=\s*(\d+)\s+"
                     r"Dx\s*=\s*([\d.eE+-]+)\s*km\s+ny\(downdip\)\s*=\s*(\d+)\s+Dy\s*=\s*([\d.eE+-]+)\s*km",
                     re.I)


def read_usgs_param(path, ref_point="auto", zone=11):
    """USGS NEIC finite-fault 'basic_inversion.param'.
    Assumed layout (checked on real files by the C1 moment gate):
      '#Fault_segment = k nx(Along-strike)= .. Dx= ..km ny(downdip)= .. Dy= ..km'
      '#Boundary of Fault_segment ...' then '#Lon. Lat. Depth' and corner rows
      '#Lat. Lon. depth slip rake strike dip t_rup t_ris t_fal mo' then rows.
    Units assumed: depth km, slip cm, mo dyne-cm. The implied rigidity
    mo / (A slip) of every patch must be physical (implied_rigidity_check);
    a slip or area unit error moves it by orders of magnitude."""
    with open(path) as f:
        lines = [ln.rstrip("\n") for ln in f]
    segs = []
    i = 0
    while i < len(lines):
        m = _SEG_RE.search(lines[i])
        if not m:
            i += 1
            continue
        seg = dict(k=int(m.group(1)), nx=int(m.group(2)), dx=float(m.group(3)),
                   ny=int(m.group(4)), dy=float(m.group(5)), boundary=[], rows=[], cols=None)
        i += 1
        # boundary corners until the column header
        while i < len(lines) and not re.match(r"#\s*Lat\.?\s+Lon", lines[i], re.I):
            s = lines[i].strip()
            if s and not s.startswith("#"):
                seg["boundary"].append([float(v) for v in s.split()[:3]])
            i += 1
        seg["cols"] = [c.strip(".").lower() for c in lines[i].lstrip("#").split()]
        i += 1
        while len(seg["rows"]) < seg["nx"] * seg["ny"] and i < len(lines):
            s = lines[i].strip()
            if s and not s.startswith("#"):
                seg["rows"].append([float(v) for v in s.split()])
            i += 1
        if len(seg["rows"]) != seg["nx"] * seg["ny"]:
            raise ValueError(f"segment {seg['k']}: {len(seg['rows'])} rows, expected {seg['nx'] * seg['ny']}")
        segs.append(seg)
    if not segs:
        raise ValueError(f"{path}: no '#Fault_segment' header found")
    out = []
    for seg in segs:
        r = np.array(seg["rows"]); c = seg["cols"]
        col = {name: r[:, c.index(name)] for name in
               ("lat", "lon", "depth", "slip", "rake", "strike", "dip") }
        top = min(b[2] for b in seg["boundary"]) if seg["boundary"] else None
        rp = ref_point
        if rp == "auto":
            if top is None:
                raise ValueError("no segment boundary depths; pass ref_point explicitly")
            rp = detect_ref_point(col["depth"], top, seg["dy"], float(np.median(col["dip"])))
        x, y = geo.lonlat_to_utm(col["lon"], col["lat"], zone)
        ref = np.stack([x, y, -col["depth"] * 1e3], 1)
        corners = rect_corners(ref, col["strike"], col["dip"], seg["dx"] * 1e3, seg["dy"] * 1e3, rp)
        slip = col["slip"] * 1e-2
        area = seg["dx"] * seg["dy"] * 1e6
        mo = r[:, c.index("mo")] * DYNE_CM if "mo" in c else None
        with np.errstate(divide="ignore", invalid="ignore"):
            mu = np.where(slip > 0, mo / (area * slip), np.nan) if mo is not None else np.full(len(slip), np.nan)
        out.append(SourceModel(corners=corners, strike=col["strike"], dip=col["dip"], rake=col["rake"],
                               slip=slip, mu=mu, segment=np.full(len(slip), seg["k"]),
                               moment_listed=mo, meta={"ref_point": rp}))
    return concat(out, meta={"kind": "usgs_param", "path": str(path)})


# ------------------------------------------------------------ SRCMOD .fsp
def _kv(line):
    """'% Size : LEN = 60 km  WID = 18 km  Mw = 7.1' -> {'LEN': 60.0, ...}"""
    return {k.upper(): float(v) for k, v in
            re.findall(r"([A-Za-z0-9_]+)\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", line)}


def read_fsp(path, ref_point="auto", zone=11):
    """SRCMOD .fsp. Assumed layout (checked on real files by the C1 gates):
    '%'-comment header with KEY = value pairs (LEN, WID, Mo, STRK, DIP, RAKE,
    Htop, Dx, Dz, Nx, Nz); optional '% VELOCITY-DENSITY STRUCTURE' block
    (DEPTH km, P-VEL, S-VEL km/s, DENS g/cm^3); optional per-segment blocks
    starting at a line with 'SEGMENT' (STRIKE, DIP, LEN, WID, Dx, Dz, Z2top);
    data rows under a column-header line containing LAT and LON.
    Units assumed: LAT/LON deg, Z km, SLIP m."""
    with open(path) as f:
        lines = [ln.rstrip("\n") for ln in f]
    glob = {}
    layers = []
    blocks = []          # list of (params, cols, rows)
    cur = None
    cols = None
    in_vel = False
    for ln in lines:
        s = ln.strip()
        if not s:
            continue
        if s.startswith("%"):
            body = s.lstrip("%").strip()
            up = body.upper()
            if "VELOCITY-DENSITY" in up:
                in_vel = True
                continue
            if in_vel:
                toks = body.split()
                try:
                    vals = [float(t) for t in toks]
                    if len(vals) >= 4:
                        layers.append(vals[:4])
                    continue
                except ValueError:
                    if layers and not re.match(r"^\[|DEPTH|NO\.", up):
                        in_vel = False
                    else:
                        continue
            if "SEGMENT" in up:
                cur = {"params": dict(glob), "rows": []}
                cur["params"].update(_kv(body))
                blocks.append(cur)
                cols = None
                continue
            if re.search(r"\bLAT\b", up) and re.search(r"\bLON\b", up):
                cols = [t.upper() for t in re.findall(r"[A-Za-z_=]+", body)]
                cols = [t.split("==")[0] for t in cols]
                continue
            kv = _kv(body)
            if cur is None:
                glob.update(kv)
            else:
                cur["params"].update(kv)
            continue
        if cols is None:
            raise ValueError(f"{path}: data row before a LAT/LON column header: {s[:60]}")
        if cur is None:
            cur = {"params": dict(glob), "rows": []}
            blocks.append(cur)
        cur["cols"] = cols
        cur["rows"].append([float(v) for v in s.split()])
    blocks = [b for b in blocks if b["rows"]]
    if not blocks:
        raise ValueError(f"{path}: no subfault rows")
    lay = np.array(layers) if layers else None
    out = []
    for k, b in enumerate(blocks, start=1):
        p = {**glob, **b["params"]}
        r = np.array(b["rows"]); c = b["cols"]
        g = lambda name: r[:, c.index(name)] if name in c else None
        lat, lon, z, slip = g("LAT"), g("LON"), g("Z"), g("SLIP")
        if any(v is None for v in (lat, lon, z, slip)):
            raise ValueError(f"segment {k}: needs LAT, LON, Z, SLIP columns, has {c}")
        strike = np.full(len(r), p.get("STRIKE", p.get("STRK", np.nan)))
        dip = np.full(len(r), p.get("DIP", np.nan))
        rake = g("RAKE") if g("RAKE") is not None else np.full(len(r), p.get("RAKE", np.nan))
        if np.isnan(strike).any() or np.isnan(dip).any() or np.isnan(rake).any():
            raise ValueError(f"segment {k}: strike/dip/rake missing")
        dx, dz = p.get("DX"), p.get("DZ")
        if dx is None or dz is None:
            raise ValueError(f"segment {k}: Dx/Dz missing")
        rp = ref_point
        if rp == "auto":
            top = p.get("Z2TOP", p.get("HTOP"))
            if top is None:
                raise ValueError(f"segment {k}: no top depth (Z2top/Htop); pass ref_point explicitly")
            rp = detect_ref_point(z, top, dz, float(dip[0]))
        x, y = geo.lonlat_to_utm(lon, lat, zone)
        ref = np.stack([x, y, -z * 1e3], 1)
        corners = rect_corners(ref, strike, dip, dx * 1e3, dz * 1e3, rp)
        mu = np.full(len(r), np.nan)
        if lay is not None:
            # rigidity of the layer holding the patch centre: mu = rho Vs^2
            zc = -corners.mean(axis=1)[:, 2] / 1e3
            idx = np.clip(np.searchsorted(lay[:, 0], zc, side="right") - 1, 0, len(lay) - 1)
            mu = lay[idx, 3] * 1e3 * (lay[idx, 2] * 1e3) ** 2
        mo = g("SF_MOMENT")
        out.append(SourceModel(corners=corners, strike=strike, dip=dip, rake=rake, slip=slip, mu=mu,
                               segment=np.full(len(r), k), moment_listed=mo, meta={"ref_point": rp}))
    return concat(out, meta={"kind": "fsp", "path": str(path), "header": glob,
                             "layers": None if lay is None else lay.tolist()})


def implied_rigidity_check(m, lo=10e9, hi=80e9):
    """C1 unit gate for files that list per-patch moment (USGS .param):
    mu_k = mo_k / (A_k D_k) must lie in [lo, hi] Pa for every slipping patch.
    (sum mu A D = sum mo by construction, so the moment sum alone cannot see a
    slip or area unit error.) Returns (ok, min, max)."""
    live = m.slip > 0
    mu = m.mu[live]
    if mu.size == 0 or np.isnan(mu).any():
        return False, float("nan"), float("nan")
    return bool(np.all((mu >= lo) & (mu <= hi))), float(mu.min()), float(mu.max())


def concat(models, meta=None):
    cat = lambda name: np.concatenate([getattr(m, name) for m in models])
    ml = None
    if all(m.moment_listed is not None for m in models):
        ml = cat("moment_listed")
    return SourceModel(corners=cat("corners"), strike=cat("strike"), dip=cat("dip"), rake=cat("rake"),
                       slip=cat("slip"), mu=cat("mu"), segment=cat("segment"), moment_listed=ml,
                       meta={**(meta or {}), "segments": [m.meta for m in models]})


# ------------------------------------------------------- kernel slip sign
def cutde_slip_components(tris, du, sign):
    """Slip vectors (ENU) -> cutde's per-triangle [strike-slip, dip-slip, opening].
    Frame per Nikkhoo & Walter (2015): n' = normalised (V2-V1) x (V3-V1),
    strike' = e_z x n' (e_y * n'_z if n' is vertical, as cutde
    geometry.py does), dip' = n' x strike'.
    `sign` (+1/-1) is cutde's convention for which side moves; it is measured
    by jump_test, never assumed."""
    v1, v2, v3 = tris[:, 0], tris[:, 1], tris[:, 2]
    nn = np.cross(v2 - v1, v3 - v1)
    nn /= np.linalg.norm(nn, axis=1)[:, None]
    st = np.cross(np.array([0.0, 0.0, 1.0]), nn)
    sn = np.linalg.norm(st, axis=1)
    vert = sn < 1e-12
    st[vert] = np.stack([np.zeros(vert.sum()), nn[vert, 2], np.zeros(vert.sum())], 1)   # e_y * n'_z, as cutde
    st[~vert] /= sn[~vert][:, None]
    dp = np.cross(nn, st)
    comp = np.stack([np.sum(du * st, 1), np.sum(du * dp, 1), np.sum(du * nn, 1)], 1)
    return sign * comp


def jump_test(src, sign, nu=0.25, eps=1.0, rtol=0.02):
    """Plan 5.2 sign check, on every source patch: displacement eps metres
    either side of the patch centroid, (u_hw - u_fw) . s / D must be ~1
    (eps is small next to the patch, so the jump is the full slip).
    Observed at the centroid of T1, not the rectangle centre, which sits on
    the edge shared by T1 and T2 where the kernel is singular.
    Returns (ok, ratios). Needs cutde."""
    import cutde.halfspace as hs
    tris, du = src.triangles()
    comp = cutde_slip_components(tris, du, sign)
    _, _, n, s = geo.fault_vectors(src.strike, src.dip, src.rake)
    c = tris[0::2].mean(axis=1)   # centroid of T1 (the rectangle centre lies on the shared edge)
    obs = np.concatenate([c + eps * n, c - eps * n])
    obs[:, 2] = np.minimum(obs[:, 2], -1e-3)   # stay in the half-space
    ratios = np.full(src.n, np.nan)
    live = src.slip > 0
    if live.any():
        # one call per patch keeps memory at (2 obs x 2 tri)
        for k in np.flatnonzero(live):
            o = obs[[k, k + src.n]]
            M = hs.disp_matrix(o, tris[2 * k:2 * k + 2], nu)
            u = np.einsum("oitj,tj->oi", M, comp[2 * k:2 * k + 2])
            ratios[k] = (u[0] - u[1]) @ s[k] / src.slip[k]
    ok = bool(np.all(np.abs(ratios[live] - 1.0) < rtol))
    return ok, ratios
