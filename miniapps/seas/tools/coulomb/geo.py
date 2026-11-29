"""Geometry helpers: UTM projection and fault-plane unit vectors (plan eqs. 1-4).

Frame: x east, y north, z up, metres. Angles in degrees.
Strike phi clockwise from north; dip delta to the right of strike (Aki-Richards);
rake lambda: 0 left-lateral, 90 reverse, 180 right-lateral, -90 normal.
"""
import numpy as np

# WGS84
_A = 6378137.0
_F = 1.0 / 298.257223563
_K0 = 0.9996
_E0 = 500000.0


def _series():
    n = _F / (2.0 - _F)
    A = _A / (1.0 + n) * (1.0 + n**2 / 4.0 + n**4 / 64.0)
    alpha = [n / 2 - 2 * n**2 / 3 + 5 * n**3 / 16 + 41 * n**4 / 180,
             13 * n**2 / 48 - 3 * n**3 / 5 + 557 * n**4 / 1440,
             61 * n**3 / 240 - 103 * n**4 / 140,
             49561 * n**4 / 161280]
    beta = [n / 2 - 2 * n**2 / 3 + 37 * n**3 / 96 - n**4 / 360,
            n**2 / 48 + n**3 / 15 - 437 * n**4 / 1440,
            17 * n**3 / 480 - 37 * n**4 / 840,
            4397 * n**4 / 161280]
    delta = [2 * n - 2 * n**2 / 3 - 2 * n**3 + 116 * n**4 / 45,
             7 * n**2 / 3 - 8 * n**3 / 5 - 227 * n**4 / 45,
             56 * n**3 / 15 - 136 * n**4 / 35,
             4279 * n**4 / 630]
    return n, A, alpha, beta, delta


_N, _AA, _ALPHA, _BETA, _DELTA = _series()


def zone_lon0(zone):
    return -183.0 + 6.0 * zone


def lonlat_to_utm(lon, lat, zone=11):
    """WGS84 lon/lat (deg) -> UTM easting, northing (m), northern hemisphere.
    Krueger series to n^4 (Karney 2011); sub-millimetre inside the zone."""
    lon = np.asarray(lon, float); lat = np.asarray(lat, float)
    phi = np.radians(lat); lam = np.radians(lon - zone_lon0(zone))
    c = 2.0 * np.sqrt(_N) / (1.0 + _N)
    t = np.sinh(np.arctanh(np.sin(phi)) - c * np.arctanh(c * np.sin(phi)))
    xi = np.arctan2(t, np.cos(lam))
    eta = np.arctanh(np.sin(lam) / np.sqrt(1.0 + t * t))
    E = eta.copy(); N = xi.copy()
    for j, a in enumerate(_ALPHA, start=1):
        E += a * np.cos(2 * j * xi) * np.sinh(2 * j * eta)
        N += a * np.sin(2 * j * xi) * np.cosh(2 * j * eta)
    return _E0 + _K0 * _AA * E, _K0 * _AA * N


def utm_to_lonlat(x, y, zone=11):
    """Inverse of lonlat_to_utm."""
    xi = np.asarray(y, float) / (_K0 * _AA)
    eta = (np.asarray(x, float) - _E0) / (_K0 * _AA)
    xp = xi.copy(); ep = eta.copy()
    for j, b in enumerate(_BETA, start=1):
        xp -= b * np.sin(2 * j * xi) * np.cosh(2 * j * eta)
        ep -= b * np.cos(2 * j * xi) * np.sinh(2 * j * eta)
    chi = np.arcsin(np.sin(xp) / np.cosh(ep))
    phi = chi.copy()
    for j, d in enumerate(_DELTA, start=1):
        phi += d * np.sin(2 * j * chi)
    lam = np.arctan2(np.sinh(ep), np.cos(xp))
    return np.degrees(lam) + zone_lon0(zone), np.degrees(phi)


def fault_vectors(strike, dip, rake):
    """Plan eqs. (1)-(4): strike a, down-dip d, normal n (into hanging wall),
    slip s (hanging wall relative to footwall). Accepts scalars or arrays;
    returns arrays of shape (..., 3)."""
    p = np.radians(np.asarray(strike, float))
    dl = np.radians(np.asarray(dip, float))
    r = np.radians(np.asarray(rake, float))
    z = np.zeros_like(p)
    a = np.stack([np.sin(p), np.cos(p), z], -1)
    d = np.stack([np.cos(p) * np.cos(dl), -np.sin(p) * np.cos(dl), -np.sin(dl)], -1)
    n = np.stack([np.cos(p) * np.sin(dl), -np.sin(p) * np.sin(dl), np.cos(dl)], -1)
    s = np.cos(r)[..., None] * a - np.sin(r)[..., None] * d
    return a, d, n, s


def strike_dip_from_normal(n):
    """Inverse of eq. (3) for a unit normal pointing into the hanging wall
    (n_z >= 0, or horizontal part pointing to the dip direction).
    Returns strike in [0, 360), dip in [0, 90]."""
    n = np.asarray(n, float)
    dip = np.degrees(np.arccos(np.clip(n[..., 2], -1.0, 1.0)))
    strike = np.degrees(np.arctan2(-n[..., 1], n[..., 0])) % 360.0
    return strike, dip


def azimuth_vector(az_deg):
    """Horizontal unit vector at azimuth az (clockwise from north)."""
    t = np.radians(np.asarray(az_deg, float))
    return np.stack([np.sin(t), np.cos(t), np.zeros_like(t)], -1)


def datum_to_wgs84_utm(x, y, src_crs, zone=11):
    """Projected coordinates in another CRS (e.g. CFM 7.0: 'EPSG:26711',
    UTM 11N on NAD27) -> WGS84 UTM `zone` metres, with pyproj/PROJ choosing the
    best transformation available on this machine. Returns (x, y, info) where
    info names the transformation used, its stated accuracy (m, -1 if unknown)
    and whether a better one exists but lacks its grid (best_available False),
    so every output can record it. Needs pyproj."""
    import pyproj
    from pyproj.aoi import AreaOfInterest
    from pyproj.transformer import TransformerGroup
    x = np.asarray(x, float); y = np.asarray(y, float)
    dst = f"EPSG:{32600 + zone}"
    # area of interest = the data's lon/lat box, so PROJ ranks the operations
    # valid there first (without it the first entry can be another region's)
    src = pyproj.CRS(src_crs)
    lon, lat = pyproj.Transformer.from_crs(src, src.geodetic_crs, always_xy=True).transform(x, y)
    aoi = AreaOfInterest(float(np.min(lon)), float(np.min(lat)), float(np.max(lon)), float(np.max(lat)))
    tg = TransformerGroup(src, dst, always_xy=True, area_of_interest=aoi)
    if not tg.transformers:
        raise RuntimeError(f"no usable transformation {src_crs} -> {dst} on this machine")
    t = tg.transformers[0]
    xo, yo = t.transform(x, y)
    info = {"src": src_crs, "dst": dst, "description": t.description, "accuracy_m": t.accuracy,
            "best_available": bool(tg.best_available), "area_of_interest": [aoi.west_lon_degree,
            aoi.south_lat_degree, aoi.east_lon_degree, aoi.north_lat_degree]}
    return np.asarray(xo), np.asarray(yo), info
