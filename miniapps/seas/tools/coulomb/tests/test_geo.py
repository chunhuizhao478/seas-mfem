import numpy as np
import pytest

from coulomb import geo


def test_utm_matches_pyproj():
    pyproj = pytest.importorskip("pyproj")
    tr = pyproj.Transformer.from_crs("EPSG:4326", "EPSG:32611", always_xy=True)
    lon, lat = np.meshgrid(np.linspace(-121.5, -114.0, 16), np.linspace(32.0, 37.5, 12))
    x, y = geo.lonlat_to_utm(lon, lat)
    xr, yr = tr.transform(lon, lat)
    assert np.max(np.abs(x - xr)) < 1e-3 and np.max(np.abs(y - yr)) < 1e-3


def test_utm_round_trip():
    lon, lat = np.meshgrid(np.linspace(-121.5, -114.0, 9), np.linspace(32.0, 37.5, 7))
    lo, la = geo.utm_to_lonlat(*geo.lonlat_to_utm(lon, lat))
    assert np.max(np.abs(lo - lon)) < 1e-9 and np.max(np.abs(la - lat)) < 1e-9


def test_plan_eq_examples():
    # plan 2.1 check: vertical fault striking north
    a, d, n, s = geo.fault_vectors(0.0, 90.0, 90.0)
    assert np.allclose(n, [1, 0, 0]) and np.allclose(s, [0, 0, 1])
    # worked example, plan 5.2 and eq. (12)
    a, d, n, s = geo.fault_vectors(320.0, 90.0, 180.0)
    assert np.allclose(a, [-0.6428, 0.7660, 0], atol=1e-4)
    assert np.allclose(n, [0.7660, 0.6428, 0], atol=1e-4)
    assert np.allclose(s, [0.6428, -0.7660, 0], atol=1e-4)
    a, d, n, s = geo.fault_vectors(70.0, 90.0, 0.0)
    assert np.allclose(n, [0.3420, -0.9397, 0], atol=1e-4) and np.allclose(s, a)


def test_vectors_orthonormal_and_inverse():
    rng = np.random.default_rng(0)
    st, di, ra = rng.uniform(0, 360, 500), rng.uniform(1, 90, 500), rng.uniform(-180, 180, 500)
    a, d, n, s = geo.fault_vectors(st, di, ra)
    for u in (a, d, n, s):
        assert np.allclose(np.linalg.norm(u, axis=1), 1.0)
    assert np.allclose(np.sum(a * d, 1), 0) and np.allclose(np.sum(a * n, 1), 0)
    assert np.allclose(np.sum(s * n, 1), 0)
    st2, di2 = geo.strike_dip_from_normal(n)
    good = di < 89.9   # strike of a vertical plane is defined up to the n sign, which eq. 3 fixes anyway
    dst = (st2 - st + 180) % 360 - 180
    assert np.max(np.abs(dst[good])) < 1e-8 and np.max(np.abs(di2 - di)) < 1e-8
