import numpy as np
import pytest

from coulomb import geo, receivers, source
from coulomb.tests import fixtures as fx


def _plane_mesh(x0, y0, strike, dip, L, W, nx, nz, rng):
    """Triangulated planar fault, top edge at the surface; random vertex order."""
    a, d, _, _ = geo.fault_vectors(strike, dip, 0.0)
    o = np.array([x0, y0, 0.0])
    v = np.array([o + i * L / nx * a + j * W / nz * d for j in range(nz + 1) for i in range(nx + 1)])
    t = []
    for j in range(nz):
        for i in range(nx):
            q = j * (nx + 1) + i
            for tri in ([q, q + 1, q + nx + 2], [q, q + nx + 2, q + nx + 1]):
                t.append(tri if rng.random() < 0.5 else tri[::-1])   # mixed orientation
    return v, np.array(t)


@pytest.mark.parametrize("zpos", ["Elevation", "Depth"])
def test_tsurf_patches(tmp_path, zpos):
    rng = np.random.default_rng(3)
    lon0, lat0 = -117.3, 35.2
    x0, y0 = geo.lonlat_to_utm(lon0, lat0)
    v1, t1 = _plane_mesh(x0, y0, 70.0, 60.0, 20e3, 12e3, 8, 4, rng)
    v2, t2 = _plane_mesh(x0 + 300e3, y0, 0.0, 90.0, 10e3, 10e3, 2, 2, rng)   # far: unmatched
    zs = -1.0 if zpos == "Depth" else 1.0
    p = tmp_path / "cfm.ts"
    fx.write_tsurf(p, [("GRLK-test", v1 * [1, 1, zs], t1), ("FAR-test", v2 * [1, 1, zs], t2)], zpositive=zpos)
    objs = receivers.read_tsurf(p)
    assert [o.name for o in objs] == ["GRLK-test", "FAR-test"]
    assert len(objs[0].tris) == 64 and len(objs[0].verts) == 45
    assert np.allclose(objs[0].verts, v1, atol=1e-3)
    # section along the same trace, dipping to strike + 90 = 160, left-lateral
    tl = np.array([[x0, y0], [x0 + 20e3 * np.sin(np.radians(70)), y0 + 20e3 * np.cos(np.radians(70))]])
    lo, la = geo.utm_to_lonlat(tl[:, 0], tl[:, 1])
    sp = tmp_path / "sec.geojson"
    fx.write_sections(sp, [dict(id=7, name="Garlock test", lonlat=list(zip(lo, la)), dip=60.0, dipdir=160.0,
                                rake=0.0, up=0.0, low=12e3 * np.sin(np.radians(60)) / 1e3, rate=7.0)])
    secs = receivers.read_fault_geojson(sp)
    r = receivers.tsurf_patches(objs, secs, tol_km=5.0)
    near = r.fault == "GRLK-test"
    assert near.sum() == 64 and (r.section[near] == 7).all() and (r.section[~near] == -1).all()
    assert np.allclose(r.strike[near], 70.0, atol=1e-5) and np.allclose(r.dip[near], 60.0, atol=1e-5)
    assert np.allclose(r.n[near], geo.fault_vectors(70, 60, 0)[2], atol=1e-7)
    assert np.allclose(r.s[near], geo.fault_vectors(70, 60, 0)[0], atol=1e-7)
    assert np.isnan(r.rake[~near]).all() and np.isnan(r.s[~near]).all()
    assert r.area[near].sum() == pytest.approx(20e3 * 12e3, rel=1e-7)   # file holds mm


def test_vertical_surface_orients_by_dipdir():
    n = np.array([[0.3420, -0.9397, 0.0], [-0.3420, 0.9397, 0.0]])
    o = receivers.orient_normals(n, np.array([160.0, 160.0]))
    assert np.allclose(o, [[0.3420, -0.9397, 0.0]] * 2)
    st, di = geo.strike_dip_from_normal(o)
    assert np.allclose(st, 70.0, atol=0.01) and np.allclose(di, 90.0)


def test_section_patches_and_right_hand_rule(tmp_path):
    x0, y0 = geo.lonlat_to_utm(-117.0, 34.5)
    a = geo.azimuth_vector(300.0)[:2]
    tr = np.array([[x0, y0], [x0 + 10e3 * a[0], y0 + 10e3 * a[1]], [x0 + 20e3 * a[0], y0 + 20e3 * a[1]]])
    for order in (tr, tr[::-1]):        # trace digitised either way
        lo, la = geo.utm_to_lonlat(order[:, 0], order[:, 1])
        sp = tmp_path / "s.geojson"
        fx.write_sections(sp, [dict(id=1, name="SAF test", lonlat=list(zip(lo, la)), dip=90.0, dipdir=30.0,
                                    rake=180.0, up=0.0, low=16.0, rate=30.0)])
        r = receivers.section_patches(receivers.read_fault_geojson(sp), patch_km=2.0)
        assert r.n_patches == 2 * 5 * 8
        assert r.area.sum() == pytest.approx(20e3 * 16e3, rel=1e-9)
        assert np.allclose(r.strike, 300.0) and np.allclose(r.dip, 90.0)
        assert np.allclose(r.n, geo.fault_vectors(300, 90, 180)[2], atol=1e-12)
        assert np.allclose(r.s, geo.fault_vectors(300, 90, 180)[3], atol=1e-12)
        assert np.max(r.x[:, 2]) == pytest.approx(-1e3) and np.min(r.x[:, 2]) == pytest.approx(-15e3)


def test_dipdir_default_is_strike_plus_90(tmp_path):
    x0, y0 = geo.lonlat_to_utm(-117.0, 34.5)
    lo, la = geo.utm_to_lonlat(np.array([x0, x0 + 10e3]), np.array([y0, y0]))   # strike 90
    sp = tmp_path / "d.geojson"
    fx.write_sections(sp, [dict(id=2, name="x", lonlat=list(zip(lo, la)), dip=45.0, dipdir=None,
                                rake=90.0, up=0.0, low=10.0, rate=1.0)])
    sec = receivers.read_fault_geojson(sp)[0]
    assert sec.dipdir == pytest.approx(180.0, abs=1e-6)


def test_select_radius_and_rate(tmp_path):
    src = source.uniform_rectangle(-117.6, 35.77, 7.5, 320, 90, 180, 50, 15, 7.1)
    c = src.centroid[0]
    x = np.array([c + [0, 50e3, 0], c + [0, 150e3, 0], c + [0, 60e3, 0]])
    r = receivers.ReceiverSet(x=x, n=np.zeros((3, 3)), s=np.zeros((3, 3)), strike=np.zeros(3), dip=np.zeros(3),
                              rake=np.zeros(3), area=np.ones(3), fault=np.array(["a", "b", "c"], dtype=object),
                              section=np.arange(3), slip_rate=np.array([2.0, 5.0, 0.5]))
    kept, d = receivers.select(r, src, radius_km=100.0, rate_min=1.0)
    assert list(kept.fault) == ["a"]
    kept, _ = receivers.select(r, src, radius_km=100.0, rate_min=0.0)
    assert list(kept.fault) == ["a", "c"]


def test_cfm_deeper_than_section_still_matches(tmp_path):
    rng = np.random.default_rng(5)
    x0, y0 = geo.lonlat_to_utm(-117.3, 35.2)
    v, t = _plane_mesh(x0, y0, 70.0, 60.0, 20e3, 20e3, 4, 4, rng)   # to 17.3 km depth
    p = tmp_path / "deep.ts"
    fx.write_tsurf(p, [("deep", v, t)])
    tl = np.array([[x0, y0], [x0 + 20e3 * np.sin(np.radians(70)), y0 + 20e3 * np.cos(np.radians(70))]])
    lo, la = geo.utm_to_lonlat(tl[:, 0], tl[:, 1])
    sp = tmp_path / "s.geojson"
    fx.write_sections(sp, [dict(id=9, name="shallow", lonlat=list(zip(lo, la)), dip=60.0, dipdir=160.0,
                                rake=0.0, up=0.0, low=8.0, rate=3.0)])
    r = receivers.tsurf_patches(receivers.read_tsurf(p), receivers.read_fault_geojson(sp), tol_km=1.0)
    assert (r.section == 9).all()
