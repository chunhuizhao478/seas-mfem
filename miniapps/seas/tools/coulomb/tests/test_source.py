import numpy as np
import pytest

from coulomb import geo, source
from coulomb.tests import fixtures as fx


def test_worked_example_moment_and_slip():
    # plan eqs. (8)-(9)
    assert source.moment_from_mw(7.1) == pytest.approx(5.6234e19, rel=1e-4)
    m = source.uniform_rectangle(-117.6, 35.77, 7.5, 320, 90, 180, 50, 15, 7.1)
    assert m.slip[0] == pytest.approx(2.4993, rel=1e-4)
    assert m.moment() == pytest.approx(source.moment_from_mw(7.1), rel=1e-12)
    # top clipped to the surface: centred at 7.5 km, W = 15 km -> top at 0
    assert np.max(m.corners[0, :, 2]) == pytest.approx(0.0, abs=1e-6)
    assert np.min(m.corners[0, :, 2]) == pytest.approx(-15e3, abs=1e-6)


def test_uniform_rectangle_shifted_below_surface():
    m = source.uniform_rectangle(-117.6, 35.77, 2.0, 320, 60, 90, 20, 10, 6.5)
    assert np.max(m.corners[0, :, 2]) == pytest.approx(0.0, abs=1e-6)


def test_rect_corners_top_vs_center():
    a, d, n, s = geo.fault_vectors(30, 45, 0)
    c_top = source.rect_corners([0, 0, -1000], 30, 45, 2000, 1000, "top")
    c_ctr = source.rect_corners(np.array([0, 0, -1000]) + 500 * d, 30, 45, 2000, 1000, "center")
    assert np.allclose(c_top, c_ctr)
    with pytest.raises(ValueError):
        source.rect_corners([0, 0, 0], 30, 45, 1, 1, "corner")


def _two_segments(ref_point):
    rng = np.random.default_rng(1)
    s1 = dict(lon0=-117.80, lat0=35.95, top=0.5, strike=320.0, dip=80.0, rake=175.0, nx=6, nz=3,
              dx=3.0, dz=2.0, mu=3.0e10, ref_point=ref_point)
    s2 = dict(lon0=-117.55, lat0=35.70, top=1.0, strike=230.0, dip=85.0, rake=-10.0, nx=4, nz=3,
              dx=2.5, dz=2.0, mu=2.5e10, ref_point=ref_point)
    s1["slip_cm"] = rng.uniform(0, 400, 18); s2["slip_cm"] = rng.uniform(0, 200, 12)
    s1["slip_m"] = s1["slip_cm"] / 100; s2["slip_m"] = s2["slip_cm"] / 100
    s1["slip_cm"][3] = 0.0; s1["slip_m"][3] = 0.0
    return [s1, s2]


@pytest.mark.parametrize("ref_point", ["top", "center"])
def test_read_usgs_param(tmp_path, ref_point):
    segs = _two_segments(ref_point)
    p = tmp_path / "basic_inversion.param"
    fx.write_param(p, segs)
    m = source.read_usgs_param(p)
    assert m.n == 30 and list(np.bincount(m.segment)[1:]) == [18, 12]
    assert [s["ref_point"] for s in m.meta["segments"]] == [ref_point, ref_point]
    # geometry: segment top at the boundary depth, areas dx*dz, patches tile the plane
    seg1 = m.segment == 1
    assert np.max(m.corners[seg1][:, :, 2]) == pytest.approx(-500.0, abs=1e-3)
    assert np.allclose(m.area[seg1], 6e6, rtol=1e-6)
    c = m.corners[seg1]
    assert np.allclose(c[0, 1], c[1, 0], atol=1e-3)      # neighbour along strike shares the edge
    assert np.allclose(c[0, 3], c[6, 0], atol=1e-3)      # neighbour down dip shares the edge
    # units: slip cm -> m, moment dyne-cm -> N m; rigidity recovered from mo
    assert np.allclose(m.slip, np.concatenate([segs[0]["slip_m"], segs[1]["slip_m"]]), atol=1e-6)
    live = m.slip > 0
    assert np.allclose(m.mu[live], np.repeat([3.0e10, 2.5e10], [18, 12])[live], rtol=1e-5)
    assert np.isnan(m.mu[~live]).all()
    assert m.moment_listed.sum() == pytest.approx(np.nansum(m.mu * m.area * m.slip), rel=1e-5)


def test_param_bad_reference_point_raises(tmp_path):
    segs = _two_segments("top")
    for s in segs:
        s["top"] += 0  # boundary written at top; shift listed depths by a third of a patch
    p = tmp_path / "x.param"
    fx.write_param(p, segs)
    txt = p.read_text().splitlines()
    # move the first segment's boundary depths 0.3 patch heights down
    out = []
    for ln in txt:
        parts = ln.split()
        if len(parts) == 3 and not ln.startswith("#"):
            parts[2] = f"{float(parts[2]) + 0.6:.4f}"
            ln = "  ".join(parts)
        out.append(ln)
    p.write_text("\n".join(out) + "\n")
    with pytest.raises(ValueError, match="reference point"):
        source.read_usgs_param(p)
    m = source.read_usgs_param(p, ref_point="top")
    assert m.n == 30


@pytest.mark.parametrize("ref_point", ["top", "center"])
def test_read_fsp_layered_moment(tmp_path, ref_point):
    segs = _two_segments(ref_point)
    layers = [(0.0, 4.0, 2.3, 2.4), (2.0, 5.5, 3.2, 2.6), (4.0, 6.2, 3.6, 2.8)]
    # header moment computed with the layered rigidity at each patch centre
    tmp = tmp_path / "tmp.fsp"
    fx.write_fsp(tmp, segs, layers, mo_header=1.0)
    m0 = source.read_fsp(tmp)
    mu_ref = []
    for zc in -m0.centroid[:, 2] / 1e3:
        lay = [l for l in layers if l[0] <= zc][-1]
        mu_ref.append(lay[3] * 1e3 * (lay[2] * 1e3) ** 2)
    mu_ref = np.array(mu_ref)
    mo = float(np.sum(mu_ref * m0.area * m0.slip))
    p = tmp_path / "s.fsp"
    fx.write_fsp(p, segs, layers, mo_header=mo)
    m = source.read_fsp(p)
    assert m.n == 30 and [s["ref_point"] for s in m.meta["segments"]] == [ref_point, ref_point]
    assert np.allclose(m.mu, mu_ref)
    assert m.moment() == pytest.approx(m.meta["header"]["MO"], rel=1e-4)   # plan C1 moment gate form
    # a uniform 30 GPa would miss the gate (review question on C1)
    assert abs(np.sum(3e10 * m.area * m.slip) / m.meta["header"]["MO"] - 1) > 0.05
    assert np.allclose(m.rake, np.repeat([175.0, -10.0], [18, 12]))


def test_fsp_without_top_depth_needs_explicit_ref(tmp_path):
    segs = _two_segments("center")
    p = tmp_path / "n.fsp"
    fx.write_fsp(p, segs, [(0.0, 6, 3.5, 2.7)], 1e19, with_top=False)
    txt = p.read_text().replace("Htop = 0.0 km", "")
    p.write_text(txt)
    with pytest.raises(ValueError, match="top depth"):
        source.read_fsp(p)
    assert source.read_fsp(p, ref_point="center").n == 30


def test_read_comcat(tmp_path):
    p = tmp_path / "ev.geojson"
    fx.write_comcat(p)
    ev = source.read_comcat_event(p)
    assert ev.mag == 7.1 and ev.depth_km == 8.0 and len(ev.planes) == 2
    assert ev.planes[0] == (321.0, 81.0, -173.0) and ev.m0_nm == 5.4e19 and ev.ffm_m0_nm == 5.6e19
    assert "basic_inversion.param" in ev.ffm_files


def _jump_cases(tmp_path):
    yield source.uniform_rectangle(-117.6, 35.77, 7.5, 320, 90, 180, 50, 15, 7.1)
    yield source.uniform_rectangle(-117.6, 35.77, 10.0, 20, 50, 60, 30, 12, 6.8)
    yield source.uniform_rectangle(-117.6, 35.77, 10.0, 200, 30, -90, 30, 12, 6.8)
    yield source.uniform_rectangle(-117.6, 35.77, 10.0, 200, 0, 90, 30, 12, 6.8)    # horizontal (review minor 1)
    yield source.uniform_rectangle(-117.6, 35.77, 10.0, 200, 1, 90, 30, 12, 6.8)
    p = tmp_path / "j.param"
    fx.write_param(p, _two_segments("center"))
    yield source.read_usgs_param(p)


def test_jump_test_measures_cutde_sign(tmp_path):
    pytest.importorskip("cutde")
    for m in _jump_cases(tmp_path):
        ok_pos, r_pos = source.jump_test(m, +1)
        ok_neg, r_neg = source.jump_test(m, -1)
        live = m.slip > 0
        # exactly one sign reproduces the slip on every patch
        assert ok_neg and not ok_pos, (r_pos[live], r_neg[live])
        assert np.allclose(r_neg[live], 1.0, atol=0.02)


def test_param_unit_gate_catches_slip_in_metres(tmp_path):
    segs = _two_segments("center")
    p = tmp_path / "ok.param"
    fx.write_param(p, segs)
    ok, lo, hi = source.implied_rigidity_check(source.read_usgs_param(p))
    assert ok and lo == pytest.approx(2.5e10, rel=1e-4) and hi == pytest.approx(3.0e10, rel=1e-4)
    # same file with slip written in metres (mo unchanged): implied rigidity x100
    for s in segs:
        s["mu"] *= 100.0
        s["slip_cm"] = s["slip_cm"] / 100.0
    q = tmp_path / "bad.param"
    fx.write_param(q, segs)
    ok, lo, hi = source.implied_rigidity_check(source.read_usgs_param(q))
    assert not ok and lo > 1e12


def test_wells_coppersmith_m5():
    L, W = source.wells_coppersmith_size(5.0)
    assert L * W == pytest.approx(10 ** (-3.49 + 4.55), rel=1e-12)    # 11.48 km^2
    assert W == pytest.approx(10 ** 0.59, rel=1e-12) and L == pytest.approx(2.95, abs=0.01)


def test_mechanism_ensemble_without_ffm(tmp_path):
    p = tmp_path / "mb.geojson"
    fx.write_comcat_no_ffm(p)
    ev = source.read_comcat_event(p)
    assert ev.ffm_files == {} and len(ev.mechanisms) == 4
    assert ev.mechanisms[0]["planes"] == [] and ev.planes[0] == (106.2, 48.07, 78.4)
    assert ev.m0_nm == 3.724e16                       # preferred (first) tensor's moment
    ms = source.mechanism_sources(ev)
    assert len(ms) == 6                               # 2 USGS tensors + 1 first motion, 2 planes each
    for label, m in ms:
        mech = m.meta["mechanism"]
        mw = (np.log10(mech["m0_nm"]) - 9.1) / 1.5 if mech["m0_nm"] else ev.mag
        assert m.moment() == pytest.approx(source.moment_from_mw(mw), rel=1e-12)
        # centred on the hypocentre (12.82 km), well below the surface
        assert -m.centroid[0, 2] / 1e3 == pytest.approx(12.82, abs=1e-6)
        assert m.meta["length_km"] * m.meta["width_km"] == pytest.approx(10 ** (-3.49 + 0.91 * mw), rel=1e-12)
    # first-motion product has no moment: sized from the event magnitude
    fmv = [m for _, m in ms if m.meta["mechanism"]["product"] == "focal-mechanism"]
    assert len(fmv) == 2 and fmv[0].meta["width_km"] == pytest.approx(10 ** (-1.01 + 0.32 * 5.01))


def test_mechanism_sources_pass_jump_test(tmp_path):
    pytest.importorskip("cutde")
    p = tmp_path / "mb.geojson"
    fx.write_comcat_no_ffm(p)
    for label, m in source.mechanism_sources(source.read_comcat_event(p)):
        ok, r = source.jump_test(m, -1)
        assert ok, (label, r)


def test_c1_check_mechanisms_with_extra_planes(tmp_path, capsys):
    pytest.importorskip("cutde")
    from coulomb import c1_check
    p = tmp_path / "mb.geojson"
    fx.write_comcat_no_ffm(p)
    rc = c1_check.main(["--event-file", str(p), "--mechanisms", "--plane", "95/46/62", "313/51/116",
                        "--out", str(tmp_path / "o")])
    out = capsys.readouterr().out
    assert rc == 0 and out.count("GATE jump test") == 8 and "(313/51/116)" in out
