"""Plan C1 gates on real input files (run on the Mac; the cloud proxy blocks
the data hosts). Reads, never writes outside --out.

  python -m coulomb.c1_check --event ci38457511 --out runs/c1 \
      [--param basic_inversion.param] [--fsp a.fsp b.fsp] \
      [--cfm cfm_dir_or_file.ts ...] [--sections fault_sections.geojson]

--event downloads the ComCat detail GeoJSON (and the FFM .param if listed)
into --out unless --event-file is given. Prints one table; exits 1 if a gate fails.
Gates (plan rev3, 9.2): FFM moment with the file's own rigidity within 5% of
the moment it reports (.fsp: layered rigidity vs header Mo; .param: sum of
listed mo vs the ComCat FFM moment) and, for .param, the implied rigidity
mo/(A D) of every patch within 10-80 GPa (the unit check: the moment sum alone
cannot see slip or area unit errors); slip jump test on every source patch (cutde); receiver
counts; dip from n vs the matched section's DipDeg (reported per object).
"""
import argparse
import glob
import json
import os
import sys
import urllib.request

import numpy as np

from coulomb import receivers, source

COMCAT = "https://earthquake.usgs.gov/fdsnws/event/1/query?eventid={}&format=geojson"


def _fetch(url, path):
    with urllib.request.urlopen(url, timeout=60) as r, open(path, "wb") as f:
        f.write(r.read())
    return path


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--event"); ap.add_argument("--event-file")
    ap.add_argument("--param"); ap.add_argument("--fsp", nargs="*", default=[])
    ap.add_argument("--cfm", nargs="*", default=[]); ap.add_argument("--sections")
    ap.add_argument("--tol-km", type=float, default=5.0)
    ap.add_argument("--radius-km", type=float, default=100.0)
    ap.add_argument("--rate-min", type=float, default=1.0)
    ap.add_argument("--cutde-sign", type=int, default=-1, help="measured by tests/test_source.py")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    fails = []
    rows = []

    ev = None
    if a.event_file or a.event:
        path = a.event_file or _fetch(COMCAT.format(a.event), os.path.join(a.out, f"{a.event}.geojson"))
        ev = source.read_comcat_event(path)
        rows.append(("event", f"{ev.event_id} M{ev.mag} ({ev.lon:.4f}, {ev.lat:.4f}, {ev.depth_km} km)"))
        rows.append(("moment tensor M0 (N m)", f"{ev.m0_nm}"))
        rows.append(("finite-fault product M0 (N m)", f"{ev.ffm_m0_nm}"))
        if not a.param and "basic_inversion.param" in ev.ffm_files:
            a.param = _fetch(ev.ffm_files["basic_inversion.param"], os.path.join(a.out, "basic_inversion.param"))

    sources = []
    if a.param:
        m = source.read_usgs_param(a.param)
        sources.append(("usgs param", m))
        listed = float(np.nansum(m.moment_listed))
        rows.append(("param: patches / segments", f"{m.n} / {len(set(m.segment))}"))
        rows.append(("param: ref point per segment", ",".join(s["ref_point"] for s in m.meta["segments"])))
        rows.append(("param: sum mo (N m)", f"{listed:.4e}"))
        ok, lo, hi = source.implied_rigidity_check(m)
        rows.append(("GATE param implied rigidity mo/(A D) in 10-80 GPa", f"{'pass' if ok else 'FAIL'}; "
                     f"min {lo / 1e9:.2f} max {hi / 1e9:.2f} GPa"))
        if not ok:
            fails.append("param units (implied rigidity)")
        if ev is not None and ev.ffm_m0_nm:
            r = listed / ev.ffm_m0_nm
            rows.append(("GATE param sum mo / FFM product M0", f"{r:.4f}"))
            if abs(r - 1) > 0.05:
                fails.append("param moment")
    for f in a.fsp:
        m = source.read_fsp(f)
        sources.append((os.path.basename(f), m))
        mo = m.meta["header"].get("MO")
        rows.append((f"fsp {os.path.basename(f)}: patches", f"{m.n}, ref " +
                     ",".join(s["ref_point"] for s in m.meta["segments"])))
        if mo and m.meta["layers"]:
            r = m.moment() / mo
            rows.append((f"GATE fsp {os.path.basename(f)}: layered sum mu A D / header Mo", f"{r:.4f}"))
            if abs(r - 1) > 0.05:
                fails.append(f"fsp moment {f}")
        else:
            rows.append((f"fsp {os.path.basename(f)}: moment gate", "not possible (no Mo or no layers)"))

    try:
        import cutde  # noqa: F401
        for name, m in sources:
            ok, ratios = source.jump_test(m, a.cutde_sign)
            live = m.slip > 0
            rows.append((f"GATE jump test {name}", f"{'pass' if ok else 'FAIL'}; ratio min {np.nanmin(ratios[live]):.4f} "
                         f"max {np.nanmax(ratios[live]):.4f}"))
            if not ok:
                fails.append(f"jump {name}")
    except ImportError:
        rows.append(("GATE jump test", "NOT RUN: cutde missing"))
        fails.append("jump test not run")

    if a.cfm and a.sections:
        files = []
        for c in a.cfm:
            files += sorted(glob.glob(os.path.join(c, "**", "*.ts"), recursive=True)) if os.path.isdir(c) else [c]
        objs = [o for f in files for o in receivers.read_tsurf(f)]
        secs = receivers.read_fault_geojson(a.sections)
        rows.append(("CFM files / objects / triangles", f"{len(files)} / {len(objs)} / {sum(len(o.tris) for o in objs)}"))
        rows.append(("sections", f"{len(secs)}"))
        r = receivers.tsurf_patches(objs, secs, tol_km=a.tol_km)
        rows.append(("receiver patches / matched to a section", f"{r.n_patches} / {int((r.section >= 0).sum())}"))
        if sources:
            kept, _ = receivers.select(r, sources[0][1], a.radius_km, a.rate_min)
            rows.append((f"selected (<= {a.radius_km} km, >= {a.rate_min} mm/yr)", f"{kept.n_patches} patches, "
                         f"{len(set(kept.fault))} objects"))
        # dip per object vs matched section (report, not a pass/fail: CFM and UCERF3 dips can differ)
        byname = {}
        sec_dip = {s.sid: s.dip for s in secs}
        for nm in sorted(set(r.fault)):
            k = (r.fault == nm) & (r.section >= 0)
            if not k.any():
                byname[nm] = None
                continue
            w = r.area[k]
            sid = int(np.bincount(r.section[k]).argmax())
            byname[nm] = (float(np.sum(w * r.dip[k]) / w.sum()), sec_dip[sid], sid, float(k.sum() / (r.fault == nm).sum()))
        with open(os.path.join(a.out, "cfm_dip_vs_sections.json"), "w") as f:
            json.dump(byname, f, indent=1)
        big = [nm for nm, v in byname.items() if v and abs(v[0] - v[1]) > 15]
        rows.append(("CFM objects with |mean dip - section dip| > 15 deg", f"{len(big)} (list in cfm_dip_vs_sections.json)"))

    w = max(len(k) for k, _ in rows)
    for k, v in rows:
        print(f"{k:<{w}}  {v}")
    print("RESULT:", "all gates pass" if not fails else "FAIL: " + "; ".join(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
