"""Plan C1 gates on real input files (run on the Mac; the cloud proxy blocks
the data hosts). Reads, never writes outside --out.

  python -m coulomb.c1_check --event ci41581136 --mechanisms --out runs/c1mb ...   (no FFM)
  python -m coulomb.c1_check --event ci38457511 --out runs/c1 \
      [--param basic_inversion.param] [--fsp a.fsp b.fsp] \
      [--cfm cfm_dir_or_file.ts ...] [--sections fault_sections.xml|.geojson] [--cfm-crs EPSG:26711]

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
    ap.add_argument("--cfm", nargs="*", default=[]); ap.add_argument("--sections", help=".xml (UCERF3) or .geojson")
    ap.add_argument("--cfm-crs", default="EPSG:26711", help="CFM horizontal CRS (CFM 7.0: UTM 11N NAD27); 'none' if already WGS84 UTM 11N")
    ap.add_argument("--tol-km", type=float, default=5.0)
    ap.add_argument("--radius-km", type=float, default=100.0)
    ap.add_argument("--rate-min", type=float, default=1.0)
    ap.add_argument("--mechanisms", action="store_true",
                    help="no finite-fault model: one uniform rectangle per nodal plane of every mechanism product")
    ap.add_argument("--plane", nargs="*", default=[], metavar="STRIKE/DIP/RAKE",
                    help="extra nodal planes for --mechanisms (e.g. a tensor whose planes ComCat does not list), "
                         "sized from the preferred tensor's moment")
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
        for m in ev.mechanisms:
            pl = "; ".join(f"{s:.0f}/{d:.0f}/{r:.0f}" for s, d, r in m["planes"]) or "no planes listed"
            rows.append((f"mechanism {m['source']} {m['product']} {m['type']}",
                         f"M0 {m['m0_nm']} depth {m['depth_km']} km; planes {pl}"))
        if not a.param and not a.mechanisms and "basic_inversion.param" in ev.ffm_files:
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
    if a.mechanisms:
        if ev is None:
            raise SystemExit("--mechanisms needs --event or --event-file")
        if a.plane:
            ev.mechanisms.append({"product": "user plane", "source": "cli", "type": "", "mw": None,
                                  "m0_nm": ev.m0_nm, "depth_km": None,
                                  "planes": [tuple(float(v) for v in p.split("/")) for p in a.plane]})
        ms = source.mechanism_sources(ev)
        if not ms:
            rows.append(("GATE mechanism sources", "FAIL: no nodal planes in any mechanism product"))
            fails.append("no mechanism planes")
        for label, m in ms:
            sources.append((label, m))
            rows.append((f"source {label}", f"L {m.meta['length_km']:.2f} km W {m.meta['width_km']:.2f} km "
                         f"slip {m.slip[0]:.3f} m top {-m.corners[0, :, 2].max() / 1e3:.2f} km"))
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
        crs = None if a.cfm_crs.lower() == "none" else a.cfm_crs
        objs = [o for f in files for o in receivers.read_tsurf(f, src_crs=crs)]
        secs = receivers.read_sections(a.sections)
        if crs is not None and objs:
            info = objs[0].header.get("_datum_transform", {})
            rows.append(("CFM datum transform", f"{info.get('src')} -> {info.get('dst')}: {info.get('description')} "
                         f"(stated accuracy {info.get('accuracy_m')} m; best available: {info.get('best_available')})"))
        rows.append(("CFM files / objects / triangles", f"{len(files)} / {len(objs)} / {sum(len(o.tris) for o in objs)}"))
        rows.append(("sections", f"{len(secs)}"))
        r = receivers.tsurf_patches(objs, secs, tol_km=a.tol_km)
        rows.append(("receiver patches / matched to a section", f"{r.n_patches} / {int((r.section >= 0).sum())}"))
        if sources:
            union = source.concat([m for _, m in sources])
            kept, _ = receivers.select(r, union, a.radius_km, a.rate_min)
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
