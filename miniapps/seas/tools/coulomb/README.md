# Coulomb stress change tool (C1: readers)

Plan: `/mnt/project-files/coulomb-stress/coulomb-stress-plan-rev3.pdf` (Steps 1-3, step C1).
Python 3.9+, NumPy. Optional: `cutde` (slip jump test), `pyproj` (UTM cross-check test), `pytest`.

Frame everywhere: UTM zone 11N (WGS84) metres, x east, y north, z up (z = -depth).
Fault vectors follow plan eqs. (1)-(4): strike a, down-dip d, normal n into the hanging wall,
slip s of the hanging wall relative to the footwall.

## Modules

| File | Plan step | What it does |
|---|---|---|
| `geo.py` | 2.1 | UTM 11N forward/inverse (Krueger series, < 1 mm vs pyproj); `fault_vectors` (eqs. 1-4); `strike_dip_from_normal` |
| `source.py` | Steps 1-2 | `read_comcat_event` (ComCat detail GeoJSON); `uniform_rectangle` (eqs. 8-10, no FFM); `read_usgs_param` (NEIC `basic_inversion.param`); `read_fsp` (SRCMOD); `SourceModel.triangles()` (T1 = P1P2P3, T2 = P1P3P4) and `slip_vectors()` (eq. 11); `moment()` with each patch's own rigidity; `jump_test` (5.2 sign check) |
| `receivers.py` | Step 3 | `read_tsurf` (CFM GoCAD .ts, optional datum conversion `src_crs`); `read_fault_sections_xml` (UCERF3 `fault_sections.xml`) and `read_sections` (.xml or .geojson); `read_fault_geojson` (OpenSHA section GeoJSON, e.g. UCERF3/NSHM23); `tsurf_patches` (one patch per CFM triangle, rake from the nearest section surface); `section_patches` (planar rectangles); `select` (radius and slip-rate rule) |
| `c1_check.py` | C1 gates | runs the gates on real files and prints one table; `--mechanisms` (no finite-fault model) builds one Wells & Coppersmith (1994) rectangle per nodal plane of every ComCat mechanism product, plus `--plane s/d/r` extras |

## Format facts and the real-file check

The cloud container cannot reach USGS, Zenodo or SRCMOD (proxy 403, 29 Nov 2026). The readers follow
the layouts in their docstrings and are tested on synthetic files written by `tests/fixtures.py`.
The real-file check is `c1_check.py` on the Mac. It passed every gate at a7b91696 on 29 Nov 2026 for
Ridgecrest (ci38457511, USGS .param and .fsp) and Manhattan Beach (ci41581136, 8 mechanism planes),
with CFM 7.0 and UCERF3 FM3.1 fault_sections.xml (record:
`/mnt/project-files/coulomb-stress/c1-review/c1-mac-gates-2026-11-29.md`; docs:
`miniapps/seas/docs/features/coulomb-stress/`). The points below are how each format fact is checked:

- **Subfault reference point** (centre or top centre) in `.param` and `.fsp`: detected per segment from the
  segment's top depth; if it cannot be detected the reader stops and asks for `ref_point=`.
- **Units** (`.param`: depth km, slip cm, mo dyne-cm; `.fsp`: Z km, SLIP m, layers km, km/s, g/cm^3):
  `.fsp`: layered rigidity x area x slip within 5% of the header Mo. `.param`: the moment sum equals the listed
  mo by construction, so it cannot see a slip or area unit error; the unit gate is the implied rigidity
  mo/(A D) of every patch within 10-80 GPa (`implied_rigidity_check`), plus the sum of mo within 5% of the
  ComCat finite-fault moment.
- **CFM datum and z sign**: `ZPOSITIVE Depth` flips z. CFM 7.0 is UTM 11N on NAD27 (EPSG:26711, CFM 7.0 README);
  `read_tsurf(..., src_crs="EPSG:26711")` (the `c1_check.py` default) converts it to WGS84 UTM 11N with the best
  pyproj transformation available for the data's lon/lat box and records which one. Measured on the Mac (PROJ 9.8.1,
  no grids): 212.5 m shift near Ridgecrest; accuracy 7 m ("NAD27 to WGS 84 (6)", USA CONUS west), 2-3 m with the
  NOAA/NRC grids (not installed).
- **UCERF3 fault sections**: Zenodo 5519802 ships `fault_sections.xml` (old OpenSHA format, 2606 sections in FM3.1),
  not GeoJSON; `read_sections` reads either. Receiver geometry uses the geometric `aveUpperDepth`/`aveLowerDepth`,
  not UCERF3's aseismicity-reduced upper depth: Coulomb stress is resolved on the whole fault surface.
- **cutde slip sign**: measured, not assumed. `tests/test_source.py::test_jump_test_measures_cutde_sign`
  shows that with the Nikkhoo-Walter triangle frame (`cutde_slip_components`, same horizontal-triangle rule
  as cutde) only sign = -1 reproduces the slip (ratio 1 +- 0.02) on vertical, dipping, oblique and horizontal sources; `c1_check.py` re-runs it on every
  real source patch.

## Run

```
cd miniapps/seas/tools
python -m pytest -q coulomb/tests            # unit tests (cloud or Mac)
python -m coulomb.c1_check --event ci38457511 --out <results dir> \
    --cfm <CFM 7.0 .ts dir> --sections <fault_sections.xml>   # Mac, real files
```
