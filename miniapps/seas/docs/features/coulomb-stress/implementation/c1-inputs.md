---
title: "C1 inputs (event, source, receivers): implementation"
feature: coulomb-stress
kind: implementation
branch: coulomb-stress
doc_revision: 1
updated: 2026-12-02
---

# C1 inputs (event, source, receivers): implementation

Part of the [Coulomb stress feature](../README.md). Theory (T1 to T6, cited below as "theory T…"): [theory doc](../theory/c1-inputs.md). Decisions behind it: [decisions.md](../decisions.md) (entries D-01 to D-10).

**Code:** branch `coulomb-stress`, Python package `miniapps/seas/tools/coulomb/`. Code links are relative, so on GitHub they open the code of the same commit as this doc. Written against `a7b91696`.

**What this part does:** it reads an earthquake and the faults around it into one frame, UTM 11N on WGS84 with $z$ up, so that part C2 can compute stress changes. The source comes from a finite-fault model when one exists. Otherwise it is one uniform rectangle per nodal plane of every moment-tensor and focal-mechanism solution. Receivers are SCEC CFM 7.0 triangles, each with the rake and slip rate of the nearest UCERF3 section. `c1_check.py` runs the input gates on real files and prints one table.

---

## 1. Workflow

![C1 data flow: inputs, source, receivers, gates](../figures/fig1_c1_workflow.png)

1. **Event.** `read_comcat_event` reads the ComCat detail GeoJSON. It keeps the origin, every moment-tensor and focal-mechanism product (3.4) and the finite-fault product, if there is one.
2. **Source.** There are two cases:
   - **With an FFM:** `read_usgs_param` or `read_fsp` turns each subfault row into a rectangle (3.7 to 3.9; theory T2).
   - **Without one:** `mechanism_sources` makes one Wells & Coppersmith rectangle per nodal plane, centred on the hypocentre (3.10 to 3.12; theory T3). `--plane` adds planes that ComCat lacks.
3. **Source gates.**
   - Moment: the `.fsp` layered moment, or the `.param` sum against the ComCat FFM moment, must agree within 5 %. For `.param`, the implied rigidity of every patch must also lie in 10 to 80 GPa (3.13).
   - Slip sign: the jump test runs on every source patch (3.15; theory T6).
4. **Receivers.** `read_tsurf` reads the CFM `.ts` files and converts NAD27 to WGS84 (3.16, 3.3; theory T5). `read_sections` reads the UCERF3 sections (3.17). `tsurf_patches` makes one patch per triangle, orients it and takes the rake from the nearest section surface (3.18 to 3.20; theory T4).
5. **Selection.** `select` keeps patches within `--radius-km` of any source point and on sections slipping at least `--rate-min` (3.21; theory T4.4). With an ensemble, the source points are the union of all members.
6. **Report.** One row per quantity and gate. Per CFM object, it also writes the dip against the matched section dip (`cfm_dip_vs_sections.json`). It ends `RESULT: all gates pass` (exit 0), or with `FAIL:` and the failed gates (exit 1).

## 2. Command-line keys (`python -m coulomb.c1_check`)

This part has no deck. Its keys are the command-line options of `c1_check.py`, defined in [`main` · `c1_check.py:38`](../../../../tools/coulomb/c1_check.py#L38).

| Key | Default | Meaning |
|---|---|---|
| `--event ID` / `--event-file F` | none | ComCat event id (downloaded into `--out`) or a saved detail GeoJSON |
| `--param F` | FFM `.param` if ComCat lists one | USGS NEIC `basic_inversion.param` |
| `--fsp F …` | none | SRCMOD `.fsp` files |
| `--mechanisms` | off | no FFM: one rectangle per nodal plane of every mechanism product (theory T3) |
| `--plane S/D/R …` | none | extra planes for `--mechanisms`, sized from the preferred tensor's moment. **All planes go after one flag**: repeating the flag keeps only the last one (open point 5) |
| `--cfm DIR/F …` | none | CFM `.ts` files, or folders searched recursively |
| `--cfm-crs` | `EPSG:26711` | CFM horizontal CRS; `none` if already WGS84 UTM 11N |
| `--sections F` | none | UCERF3 `fault_sections.xml` or OpenSHA `.geojson` |
| `--tol-km` | `5.0` | largest 3-D distance for the rake match (theory T4.3) |
| `--radius-km` | `100.0` | selection radius (theory T4.4); the approved rule is 100 km (D-01); the Manhattan Beach run used 50 km (D-10, open) |
| `--rate-min` | `1.0` | minimum section slip rate, mm/yr |
| `--cutde-sign` | `-1` | kernel slip sign $\sigma$, as measured (theory T6.2, D-03) |
| `--out DIR` | required | downloads, `cfm_dip_vs_sections.json` |

## 3. Functions

Each entry: what it does, inputs and outputs, pseudocode, link, and the theory it implements. Order follows the workflow, starting with the geometry helpers.

### 3.1 `lonlat_to_utm`, `utm_to_lonlat`

[`lonlat_to_utm` · `geo.py:41`](../../../../tools/coulomb/geo.py#L41), [`utm_to_lonlat` · `geo.py:57`](../../../../tools/coulomb/geo.py#L57)

- WGS84 longitude and latitude ↔ UTM easting and northing in the northern hemisphere.
- **In:** degrees (or metres), zone (default 11). **Out:** metres (or degrees), arrays.
- Implements theory T1.1: the Krüger series to $n^4$, with the coefficients set up once in `_series`.

```text
t   = sinh(atanh(sin φ) − c·atanh(c·sin φ));  ξ' = atan2(t, cos Δλ);  η' = atanh(sin Δλ / √(1+t²))
E   = η' + Σ_j α_j cos 2jξ' sinh 2jη';   N = ξ' + Σ_j α_j sin 2jξ' cosh 2jη'
x   = 500 km + k0·A·E;   y = k0·A·N
```

### 3.2 `fault_vectors`, `strike_dip_from_normal`

[`fault_vectors` · `geo.py:73`](../../../../tools/coulomb/geo.py#L73), [`strike_dip_from_normal` · `geo.py:88`](../../../../tools/coulomb/geo.py#L88)

- `fault_vectors`: from strike, dip and rake to the unit vectors $a, d, n, s$. `strike_dip_from_normal` is the inverse, from a normal into the hanging wall.
- **In:** degrees (scalars or arrays). **Out:** arrays `(..., 3)`; or strike in $[0, 360)$ and dip in $[0, 90]$.
- Implements theory (T1.1) to (T1.4).

```text
a = (sin φ, cos φ, 0);  d = (cos φ cos δ, −sin φ cos δ, −sin δ)
n = (cos φ sin δ, −sin φ sin δ, cos δ);  s = cos λ a − sin λ d
inverse: δ = acos(n_z);  φ = atan2(−n_y, n_x) mod 360
```

### 3.3 `datum_to_wgs84_utm`

[`datum_to_wgs84_utm` · `geo.py:104`](../../../../tools/coulomb/geo.py#L104)

- Converts projected coordinates in another CRS (CFM: EPSG:26711) to WGS84 UTM, using the best transformation PROJ offers for the data's area.
- **In:** `x, y` (m), `src_crs`, zone. **Out:** `x, y` (m), plus an `info` dict: operation name, stated accuracy, `best_available`, area of interest.
- Implements theory T5.

```text
lon, lat = src → its geographic CRS (x, y)
aoi      = (min lon, min lat, max lon, max lat)
group    = TransformerGroup(src, EPSG:326zz, area_of_interest = aoi)
if group empty: raise
x', y'   = group[0].transform(x, y);  record description, accuracy, best_available
```

### 3.4 `read_comcat_event`

[`read_comcat_event` · `source.py:50`](../../../../tools/coulomb/source.py#L50)

- Reads a ComCat event detail GeoJSON into an `Event`.
- **In:** a path or a parsed dict. **Out:** an `Event` with:
  - the origin (lon, lat, depth km, magnitude);
  - `mechanisms`: one dict per moment-tensor or focal-mechanism product, with source, type, Mw, M0, depth and the planes it lists;
  - `planes`: the first moment tensor that lists planes;
  - `m0_nm`: the first tensor's moment;
  - `ffm_m0_nm` and `ffm_files`: from the finite-fault product.

```text
origin ← products.origin[0]
for type in (moment-tensor, focal-mechanism): for product: collect planes 1 and 2 if all three angles present
planes ← first moment tensor with planes;  m0_nm ← first moment tensor's scalar-moment
finite-fault[0] → ffm_m0_nm, file URLs
```

### 3.5 `SourceModel` (`triangles`, `slip_vectors`, `moment`)

[`SourceModel` · `source.py:91`](../../../../tools/coulomb/source.py#L91), [`triangles` · `source.py:121`](../../../../tools/coulomb/source.py#L121), [`moment` · `source.py:130`](../../../../tools/coulomb/source.py#L130)

- Holds rectangles: corners `(Np, 4, 3)`, strike, dip, rake, slip $D$ (m), rigidity $\mu$ (Pa), segment, listed moments and metadata.
- `triangles` returns `(2Np, 3, 3)` triangles with their slip vectors $\Delta u = D s$. `moment` returns $\sum \mu A D$.
- Implements theory (T2.2), (T2.3) and (T2.4).

```text
T1 = (P1, P2, P3);  T2 = (P1, P3, P4);  Δu_k = D_k s_k (same for both triangles)
moment = Σ μ_k |(P2−P1)×(P4−P1)| D_k
```

### 3.6 `rect_corners`, `detect_ref_point`

[`rect_corners` · `source.py:135`](../../../../tools/coulomb/source.py#L135), [`detect_ref_point` · `source.py:154`](../../../../tools/coulomb/source.py#L154)

- `rect_corners` builds the corners from a reference point that is either the top centre or the centre. `detect_ref_point` decides which of the two a file lists. It raises an error if neither fits; it never guesses.
- **In:** reference points (m), strike, dip, $\Delta x$, $\Delta z$ (m), `ref_point`; or listed depths, the top depth, $\Delta z$ and dip. **Out:** `(N, 4, 3)`; or `"top"` / `"center"`.
- Implements theory (T2.1) and T2.2.

```text
c0 = ref (top) or ref − Δz/2 d (center)
P1 = c0 − Δx/2 a;  P2 = c0 + Δx/2 a;  P3 = P2 + Δz d;  P4 = P1 + Δz d
detect: h_min ≈ h_top (±¼ Δz sin δ) → top;  h_min ≈ h_top + ½ Δz sin δ → center;  else raise
```

### 3.7 `read_usgs_param`

[`read_usgs_param` · `source.py:224`](../../../../tools/coulomb/source.py#L224)

- Reads the USGS NEIC `basic_inversion.param`: per segment, a header with `nx, Δx, ny, Δy`, the boundary corners, then subfault rows.
- **In:** path, `ref_point` (default `"auto"`). **Out:** a `SourceModel` with `moment_listed` and the implied $\mu_k = m_k/(A_k D_k)$.
- Units: depth in km, slip in cm, `mo` in dyne-cm, checked by the implied-rigidity gate (3.13).
- Implements theory T2.1, T2.2 and T2.5.

```text
for each '#Fault_segment' block: parse nx, Δx, ny, Δy; boundary depths → top; rows (nx·ny, else raise)
ref_point ← detect_ref_point(depths, top, Δy, median dip) if auto
corners ← rect_corners(UTM(lon, lat), −depth, strike, dip, Δx, Δy)
slip = cm/100;  mo = dyne-cm·1e-7;  μ = mo/(A slip)
```

### 3.8 `read_fsp`

[`read_fsp` · `source.py:295`](../../../../tools/coulomb/source.py#L295)

- Reads an SRCMOD `.fsp` file: `KEY = value` header pairs, an optional velocity–density block, optional `SEGMENT` blocks, and rows under a LAT/LON column header.
- **In:** path, `ref_point`. **Out:** a `SourceModel` with $\mu = \rho V_s^2$ of the layer that holds each patch centre, plus the header in `meta`.
- Implements theory T2.1, T2.2 and T2.5 (layered moment).

```text
parse header KV, layers [depth, Vp, Vs, ρ], segment params, rows
per segment: strike/dip/rake (column or header), Δx, Δz; ref_point from Z2top/Htop (auto)
corners ← rect_corners(...);  μ_k ← ρ Vs² of layer at patch-centre depth
```

### 3.9 `concat`

[`concat` · `source.py:410`](../../../../tools/coulomb/source.py#L410)

- Joins `SourceModel`s: segments into one model, or all ensemble members into the union that `select` uses.
- **In:** a list of models. **Out:** one model. `moment_listed` is kept only when every part has it.

### 3.10 `moment_from_mw`

[`moment_from_mw` · `source.py:25`](../../../../tools/coulomb/source.py#L25)

- $M_0 = 10^{1.5 M_w + 9.1}$ N m. Implements theory (T3.1).

### 3.11 `wells_coppersmith_size`

[`wells_coppersmith_size` · `source.py:168`](../../../../tools/coulomb/source.py#L168)

- Rupture length and width (km) from $M_w$, using the Wells & Coppersmith (1994) regressions for all slip types. Implements theory (T3.2).

```text
R_A = 10^(−3.49 + 0.91 Mw);  W = 10^(−1.01 + 0.32 Mw);  L = R_A / W
```

### 3.12 `mechanism_sources`, `uniform_rectangle`

[`mechanism_sources` · `source.py:177`](../../../../tools/coulomb/source.py#L177), [`uniform_rectangle` · `source.py:199`](../../../../tools/coulomb/source.py#L199)

- `mechanism_sources` makes one uniform rectangle per nodal plane of every mechanism product. `uniform_rectangle` builds one rectangle centred on the hypocentre, moved below the surface if needed.
- **In:** an `Event` and $\mu$ (default 30 GPa). **Out:** a list of `(label, SourceModel)`. Each model's `meta` holds the mechanism, the plane number, $L$ and $W$.
- Implements theory (T3.1) to (T3.4) and the ensemble of T3.5.

```text
for product m in ev.mechanisms:
    Mw = from m.M0 (T3.1)  else m.Mw  else ev.mag
    L, W = WC94(Mw)
    for plane (φ, δ, λ) in m.planes:
        c  = (UTM(ev.lon, ev.lat), −ev.depth)            # hypocentre, 12.82 km for ci41581136 (D-08)
        c0 = c − W/2 d;  if c0_z > 0: c0 −= (c0_z / d_z) d
        corners = rect_corners(c0, φ, δ, L, W, "top");  D = M0 / (μ L W)
```

In `c1_check`, each `--plane` value is added as one extra product, labelled `cli user plane`, with `m0_nm` set to the event's first-tensor moment ([`main` · `c1_check.py:38`](../../../../tools/coulomb/c1_check.py#L38)).

### 3.13 `implied_rigidity_check`

[`implied_rigidity_check` · `source.py:398`](../../../../tools/coulomb/source.py#L398)

- The unit gate for files that list per-patch moments. Every slipping patch must have $10 \le \mu_k \le 80$ GPa.
- **In:** a `SourceModel`. **Out:** `(ok, min μ, max μ)`. `ok` is False if any $\mu_k$ is NaN.
- Implements theory T2.5, the first bullet.

### 3.14 `cutde_slip_components`

[`cutde_slip_components` · `source.py:421`](../../../../tools/coulomb/source.py#L421)

- Converts each ENU slip vector to cutde's per-triangle (strike-slip, dip-slip, opening) components, times the measured sign $\sigma$.
- **In:** triangles `(Nt, 3, 3)`, $\Delta u$ `(Nt, 3)`, $\sigma$. **Out:** `(Nt, 3)`.
- Implements theory T6.2.

```text
n' = unit((V2−V1)×(V3−V1));  t's = unit(e_z × n')  or (0, n'_z, 0) if n' vertical;  t'd = n' × t's
return σ (Δu·t's, Δu·t'd, Δu·n')
```

### 3.15 `jump_test`

[`jump_test` · `source.py:441`](../../../../tools/coulomb/source.py#L441)

- The sign check of theory (T6.2) on every slipping patch. It evaluates the displacement 1 m on either side of the centroid of $T_1$.
- **In:** a `SourceModel`, $\sigma$, $\nu = 0.25$, $\varepsilon = 1$ m, `rtol = 0.02`. **Out:** `(ok, ratios)`.
- Needs cutde. It makes one `disp_matrix` call per patch, so memory stays small.

```text
for live patch k: c = centroid(T1_k);  obs = c ± ε n_k (z ≤ −1 mm)
    u = disp_matrix(obs, {T1_k, T2_k}, ν) · components
    r_k = (u+ − u−)·s_k / D_k
ok = all |r_k − 1| < rtol
```

### 3.16 `read_tsurf`

[`read_tsurf` · `receivers.py:26`](../../../../tools/coulomb/receivers.py#L26)

- Reads every GoCAD TSurf object in a file. It handles `VRTX`/`PVRTX`, `ATOM`/`PATOM`, several `TFACE` blocks, `HEADER{}` and `ZPOSITIVE Depth` (which flips $z$).
- **In:** path, `src_crs`, zone. **Out:** a list of `TSurf` (name, vertices in m, triangle indices, header). With `src_crs` set, the vertices are converted (3.3) and `header["_datum_transform"]` records the operation.
- Implements theory T5.

### 3.17 `read_fault_sections_xml`, `read_fault_geojson`, `read_sections`

[`read_fault_sections_xml` · `receivers.py:142`](../../../../tools/coulomb/receivers.py#L142), [`read_fault_geojson` · `receivers.py:110`](../../../../tools/coulomb/receivers.py#L110), [`read_sections` · `receivers.py:174`](../../../../tools/coulomb/receivers.py#L174)

- These read fault sections from the UCERF3 `fault_sections.xml` (2606 sections in FM3.1) or from OpenSHA GeoJSON. `read_sections` picks the reader by file extension.
- **In:** path, zone. **Out:** a list of `Section`: id, name, dip, dip direction, rake, upper and lower depth (km), slip rate (mm/yr), trace in UTM, trace depths.
- In GeoJSON, a missing `DipDir` defaults to the trace strike + 90°.

### 3.18 `match_sections` (with `_point_section_dist`)

[`match_sections` · `receivers.py:229`](../../../../tools/coulomb/receivers.py#L229), [`_point_section_dist` · `receivers.py:203`](../../../../tools/coulomb/receivers.py#L203)

- For each point, finds the nearest section surface: each trace piece swept down dip with no lower limit. Points farther than `tol_m` get index −1.
- **In:** points `(N, 3)`, sections, `tol_m`. **Out:** `(index, distance)`.
- Implements theory T4.3.

```text
for section, for trace piece (p0, p1): e = unit(p1−p0);  d2 = unit(d_s − (d_s·e)e)
    u = clip((x−p0)·e, 0, L);  v = max((x−p0)·d2, 0);  dist = |x − (p0 + u e + v d2)|
keep the minimum over pieces and sections;  index = −1 where min > tol
```

### 3.19 `orient_normals`

[`orient_normals` · `receivers.py:243`](../../../../tools/coulomb/receivers.py#L243)

- Flips each normal so that it points into the hanging wall: by the dip direction where $|n_h| \ge 0.1$, otherwise by $n_z \ge 0$.
- Implements theory T4.2.

### 3.20 `tsurf_patches`

[`tsurf_patches` · `receivers.py:256`](../../../../tools/coulomb/receivers.py#L256)

- Makes one receiver patch per non-degenerate CFM triangle.
- **In:** `TSurf` objects, sections, `tol_km`. **Out:** a `ReceiverSet` with centroid, oriented $n$, $s$, strike, dip, rake, area, fault name, section id and slip rate. Unmatched patches keep rake NaN, $s$ NaN and section −1.
- Implements theory T4.1 to T4.3.

```text
x = centroid;  c = (V2−V1)×(V3−V1);  A = |c|/2;  n = c/(2A)   (drop A = 0)
idx = match_sections(x, sections, tol)
n = orient_normals(n, dipdir[idx]);  φ, δ = strike_dip_from_normal(n);  s = fault_vectors(φ, δ, rake[idx]).s
```

`section_patches` ([`section_patches` · `receivers.py:283`](../../../../tools/coulomb/receivers.py#L283)) is the receiver geometry for sections alone: planar rectangles of about 2 km. It is not used by `c1_check`.

### 3.21 `select`

[`select` · `receivers.py:319`](../../../../tools/coulomb/receivers.py#L319)

- Keeps receivers within `radius_km` of any source corner or centroid, on sections slipping at least `rate_min`. Patches with no slip rate are dropped unless `rate_min` ≤ 0.
- **In:** a `ReceiverSet`, a `SourceModel` (the union for an ensemble), radius and rate. **Out:** the subset and the distances.
- Implements theory T4.4.

## 4. Tests and what they showed

Unit tests are in `miniapps/seas/tools/coulomb/tests/` and run on synthetic files written by `fixtures.py`. 29 pass at `a7b91696`, in the cloud and on the Mac. The real-file gates are from `c1_check` on the Mac at `a7b91696` (11-29). The full stdout tables, commands and file hashes are recorded in `/mnt/project-files/coulomb-stress/c1-review/c1-mac-gates-2026-11-29.md`; the outputs stay on the Mac.

| Test | What | Result | Source |
|---|---|---|---|
| `test_utm_matches_pyproj` | UTM vs pyproj over southern California | < 1 mm | [`test_utm_matches_pyproj` · `test_geo.py:7`](../../../../tools/coulomb/tests/test_geo.py#L7) |
| `test_plan_eq_examples`, `test_vectors_orthonormal_and_inverse` | (T1.1) to (T1.4) on the plan examples and 500 random angles | pass | [`test_plan_eq_examples` · `test_geo.py:22`](../../../../tools/coulomb/tests/test_geo.py#L22) |
| `test_jump_test_measures_cutde_sign` | only $\sigma = -1$ reproduces the slip, on vertical, dipping, oblique and horizontal sources | ratio within 0.02 of 1 | [`test_jump_test_measures_cutde_sign` · `test_source.py:146`](../../../../tools/coulomb/tests/test_source.py#L146) |
| `test_param_unit_gate_catches_slip_in_metres` | slip written in m instead of cm fails the rigidity gate | min μ > 1e12 Pa → FAIL | [`test_param_unit_gate_catches_slip_in_metres` · `test_source.py:157`](../../../../tools/coulomb/tests/test_source.py#L157) |
| `test_wells_coppersmith_m5` | (T3.2) at $M_w$ 5 | 11.48 km², W 3.89 km, L 2.95 km | [`test_wells_coppersmith_m5` · `test_source.py:173`](../../../../tools/coulomb/tests/test_source.py#L173) |
| `test_mechanism_ensemble_without_ffm` | 6 rectangles from 3 products, moment from each product, centred at 12.82 km | pass | [`test_mechanism_ensemble_without_ffm` · `test_source.py:179`](../../../../tools/coulomb/tests/test_source.py#L179) |
| `test_cfm_deeper_than_section_still_matches` | rake match below the section's lower depth (theory T4.3) | pass | [`test_cfm_deeper_than_section_still_matches` · `test_receivers.py:102`](../../../../tools/coulomb/tests/test_receivers.py#L102) |
| `test_ucerf3_xml_matches_geojson` | XML and GeoJSON readers give the same sections | pass | [`test_ucerf3_xml_matches_geojson` · `test_receivers.py:117`](../../../../tools/coulomb/tests/test_receivers.py#L117) |
| `test_tsurf_nad27_to_wgs84` | NAD27 shift vs the Mac measurement (−79.482, +197.078 m) | within 0.5 m | [`test_tsurf_nad27_to_wgs84` · `test_receivers.py:139`](../../../../tools/coulomb/tests/test_receivers.py#L139) |
| C1 Ridgecrest ci38457511 | `.param` implied μ 23.47–37.58 GPa; sum mo / FFM M0 1.0000; `.fsp` layered / header 1.0462; jump 0.9991–0.9994; 556 CFM objects, 436723 triangles, 378479 matched; 3909 patches on 30 objects within 100 km | all gates pass | run record `c1-mac-gates-2026-11-29.md` (`a7b91696`, `.fsp` sha256 aa9fb014…) |
| C1 Manhattan Beach ci41581136 | 8 rectangles (USGS Mww, Mwr, CI first motion, CI TMTS planes), L 2.62–3.35 km, slip 0.103–0.131 m, top 10.98–11.51 km; jump 0.9991–0.9993; 34377 patches on 51 objects within 50 km | all gates pass | run record `c1-mac-gates-2026-11-29.md` (`a7b91696`) |

## 5. Open points

1. **Datum accuracy.** The Mac has no NADCON grid (`us_noaa_conus.tif`), so PROJ used the 7 m operation (`best available: False`). Installing the grid would bring it to 2–3 m. That is not needed at the current patch sizes; to be decided before any sub-km receiver work.
2. **CFM vs UCERF3 dip.** 153 of 556 CFM objects differ by more than 15° from the dip of their matched section (`cfm_dip_vs_sections.json`). Only the rake, dip direction and slip rate come from the section, so the receiver geometry is the CFM's own. A large dip mismatch can, however, point to a wrong section match. To be looked at per fault for the receivers that C2 reports.
3. **Ensemble weights (D-09).** The three moment tensors are the main result, and the CI first-motion solution is a sensitivity case. The weights themselves are to be proposed in C2.
4. **Rigidity of mechanism sources.** $\mu = 30$ GPa sets $D$ by (T3.3) but not the moment. Its effect on the stress change is part of C2.
5. **`--plane` repeats.** `nargs="*"` with no append means that a repeated `--plane` flag keeps only its last values. The Mac run passed both planes after one flag. A fix (append, flatten) goes with the next code commit.
6. **Manhattan Beach radius (D-10).** The C1 run used 50 km against the approved 100 km. Andy to choose before C2.

## 6. Where it lives

- Code: `miniapps/seas/tools/coulomb/` (`geo.py`, `source.py`, `receivers.py`, `c1_check.py`, `tests/`, `README.md`).
- Commits: C1 readers `2a4c4539` (11-28), C1b XML sections, NAD27 datum and mechanism sources `a7b91696` (11-29).
- Reviews: `/mnt/project-files/reviews/coulomb-c1-readers-review-2026-11-28.md`, `/mnt/project-files/reviews/coulomb-c1b-sections-xml-datum-review-2026-11-29.md`.
- Plan: `/mnt/project-files/coulomb-stress/coulomb-stress-plan-rev4.pdf` (steps 1–3, step plan C1).
- Mac run outputs: `/Users/chunhuizhao/projects/seas-mfem-coulomb-stress-runs/c1/` (`ridgecrest/`, `manhattan-beach/` with `aftershocks.csv`, 125 events, sha256 7974a60f…).
