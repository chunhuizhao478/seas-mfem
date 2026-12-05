---
title: "Point source for the wave driver: implementation"
feature: cvmsi-wave
kind: implementation
branch: scec-wave-propagation
doc_revision: 2
updated: 2026-12-04
---

# Point source for the wave driver: implementation

Part of the [CVM-SI wave propagation feature](../README.md). Theory (T1 to T8, cited below as "theory T…"): [theory doc](../theory/point-source.md). The driver itself: [wave-driver.md](wave-driver.md). Decisions: [decisions.md](../decisions.md) (entries D-14 to D-18).

**Code:** branch `scec-wave-propagation`; code links are relative (same commit as this doc).

**What this part does:** phase W2 of wave plan rev7 (sections 5.1 to 5.3). A Python tool turns a magnitude, a position and a mechanism into a deck table. The driver reads the table, builds once the load vector of each source, and adds it, scaled by the Brune time function, to the right side of every step, on the host or on a device. A deck without the table runs exactly as before.

## 1. Workflow

1. **Tool (before the run).** `make_source.py` (3.1): moment (theory T1.1), tensor (T1.5), mesh frame (T2.4), position (T2.5), corner frequency (T3.5). It prints the `[[source.point]]` table and writes a record of every intermediate value.
2. **Deck.** `WaveDeckPointSources` (3.4) reads the tables; every key is required.
3. **Load vectors (once).** `PointSourceLoad` (3.2) finds the elements that hold each source and stores $\mathbf b = \mathbf M\,\nabla\psi_a(\mathbf x_s)/n_c$ (theory T5.1, T5.3).
4. **Hook.** `SetPointSources` (3.3) hands the load to the operator.
5. **Each step.** The operator's acceleration adds $\sum_k s_k(t_{n+1} - t_{0,k})\,\mathbf b_k$ to $F$ (theory T7.1, T7.2) through `PointSourceLoad::Add` (3.2).

```text
make_source.py  ->  [[source.point]] in the deck
driver: specs = WaveDeckPointSources(deck)
        src   = PointSourceLoad(space of op, specs)      # once, collective
        op.SetPointSources(&src)
each step, inside the operator:  F = -K U (+ ...);  src.Add(F, t_{n+1});  A = (M + dt/2 C)^-1 (F - C V*)
```

## 2. Keys

### 2.1 Deck

One table per source. No table: no source. Every key is required and an unknown key stops the run. Example: [`source.point` · `w2_box_source.toml:44`](../../../../wave/configs/w2_box_source.toml#L44).

| Key | Meaning |
|---|---|
| `x = [x, y, z]` | position $\mathbf x_s$ in the mesh frame (m), theory (T2.5). Must lie in an element of the mesh |
| `moment_tensor = [Mxx, Myy, Mzz, Mxy, Mxz, Myz]` | $\mathbf M$ in the mesh frame (N m), theory (T2.4); x, y, z = east, north, up |
| `t0` | origin time $t_0$ (s), $\ge 0$ |
| `stf` | the time function. Typed, no default; only `"brune"` (theory T3.3) is implemented |
| `f_c` | corner frequency $f_c$ (Hz), $> 0$ |

### 2.2 Tool

| Key | Default | Meaning |
|---|---|---|
| `--mw` or `--m0` | one is required with strike, dip, rake | magnitude (theory T1.1, constant 9.1) or the moment in N m |
| `--lat`, `--lon`, `--depth-km` | required | epicentre (degrees) and depth below $z = 0$ of the mesh (km) |
| `--strike`, `--dip`, `--rake` | no default | mechanism in degrees (theory T1.3 to T1.5) |
| `--mrr --mtt --mpp --mrt --mrp --mtp` | no default | catalogue tensor in N m (theory T1.7), in place of the three angles; it carries its own moment |
| `--fc` | none | corner frequency (Hz); or |
| `--vs`, `--stress-drop-mpa` | none, 3 | shear speed at the source (m/s) and stress drop for theory (T3.5) |
| `--t0` | 0 | origin time (s) |
| `--epsg` | 32611 (UTM zone 11 North) | projection of the mesh |
| `--origin-en E0 N0` | required | mesh origin in that projection (m) |
| `--fmax` | none | highest frequency of the mesh: prints a warning when $\sqrt A > \lambda_{\min}/2$ (theory T8) |
| `--out-toml`, `--out-json` | stdout, none | the deck table; the record |

A call without a mechanism, or with both forms, is refused: there is no default mechanism.

## 3. Functions

### 3.1 The source tool `make_source.py`

[`def main` · `make_source.py:143`](../../../../scripts/wave/make_source.py#L143)

- **In:** the keys of 2.2. **Out:** the deck table (2.1) and a JSON record (inputs, $M_0$, $M_w$, easting, northing, $\gamma$, the tensor in both frames, $\mathbf x_s$, $f_c$, rupture area).
- Implements theory (T1.1), (T1.3) to (T1.5), (T1.7), (T2.1) to (T2.5), (T3.5), (T8.1).

```text
M0    = 10^(1.5 Mw + 9.1), or --m0, or sqrt(M:M/2) of the catalogue tensor
M_ned = M0 (s n^T + n s^T) from strike, dip, rake, or the catalogue map
E, N  = projection(lon, lat)
gamma = -(grid azimuth of a step of 1e-4 degrees to the north, centred)   # measured
M     = Q M_ned Q^T,  Q = R G(gamma)
x     = (E - E0, N - N0, -1000 depth_km)
f_c   = --fc, or 0.49 vs (dsigma/M0)^(1/3)
print the table with 17 digits (the numbers of the record bit for bit)
```

Where the steps are:

- moment [`def moment_from_mw` · `make_source.py:39`](../../../../scripts/wave/make_source.py#L39), tensor [`def tensor_ned` · `make_source.py:54`](../../../../scripts/wave/make_source.py#L54), its second form for the test [`def tensor_ned_components` · `make_source.py:60`](../../../../scripts/wave/make_source.py#L60), catalogue map [`def tensor_ned_from_catalogue` · `make_source.py:76`](../../../../scripts/wave/make_source.py#L76);
- projection and measured $\gamma$ [`def project` · `make_source.py:101`](../../../../scripts/wave/make_source.py#L101), rotation [`def to_mesh_frame` · `make_source.py:95`](../../../../scripts/wave/make_source.py#L95);
- corner frequency [`def corner_frequency` · `make_source.py:120`](../../../../scripts/wave/make_source.py#L120).

Needs `numpy` and `pyproj`.

### 3.2 `PointSourceLoad`

[`PointSourceLoad(const ParFiniteElementSpace` · `point_source_load.hpp:89`](../../../../domain/point_source_load.hpp#L89) (set-up) and [`void Add` · `point_source_load.hpp:187`](../../../../domain/point_source_load.hpp#L187) (each step)

- **Set-up in:** the displacement space of the operator; the list of sources (position, six tensor components, $t_0$, $f_c$). **Out:** per loaded unknown, its list of (source, value). Collective (one `MPI_Allreduce`).
- **Add in:** the vector $F$ and the time $t$. **Out:** $F$ with the source term added. Not collective. It runs where $F$ lives: on the host, or on the device when the step is the device step.
- Implements theory (T5.1), (T5.2), (T5.3) in the set-up, and (T3.3), (T7.1) in `Add`.

```text
set-up:
  stop unless 3-D, three components, straight-sided tetrahedra; f_c > 0
  for each local element e:   corners V, bounding box
    for each source k:
      skip unless e holds x_k                      # TetPointSearch::Holds, 3.6
      xi    = reference point of x_k in e
      G[a]  = physical gradient of shape function a at xi        # (T5.2)
      for i in 1..3, a in nodes of e:  entry(unknown (e, a, i), k) = sum_j M_k[i][j] G[a][j]   # (T5.1)
      local_count[k] += 1
  n_c[k] = sum of local_count[k] over all ranks;  stop if n_c[k] = 0 (source outside the mesh)
  sort the entries by unknown; divide each by n_c of its source   # (T5.3)
  store: list of loaded unknowns, for each its range of (source, value)

Add(F, t):
  s[k] = Brune(t - t0_k, f_c,k) for each source     # host, a few numbers
  return if every s[k] is 0 or this rank has no entry
  for each loaded unknown u (one loop, host or device):
      F[u] += sum over its entries of s[source] * value            # (T7.1)
```

- **The Brune function** [`static real_t Brune` · `point_source_load.hpp:64`](../../../../domain/point_source_load.hpp#L64): zero for $\tau \le 0$; for $w = \omega_c\tau \ge 1$ the formula of theory (T3.3) as written; for $w < 1$ its power series $\sum_{n\ge2} (-1)^n (n-1)\,w^n/n! = w^2/2 - w^3/3 + w^4/8 - \dots$ (from $e^{-w} = \sum (-w)^n/n!$), 24 terms. The formula as written forms the small number $w^2/2$ from numbers near 1 and loses digits: its relative error is $7\times10^{-13}$ at $w = 10^{-4}$ even with `expm1`, and $2\times10^{-8}$ at $w = 10^{-8}$; the series is accurate to about $10^{-15}$ (a few units in the last place) for every $w < 1$: the independent review found at most $7.8\times10^{-16}$ over 50 000 values of $w$ against 50-digit arithmetic, this thread $2.4\times10^{-16}$ at seven values (12-04; decision D-16).
- **Why the entries are stored per unknown:** two sources in one element load the same unknowns. A loop over entries would then write one unknown from two iterations, which is a race on a GPU. A loop over unknowns writes each once (decision D-16).
- **Order of the sums:** the same loop runs on the host and on the device, so both add the same numbers in the same order.
- Gradients: [`fe->CalcPhysDShape` · `point_source_load.hpp:127`](../../../../domain/point_source_load.hpp#L127). Copy count over the ranks: [`MPI_Allreduce(nloc` · `point_source_load.hpp:147`](../../../../domain/point_source_load.hpp#L147). The loop of `Add`: [`mfem::forall_switch` · `point_source_load.hpp:209`](../../../../domain/point_source_load.hpp#L209).
- `SourceVector(k, b)` returns the load vector of one source at full moment, for the tests.

### 3.3 The hook in the operator

[`void SetPointSources` · `nitsche_wave_operator.hpp:610`](../../../../domain/nitsche_wave_operator.hpp#L610) and the one line that uses it, [`psrc_->Add` · `nitsche_wave_operator.hpp:1438`](../../../../domain/nitsche_wave_operator.hpp#L1438)

- **In:** a pointer to a `PointSourceLoad` built on the operator's space (not owned), or null. **Out:** nothing; from then on every acceleration adds the source term.
- Implements theory (T7.2): the term $F(t_{n+1})$.

```text
Acceleration_(x, v, d, Minv, a):          # existing; called by Mult (A^0) and by each step
    F = (prescribed-displacement load, zero for a wave deck) - K x
    F += constant load, if one is set     # existing hook H3
    if point sources are set:  sources.Add(F, GetTime())      # new, one line
    ... fault, damping terms (existing) ...
    a = Minv F
```

- `GetTime()` is $t_{n+1}$ when MFEM's solver calls the step (it sets the time before `ImplicitSolve`), and the driver sets $t = 0$ before the solver's first call, which forms $A^0$ (theory T7.2).
- With a null pointer (the default, and every rupture run) the line does nothing: no arithmetic is added. Section 4, gate U4.
- Global time stepping only. The local-time-stepping run of the rupture driver assembles its own load and does not see the sources; the wave driver has no local time stepping.
- This is the only edit of the operator: one include, the setter, one line in `Acceleration_`, one member.

### 3.4 `WaveDeckPointSources` and the driver

[`WaveDeckPointSources` · `wave_deck.hpp:197`](../../../../wave/wave_deck.hpp#L197), called at [`WaveDeckPointSources(root)` · `wave_prop_driver.cpp:320`](../../../../drivers/wave_prop_driver.cpp#L320)

- **In:** the deck as parsed. **Out:** the list of sources (empty without a `[source]` table).
- Checks: `[source]` holds only `point`; each table has exactly the five keys of 2.1; three and six finite numbers; `stf` is `"brune"`; $t_0 \ge 0$; $f_c > 0$.
- `LoadWaveDeck` takes `[source]` out of the copy that goes to the shared deck loader, as it does with `[initial_condition]` ([`erase("source")` · `wave_deck.hpp:169`](../../../../wave/wave_deck.hpp#L169)).
- The driver builds the load after the operator is complete and logs each source: position, tensor, $t_0$, $f_c$, $\omega_c\,\Delta t$, and the number of elements that hold it ([`std::make_unique<PointSourceLoad>` · `wave_prop_driver.cpp:324`](../../../../drivers/wave_prop_driver.cpp#L324)). Without a table it logs "no source" and does not call the hook.

### 3.5 The gates' helper modes

- [`SourceChecks` · `test_wave_prop.cpp:430`](../../../../tests/verification/test_wave_prop.cpp#L430) (`--source-checks`): four sources with a general symmetric tensor (trace not zero), placed by [`PickTestPoints` · `test_wave_prop.cpp:344`](../../../../tests/verification/test_wave_prop.cpp#L344) at the centroid of an element, of an inner face, at the midpoint of an inner edge and at an inner vertex. The expected number of elements at each point is counted from the mesh's own vertex lists (elements that contain all vertices of the face, edge or vertex), not with the point search. It then checks theory (T6.2) and (T6.3) on the load vectors (sums over all ranks; coordinates relative to the source), and the Brune function against its plain formula evaluated in long double, and for very small $w$ against the first terms of its series. `--dump-load` writes the non-zero entries keyed by the element's number in the mesh file.
- [`CompareLoad` · `test_wave_prop.cpp:609`](../../../../tests/verification/test_wave_prop.cpp#L609) (`--compare-load`): two such dumps from different rank counts, entry by entry.
- `Reference` (the hand loop of wave-driver.md 3.4) reads the `[[source.point]]` tables key by key, without `WaveDeckPointSources`, builds its own `PointSourceLoad` and sets the hook. Gate S-1 therefore tests the driver's deck reading and wiring, not the load itself; U1 to U3 test the load.
- The tool's test: [`U5.1` · `test_make_source.py:52`](../../../../scripts/wave/test_make_source.py#L52) and the checks after it.

### 3.6 The shared point search

[`static bool Holds` · `tet_point_search.hpp:78`](../../../../dynamic/tet_point_search.hpp#L78)

- **In:** the four corners of a tetrahedron, its bounding box, a point. **Out:** whether the element holds the point, and its barycentric coordinates.
- A tetrahedron holds a point when the point is inside its bounding box padded by $10^{-6}$ of the box's longest side, and its four barycentric coordinates are $\ge -10^{-9}$. A point on a shared face, edge or vertex is therefore held by every element that touches it (theory T5.3). A point within $10^{-9}$ (in barycentric units) of a face counts as on it.
- This is the arithmetic of the off-fault station writer, moved from `dynamic/body_station_writer.hpp` into its own header so that the two share it (plan rev7, section 5.2; decision D-15). The writer now calls it at [`TetPointSearch::Holds` · `body_station_writer.hpp:102`](../../../../dynamic/body_station_writer.hpp#L102). Its station files are byte for byte those of before (section 4, Extra 2).

## 4. Tests and what they showed

Cloud container, CPU build, box of 768 tetrahedra (`seas_test_wave_prop --write-mesh`, 15 km cells), 40 steps where a run is stepped. Outputs: `/mnt/project-files/cvmsi-wave-propagation/w2-review/` (`gates.out`, `u4.out`, `u5.log`, `extra.out`, `sc_logs/`). The runs name the commit `45df6dff+w2-code-diff` (the base commit plus the reviewed diff; the code was not committed when they ran).

| Test | What | Result | Source |
|---|---|---|---|
| U1 | net force of the load, theory (T6.2): $\lvert\sum_a \mathbf b_a\rvert \le 10^{-12}\,\lvert\mathbf M\rvert/h$; orders 1 to 6; 1, 2, 4 ranks; source in an element, on a face, an edge, a vertex | pass in all 72 cases (6 orders × 3 rank counts × 4 points); largest ratio $\lvert\sum\mathbf b\rvert / (\lvert\mathbf M\rvert/h)$: $1.6\times10^{-14}$ (order 6) | `gates.out` |
| U2 | first moment, theory (T6.3): $\lvert\sum_a \mathbf b_a(\mathbf x_a - \mathbf x_s)^T - \mathbf M\rvert \le 10^{-12}\,\lvert\mathbf M\rvert$; same cases | pass in all 72 cases; largest relative difference $4.5\times10^{-14}$ (order 6) | `gates.out` |
| U3 | elements holding each source against the count from the mesh's vertex lists (1, 2, 6, 48); the load on 2 and on 4 ranks against 1 rank, entry by entry, $\le 10^{-13}$ | counts equal in all 72 cases; 12 of 12 rank comparisons pass with a largest difference of 0 (684 entries at order 1 to 14 364 at order 6 for the four sources; the per-case lines are in `sc_logs/`) | `gates.out` |
| U4 | no source: the runs are those of before the hook | the W1 gates pass through the changed operator (57 of 57), and the 53 state files they write (`drv_*`, `dbg_*`: host and debug device, orders 2 and 5, with damping, layered) are byte for byte those written by the W1 binaries (commit 45df6dff) | `gates.out`, `u4.out` |
| U5 | the tool: (T1.5) against (T1.6), 200 random mechanisms, $\le 10^{-14}$; $M_w = 5$ gives $3.981\times10^{16}$ N m; measured $\gamma$ against the closed form at 5 points, $\le 0.01°$; $\gamma$ at the source of the SeisSol deck of the Manhattan Beach event, $-0.813°$ within $0.01°$; a rotated plane; the catalogue map against a tensor built in the catalogue frame from the vectors; table equals record | 8 of 8 checks pass; $\gamma = -0.8134°$ at the SeisSol source | `gates.out`, `u5.log` |
| S-1 | driver with the two sources of `w2_box_source.toml` against the hand loop, $U$ and $\dot U$ byte for byte; matrix-free orders 2 and 5, assembled order 2; 1, 2, 4 ranks | 9 of 9 pass: 0 differing values; the log names both sources, held by 1 and by 48 elements, on each rank count; after 40 steps $\lVert U\rVert = 0.0277$, $\lVert\dot U\rVert = 0.276$ at order 5 (not zero) | `gates.out` |
| S-1r | a source without `stf`, with `stf = "ricker"`, with $t_0 < 0$, with an unknown key, with five tensor components, and outside the mesh each stop the driver with a message | 6 of 6 refused | `gates.out` |
| GD1 | the same deck on MFEM's debug device against the host: relative difference $\le 10^{-12}$; orders 2 and 5; 1, 2, 4 ranks; the log says the device step ran | 6 of 6 pass; largest relative difference $U$ $7.9\times10^{-16}$, $\dot U$ $1.2\times10^{-14}$; "device step: yes" in each device log | `gates.out` |
| Extra 1 | the existing tests of the operator (`make test-nitsche-p3`, with a fault) on the changed operator | 32 of 32 pass on 1 rank (12 min 10 s), 18 of 18 on 2 ranks (3 min 51 s), the counts of the W1 run | `extra.out` |
| Extra 2 | the station writer: its unit test, and its station files with the old and the new header | `make test-body-stations`: 11 of 11 pass on 1, 2 and 3 ranks; 8 station files per rank count, 0 differ between a build with the header of 45df6dff and a build with the new one | `extra.out` |
| Extra 3 | the rupture driver builds with the changed headers | `seas_nitsche_dyn_driver` compiles and links | `extra.out` |
| Extra 4 | the two-source box at order 5 to 20 s, host against debug device, 1 rank | 2 319 steps of 8.63 ms; relative difference $U$ $7.0\times10^{-15}$, $\dot U$ $3.3\times10^{-12}$; host 53.7 ms per step, debug device 69.8 ms | `extra.out` |

- **What U1 to U3 show:** the load vector has zero net force and exactly the moment $\mathbf M$, at every order, wherever the point lies, and it does not depend on the number of ranks. This is a test of the load, not of the waves it makes.
- **What is not tested here:** the waves against an analytic solution (first motion, amplitude, radiation pattern). That is the verification gate of the plan's next phases; until it passes, the sign and size of the radiated field rest on the exact checks above and on the derivation.
- **The debug device is not a GPU.** It runs the device code path on the host and stops on a host/device access error; none occurred. A run on a real GPU is open point 1.
- The gate deck does not resolve its sources (15 km cells); it tests arithmetic, not accuracy.
- The whole gate script: 126 of 126 checks pass (57 of phase W1, 69 of phase W2), 2 min 32 s.

## 5. Open points

1. **No run on a real GPU.** GD1 is worded in the plan for the debug device and was run there. A run on Horizon needs a clone of this branch there and a job, each on Andy's typed words. **Nor a CUDA compile.** The loop of `Add` is device code, and through the operator's header it is compiled into every GPU build of the rupture drivers as well. It has the form of the existing device loops of the matrix-free operator (`forall_switch` over raw pointers of device-enabled arrays), but the cloud container has no CUDA compiler, and cluster builds run only from a pushed commit. The first GPU build after this commit should therefore be a build-only check, before any GPU run of any driver from this branch (found by the independent review). The job for it is `jobs/horizon/h_w2_build.sbatch`. As submitted without options it is that build-only check: the CUDA build of the wave driver, its test program and the rupture driver, and nothing is run. With `RUN_GPU=1` it goes on to the first GPU run ([`gpu_pair` · `h_w2_build.sbatch:133`](../../../../jobs/horizon/h_w2_build.sbatch#L133)): the decks of GD0 and GD1 (40 steps, $p = 2$ and $5$, 1 and 4 ranks) with `--device cuda` against `--device cpu` at the bound of those gates, $10^{-12}$ (gates GD0c, GD1c), and the job fails when a difference is above it. That run part was tried in the cloud with the debug device in place of cuda and a stand-in for the launcher: 8 of 8 comparisons pass, largest difference $6.4\times10^{-13}$ (no source, $p = 5$), a factor 1.6 below the bound. A real GPU rounds differently, so whether it stays below $10^{-12}$ at $p = 5$ is not known; a failure there is reported with its numbers and its cause measured before the bound is touched. Neither form has run on Horizon at the commit that adds the job.
2. **No analytic check of the waves yet** (section 4). It comes with the plan's verification gate, with stations.
3. **The moment constant.** The tool uses 9.1 (theory T1.1). For the comparison with SeisSol (phase W7) the moment is taken in N m from that run's source file with `--m0`, so that both codes have the same $M_0$ whatever constant the other tool used (decision D-14).
4. **A source on the outer boundary or on a material jump** is accepted and averaged over the elements that exist there (theory, assumption S7). The driver does not refuse it; sources of the planned runs are far from both.
5. **Many sources.** The set-up tests every element against every source (bounding box first). That is fine for a few sources on a few million elements; a finite rupture of thousands of points will want a search structure.
6. **Depth datum.** `--depth-km` is the depth below $z = 0$ of the mesh (theory, assumption S2b). A mesh with topography needs a stated datum.
7. **Device against host over a long run** (Extra 4): the relative difference of $\dot U$ after 2 319 steps is $3.3\times10^{-12}$, three times the $10^{-12}$ of the 40-step gate GD1, so a long-run gate with that threshold would fail. The absolute difference is $3.3\times10^{-12} \times 0.0374 = 1.2\times10^{-13}$ m/s, against $5.0\times10^{-15} \times 0.276 = 1.4\times10^{-15}$ m/s after 40 steps (GD1, order 5, 1 rank): it grew about 90 times, while in the W1 run without a source it stayed flat (wave-driver.md, open point 2). Not explained. A long-run device gate must take its tolerance from such a measurement, and state it relative to a field size that does not fall during the run.

## 6. Where it lives

- Tool `scripts/wave/make_source.py`, its test `scripts/wave/test_make_source.py`.
- Load `domain/point_source_load.hpp`; shared point search `dynamic/tet_point_search.hpp` (used by `dynamic/body_station_writer.hpp`); hook in `domain/nitsche_wave_operator.hpp`; deck reading in `wave/wave_deck.hpp`; driver `drivers/wave_prop_driver.cpp`; deck `wave/configs/w2_box_source.toml`.
- Tests `tests/verification/test_wave_prop.cpp` (`--source-checks`, `--compare-load`), `tests/verification/run_wave_prop_gates.sh` (`make test-wave-prop`).
- Plan: wave plan rev7, sections 2.1 to 2.9, 5.1 to 5.3 and phase W2 (`/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`). Review package: `/mnt/project-files/cvmsi-wave-propagation/w2-review/`.
