---
title: "BP5 static Okada check: implementation"
feature: bp5-dip
kind: implementation
branch: scec-benchmarks
doc_revision: 1
updated: 2026-12-02
---

# BP5 static Okada check: implementation

Part of the [BP5 dip-slip feature](../README.md). Theory (cited below as "theory T…"): [theory doc](../theory/okada-static-check.md). Decisions: [decisions.md](../decisions.md) (entries D-01 to D-05).

**Code:** branch `scec-benchmarks`. Code links are relative, so they open the code of the same commit as this doc. Written against `ba3f834a`.

**What this part does:** a stand-alone test, `seas_test_bp5_okada_static`, builds the BP5 quasi-static operator from a production deck and imposes a known strike-slip patch that breaks the surface. It solves once and compares the fault traction at 669 points with Okada's half-space solution. No driver, deck or production file is touched. The test measures only; it changes nothing in the solver.

## 1. Workflow

![Slip patch and the corner node](../figures/fig1_patch_and_corner.png)

1. **Read the deck** (`CycleConfig::Load`): mesh, scale, material, order, QD solver, `penalty_factor`. `--order` and `--solver` can override order and solver.
2. **Points:** `MakePoints` (3.4) gives the depth profiles and the near-surface rows.
3. **Operator P** (the deck's): built as `QDPhase` builds it (legacy constructor, `BCMode::FarField`), with zero Dirichlet data. `MakeSlip` (3.5) sets the slip of theory (T2.1) at every fault DOF. One solve, then check C0 (`CheckJump`, 3.7), then `Evaluate` (3.6). P lives in its own scope, so its factorisation is freed before K is built.
4. **Operator K:** the same mesh and slip, with Okada's displacement on the Dirichlet faces (`BoundaryConfig::default_dirichlet_func`, 1 km tiles). It has no truncation error, so K against Okada measures the discretisation alone, and P against K measures the truncation of the box.
5. **Okada at the points** (3.2, 3.3): tiles of 500/9 m and 500/3 m, points split over the ranks, then reduced. Check G (theory T4.3).
6. **Report and write:** the measures of theory (T6.2) for K and P, total and stress part; the truncation $\max|P-K|$; `PREFIX_points.csv` on rank 0. Exit 3 if C0 or G fails.
7. **Plots** (offline): `bp5_okada_profiles.py` (3.9) recomputes the measures from the CSV and draws the profiles.

## 2. Command-line options (no deck keys)

| Option | Default | Meaning |
|---|---|---|
| `--deck` | none | BP5 deck: mesh, material, order, QD solver |
| `--order` | `0` | polynomial order; 0 keeps the deck's |
| `--solver` | `deck` | `deck`, `mumps`, `mumps_blr` or `cg_amg` (hosts without MUMPS) |
| `--out` | `okada_static` | prefix of the CSV file |

## 3. Functions

All in [`test_bp5_okada_static.cpp`](../../../../tests/cycle/test_bp5_okada_static.cpp) unless noted.

### 3.1 `Taper`, `SlipAt`: the imposed slip

[`Taper` · `test_bp5_okada_static.cpp:107`](../../../../tests/cycle/test_bp5_okada_static.cpp#L107) · [`SlipAt` · `test_bp5_okada_static.cpp:116`](../../../../tests/cycle/test_bp5_okada_static.cpp#L116)

- The slip $S(x,d)$ of the patch, $x$ and $d$ in km.
- **In:** $x$, $d$. **Out:** $S$ in m.
- Implements theory (T2.1), (T2.2).

```text
Taper(r, a, c) = 1 if r <= a;  0 if r >= c;  cos^2(pi/2 (r - a)/(c - a)) otherwise
SlipAt(x, d)   = S0 * Taper(|x|, 24, 36) * Taper(d, 12, 18)
```

### 3.2 `OkadaTiles`: Okada's field of the tiled patch

[`OkadaTiles` · `test_bp5_okada_static.cpp:123`](../../../../tests/cycle/test_bp5_okada_static.cpp#L123); calls [`DC3D` · `okada92.hpp:470`](../../../../tests/cycle/okada92.hpp#L470)

- Sums `okada92::DC3D` (a transcription of Okada's DC3D) over square tiles, each with the slip at its centre.
- **In:** material, tile side $h_t$ (km), point $(x,y,z)$ (km). **Out:** displacement (m) and gradient (per m).
- Implements theory (T4.1).

```text
for k = -ceil(36/h)..ceil(36/h), j = 0..ceil(18/h):
    xc = k h,  dc = (j + 1/2) h,  s = SlipAt(xc, dc);  skip s = 0
    r = DC3D(alpha, x - xc, y, min(z, 0), dc, dip 90, [-h/2, h/2] x [-h/2, h/2], strike slip s)
    u += r.u;  G[a][b] += r.du[b][a] * 1e-3
```

### 3.3 `StressOf`, `OkadaStressOnPlane`: stress on the fault plane

[`StressOf` · `test_bp5_okada_static.cpp:150`](../../../../tests/cycle/test_bp5_okada_static.cpp#L150) · [`OkadaStressOnPlane` · `test_bp5_okada_static.cpp:158`](../../../../tests/cycle/test_bp5_okada_static.cpp#L158)

- Hooke's law from the gradient, then the mean of the two sides at $y=\pm1$ m.
- **In:** material, $h_t$, $(x,d)$. **Out:** $\sigma$ (Pa).
- Implements theory (T1.4), (T4.2).

```text
S = (sigma(OkadaTiles(x, +1 m, -d)) + sigma(OkadaTiles(x, -1 m, -d))) / 2
```

### 3.4 `MakePoints`: where the traction is compared

[`MakePoints` · `test_bp5_okada_static.cpp:171`](../../../../tests/cycle/test_bp5_okada_static.cpp#L171)

- 669 distinct points in plane coordinates $(x,d)$, km.
- **Out:** profiles at $x=0,16,30$ with $d=0$ and $0.25+0.5j$ ($j=0..39$); rows at $d=0,0.25,0.75,1.25,2.75,5.25,10.25$ with $x=-40..40$ every 1 km, minus the profiles' $x$.
- Each point below the surface is a tile centre on both Okada grids; the $d=0$ points lie on the top edge of the top tiles (theory T4.3).

### 3.5 `MakeSlip`: the operator's slip vector

[`MakeSlip` · `test_bp5_okada_static.cpp:203`](../../../../tests/cycle/test_bp5_okada_static.cpp#L203)

- Writes $b=(S,0,0)$ in each fault DOF's $(t_1,t_2)$, with the side sign that makes the operator's jump equal Okada's $b$. Check C0 measures the result.
- **In:** fault DOF coordinates and frames. **Out:** slip, two values per local fault DOF.
- Implements theory (T2.1), (T1.3).

```text
for each fault DOF k:  s = SlipAt(x_k, d_k);  side = sign(n_k . (0, 1, 0))
                       slip(2k) = side s (e_x . t1_k);  slip(2k+1) = side s (e_x . t2_k)
```

### 3.6 `Evaluate`: our traction at the points

[`Evaluate` · `test_bp5_okada_static.cpp:227`](../../../../tests/cycle/test_bp5_okada_static.cpp#L227); calls [`ComputeTractionDiagnostics` · `elasticity_operator_traction.inl:697`](../../../../domain/elasticity_operator_traction.inl#L697), [`LocateOnFaces` · `fd_cycle_output.hpp:119`](../../../../cycle/fd_cycle_output.hpp#L119), [`StationOwners` · `fd_cycle_output.hpp:207`](../../../../cycle/fd_cycle_output.hpp#L207)

- The total traction and its stress and penalty parts at the fault DOFs, interpolated to the points the way the SCEC station files are.
- **In:** operator, displacement, slip, points. **Out:** per point: total, stress and penalty parts in $(t_1,t_2)$, normal traction, the frame, and whether the point was interpolated on a face.
- Implements theory (T3.1) to (T3.3) (through `ComputeTractionDiagnostics`).

```text
(T, T_stress, T_penalty, T_n) = ComputeTractionDiagnostics(u, slip)     # nodal values
restrict to owned DOFs; LocateOnFaces + StationOwners on (x, d)
owner rank: value = sum_k w_k * nodal(start + k)  (or the nearest DOF)
MPI_Allreduce(SUM) so every rank has every point
```

### 3.7 `CheckJump`: check C0, the slip convention

[`CheckJump` · `test_bp5_okada_static.cpp:286`](../../../../tests/cycle/test_bp5_okada_static.cpp#L286)

- Measures the displacement jump $u(y<0)-u(y>0)$ of P at the nodes of the interior fault faces with $5\le d\le15$ km and $|x|\le20$ km.
- **Passes** when its mean $x$ component over $S$ is $1\pm0.1$ and the $y$, $z$ components are at most $0.05\,S_0$.
- The face's element centres are read before `GetInteriorFaceTransformations`, because `GetElementCenter` reuses the mesh's transformation and would overwrite the face's first element.

### 3.8 `main`

[`main` · `test_bp5_okada_static.cpp:360`](../../../../tests/cycle/test_bp5_okada_static.cpp#L360)

```text
cfg = Load(deck); p, solver from options or deck
points = MakePoints()
{ P = Op(legacy ctor, FarField); slip = MakeSlip(P); P.Solve(0, slip); CheckJump or exit 3; eP = Evaluate(P) }
{ K = Op(BoundaryConfig with Okada Dirichlet data); K.Solve(0, slip); eK = Evaluate(K) }
Okada at the points, 500/9 m and 500/3 m tiles, split over ranks; check G or exit 3
print e_near, e_deep, e_strike for K and P (total, stress); truncation max|P - K|
write PREFIX_points.csv
```

### 3.9 `bp5_okada_profiles.py`: measures and plots

[`measures` · `bp5_okada_profiles.py:40`](../../../../tests/cycle/bp5_okada_profiles.py#L40) · [`main` · `bp5_okada_profiles.py:54`](../../../../tests/cycle/bp5_okada_profiles.py#L54)

- Recomputes theory (T6.2) from a CSV, then draws dip and strike profiles at $x=0,16,30$ km and the rows near the surface (Okada black, ours red, drawn last).
- **In:** `OUT.pdf LABEL=run_points.csv ...`. **Out:** one PDF.

### 3.10 Build and job

- Make target: [`seas_test_bp5_okada_static` · `cycle.mk:307`](../../../../cycle/cycle.mk#L307).
- Vista job [`run` · `vista_okada_static.sbatch:98`](../../../../jobs/fd_cycle/vista_okada_static.sbatch#L98): GitHub-first guard; links the bp5qd clone's PETSc read-only as this clone's deps; builds MFEM (`build_vista.sh STAGE=mfem`) and the test; runs R2a (p3, 2.5 km), R2b (p4, 2.5 km), R3 (p2, 1 km) with the decks' MUMPS. Its summary `grep` misses the per-run lines, because the logs contain NUL bytes; it needs `grep -a` (open point).

## 4. Tests and what they showed

| Test | What | Result | Source |
|---|---|---|---|
| Cloud smoke, cg_amg, 2.5 km | p1 and p2, before commit | C0, G pass; P−K < 0.3 %; e_near total 0.77 (p1), 0.62 (p2) | `/mnt/project-files/scec-database/bp5-dip-okada/code-review/` |
| Vista R2a | p3, 2.5 km, MUMPS | e_near / e_deep / e_strike (K total) 0.509 / 0.039 / 0.058; stress part 0.120 / 0.014 / 0.020 | job 1183594 |
| Vista R2b | p4, 2.5 km | 0.479 / 0.017 / 0.028; stress 0.116 / 0.005 / 0.007 | job 1183594 |
| Vista R3 | p2, 1 km | 0.499 / 0.033 / 0.035; stress 0.131 / 0.013 / 0.020 | job 1183594 |
| e_near without the $d=0$ row | recomputed from the CSVs | K total 0.100 (p3), 0.052 (p4), 0.089 (p2, 1 km) | `job-1183594/R2a.csv`, `R2b.csv`, `R3.csv` |
| $d=0$ row against $\mu\,\partial_xS$ | least-squares slope, $24<\lvert x\rvert<36$ km | total 0.53-0.56, stress 0.12-0.14, penalty 0.41-0.44, same for all three runs | same CSVs |
| Corner probe | Okada's dip traction at $x=30$ and 27 km, 5 m to 2.75 km depth, tiles 56 and 19 m | levels off at 0.21 $\mu\,\partial_xS$ along the fault (theory T5.5) | `/mnt/project-files/scec-database/bp5-dip-okada/dip-corner-problem/corner.cpp` |

Okada's dip traction at $x=30$ km (MPa), from the corner probe:

| Depth | 5 m | 10 m | 25 m | 50 m | 100 m | 250 m | 750 m |
|---|---|---|---|---|---|---|---|
| tiles 56 m | −0.333 | −0.557 | −0.823 | −0.869 | −0.855 | −0.807 | −0.674 |
| tiles 19 m | −0.689 | −0.848 | −0.879 | −0.872 | −0.855 | −0.807 | −0.674 |

RMS dip error per row (MPa), K total, against Okada at the point:

| Depth (km) | 0 | 0.25 | 0.75 | 1.25 | 2.75 | 5.25 | 10.25 |
|---|---|---|---|---|---|---|---|
| p3, 2.5 km | 0.911 | 0.094 | 0.122 | 0.050 | 0.020 | 0.011 | 0.022 |
| p4, 2.5 km | 0.867 | 0.069 | 0.044 | 0.022 | 0.005 | 0.003 | 0.010 |
| p2, 1 km | 0.895 | 0.115 | 0.075 | 0.034 | 0.024 | 0.014 | 0.017 |

![Top-edge row against the slip gradient](../figures/fig3_top_edge_row.png)

- C0 and G passed in all three Vista runs. P and K agree to $10^{-4}$ (dip) and $2\times10^{-3}$ (strike) of the largest Okada value.
- Away from the $d=0$ row the dip traction converges. On the row it does not change with $p$ or $h$ (theory T5.6).

## 5. Open points

- **Target value at the trace** (D-05): theory T5 shows the corner has no single exact traction. Which value the top-edge nodes should carry is open. Analysis in the problem summary, rev1.
- **Effect in the cycle:** how much dip slip per event the top-edge traction causes is not measured.
- **TPV31** shows no surface excess over EQdyna; not explained.
- **FD dip slip** is about 1.7 times QD at strk+16dp+00, 1100 yr (−0.61 against −0.355 m); not explained.
- **Job script:** the summary `grep` needs `-a` (3.10). Not committed.

## 6. Where it lives

- Commit `ba3f834a` (branch `scec-benchmarks`): `tests/cycle/test_bp5_okada_static.cpp`, `tests/cycle/okada92.hpp` (byte copy from branch 2d-inplane 488332d3), `tests/cycle/bp5_okada_profiles.py`, `cycle/cycle.mk`, `jobs/fd_cycle/vista_okada_static.sbatch`.
- Vista job 1183594 (4 gg nodes, 576 ranks, EAR24034), output `$SCRATCH/scec_bp5/okada_static_1183594`; copies of CSVs and logs in `/mnt/project-files/scec-database/bp5-dip-okada/job-1183594/`.
- Plan rev2 and its review: `/mnt/project-files/scec-database/bp5-dip-okada/`, `/mnt/project-files/reviews/bp5-dip-okada-plan-rev1-review-2026-11-30.md`; code review `/mnt/project-files/reviews/bp5-okada-static-code-review-2026-11-30.md`.
- Problem summary rev1: `/mnt/project-files/scec-database/bp5-dip-okada/dip-corner-problem/bp5-dip-corner-problem-rev1.pdf`.
- Figures: `../figures/make_figs.py CSV_DIR OUT_DIR`.
