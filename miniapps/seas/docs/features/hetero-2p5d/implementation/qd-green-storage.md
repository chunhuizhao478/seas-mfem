---
title: "Dense Green's function storage in the implicit QD solve: implementation"
feature: hetero-2p5d
kind: implementation
branch: fully-dynamic-fault-opening-hetergeneity
doc_revision: 1
updated: 2026-12-02
---

# Dense Green's function storage in the implicit QD solve: implementation

Part of the [2.5D heterogeneity feature](../README.md). Theory (T1 to T4, cited below as "theory T…"): [theory doc](../theory/qd-green-storage.md). Decisions: [decisions.md](../decisions.md) (entries D-01 to D-04).

**Code:** branch `fully-dynamic-fault-opening-hetergeneity`; code links are relative (same commit as this doc). Written against `b2911907` (the code is that of `47cf17e8`).

**What this part does:** the implicit QD solve (option I, `[cycle.qd] integrator = "esdirk"`) reads the planar Green's function rows $G^t, G^s$ and the gap columns $G^{gt}, G^{gs}$ (theory T1.1). Before this part every rank held $G^t, G^s$ and fetched a gap column by a volume solve whenever a Newton iterate flagged a point open, and kept it; on the H5 +V run on Vista that grew to about 3,000 columns, about 0.31 GB per rank (diagnostic job 1171010), and the job was killed for memory (the Mac reproduction at `d5c19110` reached 6,580 columns, 0.69 GB per rank). This part adds two deck keys: `opening_columns = "prebuilt"` builds every gap column once, before the first step; `storage = "shared"` holds all four arrays once per node in MPI shared memory instead of on every rank.

## 1. Workflow

![Shared storage on two nodes: each rank writes its own part, the node leaders exchange, every rank reads the whole array](../figures/fig1_node_shared.png)

All of it runs once, when the QD phase sets up option I (`QDPhase`, 3.2). Nothing changes inside a time step: the stage solve reads the arrays through pointers that are set once (3.6).

1. **Deck check** (`CycleConfig`, 3.1): `storage = "shared"` and `opening_columns = "prebuilt"` need `integrator = "esdirk"`; `prebuilt` needs `shared` (D-02).
2. **$G^t, G^s$** (3.3): with `shared`, two `NodeSharedMatrix` arrays are made; each rank copies its own rows of the Green's function into the node's memory (`GatherPlanarOwned`), then `SyncRows` sends them to the other nodes (3.4). With `replicated` (default), `GatherPlanar` all-gathers them onto every rank as before.
3. **Gap columns** (3.5), `prebuilt` only: two more `NodeSharedMatrix` arrays; `BuildQDOpeningColumns` computes all $N$ unit-opening columns by blocked solves, each rank writing only its own entries of each column; `SyncCols` sends them to the other nodes.
4. **Fault system** (3.6): `QDImplicitFault` takes the arrays, checks them (both of a pair, $N \times N$, $\gamma_l > 0$), and reads them through raw pointers from then on.
5. **Open set** (3.7): with `prebuilt`, the open-set bookkeeping (`OpenSetQD`) reads a unit-opening response from the prebuilt columns instead of running a volume solve.

## 2. Deck keys (`[cycle.qd.green]`)

| Key | Default | Meaning |
|---|---|---|
| `opening_columns` | `"lazy"` | `"lazy"`: a gap column is fetched by a volume solve when a point first goes on the open branch, and kept. `"prebuilt"`: all $N$ columns built once with $G$ (theory T4). Needs `integrator = "esdirk"` and `storage = "shared"`. |
| `storage` | `"replicated"` | `"replicated"`: every rank holds the arrays. `"shared"`: once per node (theory T2, T3). Needs `integrator = "esdirk"`. Same results bit for bit when both runs build the same arrays (theory T3.2; multi-rank MUMPS may not). |
| `block` | `64` | columns per blocked solve, for $G$ and (prebuilt) the gap columns |

With both keys absent every bit of the old path is unchanged (test "old path" in 4).

## 3. Functions

### 3.1 `CycleConfig::Load`: the two keys

[`opening_columns` · `cycle_config.hpp:469`](../../../../cycle/cycle_config.hpp#L469) · [`storage` · `cycle_config.hpp:475`](../../../../cycle/cycle_config.hpp#L475) · [`opening_columns` (checks) · `cycle_config.hpp:1282`](../../../../cycle/cycle_config.hpp#L1282)

- Reads and checks the two keys of `[cycle.qd.green]`.
- **In:** the deck. **Out:** `QDGreenDeck::opening_columns`, `QDGreenDeck::storage`, or an abort with the reason.

```text
opening_columns in {"lazy", "prebuilt"};   prebuilt needs integrator = "esdirk"
storage in {"replicated", "shared"};       shared needs integrator = "esdirk"
prebuilt needs storage = "shared"          # replicated prebuilt = 93 GiB per Vista node (theory T2.2)
```

### 3.2 `QDPhase` option I set-up

[`shared` · `qd_phase.hpp:1505`](../../../../cycle/qd_phase.hpp#L1505) · [`opening_columns` · `qd_phase.hpp:1518`](../../../../cycle/qd_phase.hpp#L1518)

- Builds the fault problem from the Green's function, with the storage and gap columns the deck asks for, and logs the memory.
- **In:** deck, Green's function, fault inputs. **Out:** the `QDImplicitFault` of the phase.

```text
prob = PlanarProblem(comm, G, inputs, unit_opening = QDUnitColumn, shared)      (3.3)
log "storage shared: G's planar rows held once per node (<nodes>, <ranks>, 2 arrays of <GiB>)"
if opening_columns == "prebuilt":
    Ggt, Ggs = NodeSharedMatrix(comm, N) x 2
    BuildQDOpeningColumns(block, Ggt, Ggs, gather = false, own_lo, own_n)     (3.5)
    Ggt.SyncCols(own_lo, own_n); Ggs.SyncCols(own_lo, own_n)                   (3.4)
    log "<N> gap columns built in <s> (blocked solves <s>), <GiB> once per node"
imp = QDImplicitFault(comm, prob, settings)                                   (3.6)
```

### 3.3 `PlanarProblem` and `QDGreenOperator::GatherPlanarOwned`

[`PlanarProblem` · `qd_implicit.hpp:1674`](../../../../cycle/qd_implicit.hpp#L1674) · [`GatherPlanarOwned` · `qd_green_operator.hpp:415`](../../../../domain/qd_green_operator.hpp#L415)

- `PlanarProblem` assembles the fault problem; with `shared` it fills $G^t, G^s$ in node memory instead of all-gathering them.
- `GatherPlanarOwned` copies this rank's rows $[\text{row\_lo}, \text{row\_lo} + \text{rows})$ of $G^t, G^s$ into the caller's $N \times N$ arrays and touches no other entry; the loading rates $T^D$ are all-gathered on every rank as before.
- **In:** communicator, Green's function, `shared`. **Out:** `Problem` with `sGt, sGs` (shared) or `Gt, Gs` (replicated).

```text
if shared:
    gt, gs = NodeSharedMatrix(comm, N) x 2
    G.GatherPlanarOwned(gt.Data(), gs.Data(), row_lo, rows, TDt, TDs)
    gt.SyncRows(row_lo, rows); gs.SyncRows(row_lo, rows)
    P.sGt, P.sGs = gt, gs
else:
    G.GatherPlanar(P.Gt, P.Gs, TDt, TDs)          # every rank, as before
```

### 3.4 `NodeSharedMatrix`

[`NodeSharedMatrix` · `node_shared_matrix.hpp:73`](../../../../cycle/node_shared_matrix.hpp#L73) · [`Sync_` · `node_shared_matrix.hpp:153`](../../../../cycle/node_shared_matrix.hpp#L153)

- One dense $N \times N$ real array per node, row-major, entry $(r, c)$ at $rN + c$. Not zeroed: every entry must be written before it is read.
- **Constructor (collective):** splits the communicator into nodes (`MPI_Comm_split_type`, shared type) and into the nodes' first ranks ("leaders"); the node's first rank allocates the whole array (`MPI_Win_allocate_shared`), the others attach (`MPI_Win_shared_query`); the window then stays in one passive-target epoch (`MPI_Win_lock_all`, `MPI_MODE_NOCHECK`) until the destructor.
- **`SyncRows(lo, n)` / `SyncCols(lo, n)` (collective):** every rank has written rows (or columns) $[lo, lo+n)$; the ranges are disjoint and cover $[0, N)$. On return every node holds every entry. Only data between nodes moves; on one node nothing is sent.
- **Visibility (theory T3.2; review M1, D-03):** ranks use plain loads and stores on the window, so each hand-over is write, `MPI_Win_sync`, a synchronization (gather or barrier), `MPI_Win_sync`, read (MPI 4.0, section 12.7). Without it a rank on a weakly ordered core (Vista's Arm Grace) could read stale entries.
- **Tests only:** `test_nodes > 0` splits the ranks into that many pretend nodes (rank mod `test_nodes`), so the exchange between nodes runs on one machine.

```text
Sync_(lo, n, rows):
    Win_sync; Gather (lo, n) of every node rank to the leader; Win_sync
    if leader and nodes > 1:
        for each node k (leaders in turn are the root):
            Bcast k's ranges
            rows:    Bcast each range's rows straight from/into node memory, 64 MiB chunks
            columns: pack each range's columns a block of rows at a time, Bcast, unpack
    Win_sync; Barrier(node); Win_sync
```

### 3.5 `ElasticityDomainOperator::BuildQDOpeningColumns`

[`BuildQDOpeningColumns` · `elasticity_operator_qd.inl:707`](../../../../domain/elasticity_operator_qd.inl#L707) · [`BuildQDOpeningColumns` (declaration) · `elasticity_operator.hpp:533`](../../../../domain/elasticity_operator.hpp#L533)

- All $N$ gap columns, by the recipe of `QDUnitColumn` (one unit opening, no loading), `block` right-hand sides per solve. Implements (T1.1) column by column and (T4.1, prebuilt).
- **In:** `block`; two caller-held $N \times N$ arrays; `gather`. **Out:** `Ggt[l N + j]`, `Ggs[l N + j]` = shear and normal traction at $j$ per unit opening at $l$; `own_lo`, `own_n` (this rank's points); seconds in the solves.
- `gather = true` (the vector overload): every rank's array gets every entry (`MPI_Allgatherv` per column). `gather = false` (shared): this rank writes only its own entries $j \in [\text{own\_lo}, \text{own\_lo} + \text{own\_n})$ of each column; the caller runs `SyncCols`.
- Checks: 2-D, opening slip component present, $N \le 46{,}340$, and the out-of-plane shear of every column $\le 10^{-12}$ of the in-plane and normal parts.

```text
for l0 in 0, block, 2 block, ... < N:
    for i < m: E_i = unit opening at point l0 + i;  R_i = B E_i
    solver.ArrayMult(R, X)                          # m solves at once
    for i < m:
        T, Tn = QDStageTraction(X_i, E_i)
        column (l0 + i) = (T in-plane, Tn) at the owned points
        gather ? Allgatherv into every rank's column : copy into own entries of the node's column
check max |out-of-plane shear| <= 1e-12 max |in-plane, normal|
```

### 3.6 `QDImplicitFault`: where the arrays are read

[`sGt` (constructor, shared or replicated) · `qd_implicit.hpp:336`](../../../../cycle/qd_implicit.hpp#L336) · [`ggt_` (prebuilt columns) · `qd_implicit.hpp:381`](../../../../cycle/qd_implicit.hpp#L381) · [`Prebuilt_` · `qd_implicit.hpp:1218`](../../../../cycle/qd_implicit.hpp#L1218) · [`GammaOr1_` · `qd_implicit.hpp:1215`](../../../../cycle/qd_implicit.hpp#L1215)

- The constructor points `gt_, gs_` at the shared or the replicated $G^t, G^s$, and `ggt_, ggs_` at the shared (or, in tests, replicated) prebuilt columns. All later reads go through these pointers, so the stage solve is the same code for every storage choice (theory T3).
- Checks: a shared pair comes together, is $N \times N$, and excludes the replicated arrays; every prebuilt column has $\gamma_l = G^{gs}_{ll} > 0$ (theory T1.2).
- `Prebuilt_()` is true when `ggt_` is set; then `HasCol_(l)` is true for every point and no column is ever fetched.
- `GammaOr1_(l)` is $\tilde\gamma_l$ of theory (T1.3): $\gamma_l$ when the column is held, 1 otherwise. With prebuilt columns it is $\gamma_l$ at every point from the start, which is why prebuilt and lazy agree only to tolerance (theory T4).

```text
gt_, gs_   = shared ? sGt.Data(), sGs.Data() : Gt.data(), Gs.data()
ggt_, ggs_ = shared columns ? sGgt.Data(), sGgs.Data() : (Ggt non-empty ? Ggt.data(), Ggs.data() : null)
for every l with columns: require ggs_[l N + l] > 0
Residual gap row: F_g = open ? sigma : GammaOr1_(j) * g          (theory T1.3)
```

### 3.7 `PrebuiltUnitOpening`: the open set without volume solves

[`PrebuiltUnitOpening` · `qd_implicit.hpp:1783`](../../../../cycle/qd_implicit.hpp#L1783) · [`PrebuiltUnitOpening_` · `qd_phase.hpp:1382`](../../../../cycle/qd_phase.hpp#L1382)

- `OpenSetQD` asks for the traction response to a stage-slip vector that is one unit opening. With prebuilt columns this returns the column instead of a volume solve; for anything else (or without prebuilt columns) it returns false and the caller runs `QDUnitColumn` as before.
- **In:** the fault system, the in-plane slot, the owned stage-slip vector $e$. **Out:** owned $T$ (2 per point, out-of-plane zero), $T_n$; true if served.

```text
if no prebuilt columns: return false
count unit openings and other nonzeros of e over all ranks
if not exactly one unit opening and nothing else: return false
l = its global point
T(in-plane) = Ggt column l at owned points;  T(out-of-plane) = 0;  Tn = Ggs column l at owned points
return true
```

## 4. Tests and what they showed

| Test | What | Result | Source |
|---|---|---|---|
| T0j (`test_qd_esdirk_points`) | prebuilt columns = lazy with all columns fetched, bit for bit; 0 fetches | pass on 1, 2, 4 ranks | Mac logs, `results/h5dbg/p3/logs/` |
| T0k | `NodeSharedMatrix` on real nodes and on 1, 2, 3 pretend nodes, by rows and by columns; chain run with shared arrays = replicated prebuilt run, bit for bit | pass; suite 115 checks on 1, 2, 4 ranks | same; also Vista build 1180636 |
| G2b, G2c (`test_qd_implicit_green`) | prebuilt column = `gap_column` (theory T4.2); open set served from the columns | 8e-16 relative (5.96e-8 of 7.83e7 Pa/m) | same |
| G2d | shared `PlanarProblem` = replicated, bit for bit; shared columns (block 8) = gathered ones, bit for bit when the solver repeats its bits, always to 1e-11 | pass; suite 151 checks on 1, 2, 4 ranks | same; also Vista build 1180636 |
| T9 (`test_cycle_hetero`) | deck keys parse; prebuilt without shared, and either key without esdirk, refused | 47/47 | same |
| Old path | keys absent: driver from `c8795cc9` vs part B driver, D9f deck, 1 rank, 300 QD steps | 33 text outputs byte-identical; `.vtkhdf` equal by `h5diff` | `results/h5dbg/p3/oldpath/` |
| Mac P4 | +V, 8 ranks, 4,700 steps, deck at `7048b5bd` | exit 0; 1,526 QD steps after event 1, 0 failed solves, 0 gap columns fetched; 6,580 columns built in 276 s | `results/h5dbg/p4/` |
| Vista gate | +V, 2 events, 144 ranks, job 1180637 (build 1180636), `7048b5bd` | peak node memory 76 GB (167 GB with part A only, job 1177524); events equal part A's to 12 digits; columns built in 92 s | Vista run folder `ucerf2d_saf_sjf_250m_R70_avg_tip_contact_pml0p01_retry_esdirk_fast_pw2p6_dtel_lts_2p5d_dc026_relax5k_noquench_visco_qs0p05vs_fwdamp0p2_cvmv_sg_pb_2ev_vol_fd_1180637` (+V; driver output: events, column build time; job memory log: peak); part A: `ucerf2d_saf_sjf_250m_R70_avg_tip_contact_pml0p01_retry_esdirk_fast_pw2p6_dtel_lts_2p5d_dc026_relax5k_noquench_visco_qs0p05vs_fwdamp0p2_cvmv_sg_2ev_vol_fd_1177524` |
| H5 reruns, link 1 | base, +S, +V, 100-event decks at `b2911907`, jobs 1182339, 1182344, 1182349 | 42, 32, 38 events; peak node memory 69, 79, 94 GB; 0 failed solves; 0 gap columns fetched | Vista run folders `ucerf2d_saf_sjf_250m_R70_avg_tip_contact_pml0p01_retry_esdirk_fast_pw2p6_dtel_lts_2p5d_dc026_relax5k_noquench_visco_qs0p05vs_fwdamp0p2_sg_pb_100ev_vol_fd_1182339` (base), `…_so2s_sg_pb_100ev_vol_fd_1182344` (+S), `…_cvmv_sg_pb_100ev_vol_fd_1182349` (+V); driver output and job memory logs |

Vista run folders are under `$SCRATCH/seas-mfem-fully-dynamic-fault-opening-hetergeneity-runs/` (named deck stem + first job id; not copied to project files). The Mac test logs and their README are also in the project Library as `genfix-partB-logs.tgz` (`README.md` inside). Paths under `results/` are in the Mac results folder `~/projects/seas-mfem-fully-dynamic-fault-opening-hetergeneity-results/`.

## 5. Open points

- The prebuilt path's use of a column while a point is open is not yet exercised at full size: no point opened in the Vista gate (1180637). The H5 reruns will show it if a point opens.
- The serial dense LU factor is still one $(N+m) \times (N+m)$ array per rank (at least 46 GiB per Vista node, theory T2.3). `dense_lu = "shared"` (ScaLAPACK) removes it; not used in the H5 decks.
- $N \le 46{,}340$ (dense arrays indexed with `int`); a 3-D fault needs another layout.

## 6. Where it lives

- Commits: `47cf17e8` (code, tests), `7048b5bd` (2-event +V deck), `b2911907` (100-event rerun decks).
- Files: `cycle/node_shared_matrix.hpp`, `cycle/qd_implicit.hpp`, `cycle/qd_phase.hpp`, `cycle/cycle_config.hpp`, `domain/qd_green_operator.hpp`, `domain/elasticity_operator.hpp`, `domain/elasticity_operator_qd.inl`, `jobs/2d_inplane/vista_build.sbatch`.
- Tests: `tests/2d_inplane/test_qd_esdirk_points.cpp` ([`TestT0k` · `test_qd_esdirk_points.cpp:1274`](../../../../tests/2d_inplane/test_qd_esdirk_points.cpp#L1274)), `tests/2d_inplane/test_qd_implicit_green.cpp` ([`TestG2d` · `test_qd_implicit_green.cpp:656`](../../../../tests/2d_inplane/test_qd_implicit_green.cpp#L656)), `tests/cycle/test_cycle_hetero.cpp` ([`T9` · `test_cycle_hetero.cpp:199`](../../../../tests/cycle/test_cycle_hetero.cpp#L199)).
- Plan: general-fix plan rev 2 (`qd-opening-general-fix-plan-rev2.pdf`, project Library). Review: `hetero-genfix-partB-review-2026-11-29.md` (independent review thread) and its response in `results/h5dbg/p3/logs/README.md`.
