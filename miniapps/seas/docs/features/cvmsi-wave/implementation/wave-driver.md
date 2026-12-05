---
title: "Wave driver without a fault: implementation"
feature: cvmsi-wave
kind: implementation
branch: scec-wave-propagation
doc_revision: 3
updated: 2026-12-04
---

# Wave driver without a fault: implementation

Part of the [CVM-SI wave propagation feature](../README.md). Theory (T1 to T5, cited below as "theory T…"): [theory doc](../theory/wave-driver.md). Decisions: [decisions.md](../decisions.md) (entries D-08 to D-13).

**Code:** branch `scec-wave-propagation`; code links are relative (same commit as this doc).

**What this part does:** `seas_wave_prop_driver` is a thin main program for runs with no fault (wave plan rev7, section 5.4, phase W1). It reads a deck, builds the same wave operator as the rupture driver with the fault left out, and advances it with MFEM's central-difference solver, on the host or on a device. Point sources (phase W2) are described in their own docs ([theory](../theory/point-source.md), [implementation](point-source.md)); this doc covers the driver without them. The driver writes only a log; a start displacement lets the tests move something without a source.

## 1. Workflow

![From the deck to the time loop](../figures/fig3_wave_driver_workflow.png)

1. **Deck.** `LoadWaveDeck` (3.1) refuses the fault's tables and unknown keys, completes a copy of the deck with placeholders for the shared deck loader, and checks that the copy says what the file says.
2. **Material and mesh.** The driver's `main` (3.2) builds the material of the deck (constant or layered), reads the mesh, and checks that every boundary attribute of the mesh is a free surface or an absorbing wall (theory T1.3, T1.4).
3. **Operator.** `NitscheWaveOperator` with no fault setup: mass, stiffness and wall matrices of theory (T2.1).
4. **Step size.** `ComputeMaxDt` with the constant $C(p)$ of the order (theory T4.1).
5. **Start values.** Zero, or the box-sine field (3.3, theory T5.1).
6. **Loop.** `CentralDifferenceSolver::Step` (theory T3.5), a log line every `--log-every` steps, and at the end an optional dump of the state for the tests.

## 2. Deck and command-line keys

### 2.1 Deck

A wave deck has the format of a Nitsche rupture deck without the fault's tables. Every key below is checked; an unknown key or table, or a missing key marked "required", stops the run. Example, the deck of the gates: [`initial_condition` · `w1_box.toml:39`](../../../../wave/configs/w1_box.toml#L39).

| Table and key | Default | Meaning |
|---|---|---|
| `[meta] schema_version` | required | 1 |
| `[meta] description` | empty | one line printed in the log |
| `[problem] tag` | empty | name of the run |
| `[mesh] path` | required | mesh file (MFEM or Gmsh 2.2 format), tetrahedra only |
| `[mesh] order` | required | polynomial order $p$, 1 to 6 |
| `[material_constant_fallback] lambda, mu, rho` | required | $\lambda$, $\mu$ (Pa), $\rho$ (kg/m³) of the constant material |
| `[material] kind` | `"constant"` | `"constant"` or `"depth_profile_1d"` (layers in `[[material_profile.layer]]`, with `depth_axis`; same keys as the rupture driver) |
| `[boundary] natural_attrs` | none | boundary attributes of the free surface (theory T1.3) |
| `[boundary] absorbing_attrs` | none | boundary attributes of the absorbing walls (theory T1.4) |
| `[numerics] cfl` | required | fraction $f$ of theory (T4.1), in (0, 1] |
| `[numerics] penalty_factor` | 1 | factor on the SIPG penalty |
| `[numerics] kv_eta` | 0 (off) | Kelvin-Voigt damping over every element (theory T2.4), with the rupture driver's default scaling. Its other scalings (`kv_scale`, `kv_length`) are not wave-deck keys: no gate of this driver runs them |
| `[time] tfinal` | required | end time $T$ (s) |
| `[time] dt_max` | required | $\Delta t_{\max}$ of theory (T4.1) (s) |
| `[output] output_dir` | required | reserved for the outputs of later phases (stations, surface output); no file is written there yet |
| `[initial_condition] kind` | absent = start at rest | `"box_sine"`: theory (T5.1) |
| `[initial_condition] amplitude_m` | required with `kind` | $\mathbf a$ of theory (T5.1), three numbers (m) |
| `[[source.point]]` | absent = no source | one table per point source; keys in the [point-source doc](point-source.md), section 2 |

Refused with a message: `[friction]`, `[stress]`, `[nucleation]`, `[fault_geometry]`, `[hypocenter]`, `[pore_pressure]`, `[stress_region]`, `[prestress_depth_table]`, `[fault_tip_lock]`, `[rheology]`, `[velocity]`, `[meta] law`, `[boundary] fault_attr`, `[material] kind = "sidecar_hdf5"` (the 3-D table comes with phase W6) and `"halfspace_across_fault"`.

### 2.2 Command line

Parsed in [`main` · `wave_prop_driver.cpp:105`](../../../../drivers/wave_prop_driver.cpp#L105).

| Key | Default | Meaning |
|---|---|---|
| `--config` | required | the deck |
| `--mesh`, `--order`, `--tfinal` | the deck's | replace the deck's value |
| `--max-steps` | 0 = no limit | stop after this many steps |
| `--log-every` | 100 | steps between log lines |
| `--device`, `--device-id` | `cpu`, -1 | MFEM device (`cpu`, `cuda`, `debug`) and GPU number |
| `--matrix-free` | 1 | 1: matrix-free product, orders 1 to 6, host or device. 0: assembled matrices, orders 1 to 4, host only |
| `--mf-layout`, `--mf-shared-optin` | `auto`, 0 | kernel layout of the matrix-free product (as the rupture driver) |
| `--dump-final PATH` | off | write each rank's final $U$ and $\dot U$ to `PATH.r<rank>` (for the tests) |
| `--commit SHA` | environment variable `SEAS_COMMIT`, else "not given" | the commit named in the log's second line. The driver does not look it up itself; job scripts pass `git rev-parse HEAD` after their clean-tree guard |

## 3. Functions

### 3.1 `LoadWaveDeck`

[`LoadWaveDeck` · `wave_deck.hpp:92`](../../../../wave/wave_deck.hpp#L92)

- Reads a wave deck and returns the shared loader's configuration plus the deck's own tree.
- **In:** path of the deck. **Out:** `WaveDeck` = configuration (`cfg`), the deck as written (`root`), and a boundary attribute that no list of the deck holds (`placeholder_fault_attr`).
- Why the placeholders: the shared deck loader (`spatial/code/spatial_friction.cpp`, used by the rupture drivers and not edited) stops when a deck has no friction law, no `[stress]`, no `[pore_pressure]`, no `[velocity]` or no fault attribute. A copy of the wave deck gets these entries, describing a fault that the mesh does not have. Nothing reads them afterwards: the operator is built without a fault setup, and the driver checks that no mesh face carries the placeholder attribute (3.2). Decision D-09.
- The copy goes to the loader as text. To make sure the loader sees exactly the numbers of the file, the text is parsed once more and compared with the copy, value for value ([`back == full` · `wave_deck.hpp:177`](../../../../wave/wave_deck.hpp#L177)).

```text
root = parse(deck file)
for each fault table (friction, stress, nucleation, ...): stop if root has it
stop if root has a table outside WaveDeckTables() or a table has an unknown key
stop if a required key is missing ([mesh] path and order, [output] output_dir, ...)
full = root
full.meta.law = "slip_weakening";  full.friction.slip_weakening = {}
full.stress = constant tensor, six zeros;  full.pore_pressure = {}
full.velocity.use_sidecar = false
full.boundary.fault_attr = 1 + largest attribute in natural_attrs and absorbing_attrs
remove full.initial_condition
text = full written as TOML with 17 digits
stop unless parse(text) == full
cfg = ParseSpatialFrictionConfigString(text)
```

The stable constants of the step rule sit in the same header: [`kWaveCeig` · `wave_deck.hpp:57`](../../../../wave/wave_deck.hpp#L57) (the values of the rupture driver and of the order benchmark; a third copy, because the rupture driver is not edited. Open point 5.3).

### 3.2 `main` of the driver

[`main` · `wave_prop_driver.cpp:105`](../../../../drivers/wave_prop_driver.cpp#L105)

- **In:** deck and command line (section 2). **Out:** the log; with `--dump-final` the final state.
- Implements theory (T2.1), (T3.2) to (T3.6) through the operator and MFEM's solver, and (T4.1).

```text
device = Device(--device)                       # before any mesh or vector
deck = LoadWaveDeck(--config)                    # 3.1
stop unless material kind is constant or depth_profile_1d; check its keys
mat = BuildNitscheDeckMaterial(deck.cfg)
smesh = Mesh(path); stop unless 3-D and all tetrahedra
for each boundary attribute a of smesh:
    stop unless a is in natural_attrs or absorbing_attrs
pmesh = ParMesh(MPI_COMM_WORLD, smesh)           # MFEM's own cut
stop if an element has vertices on both sides of a material jump
op = NitscheWaveOperator(pmesh, p, mat, bc, fault = none); stop if op has a fault
dt = min(ComputeMaxDt(op.Sample(), pmesh, p, cfl * C(p)), dt_max);  op.SetTimeStep(dt)
if kv_eta > 0: op.SetKelvinVoigt(...)            # every element
op.SetMatrixFree(--matrix-free)
if the deck has [[source.point]]: build the load, op.SetPointSources   # point-source doc 3.3
N = ceil(tfinal/dt), at most --max-steps
U = 0 or box-sine (3.3); Ud = 0; t = 0
ode = CentralDifferenceSolver; ode.Init(op)
for s = 1..N:
    ode.Step(U, Ud, t, dt)
    every --log-every steps and at s = N: print |U|, |Ud|; stop if not finite
stop if a device with --matrix-free 1 did not run the device step
print time of step 1, time per later step, "device step: yes/no"
if --dump-final: write U, Ud of this rank
```

Where the steps are in the code:

- material: [`BuildNitscheDeckMaterial(cfg)` · `wave_prop_driver.cpp:235`](../../../../drivers/wave_prop_driver.cpp#L235), defined at [`BuildNitscheDeckMaterial` · `nitsche_deck_fields.hpp:101`](../../../../dynamic/nitsche_deck_fields.hpp#L101);
- boundary check: [`is in neither` · `wave_prop_driver.cpp:261`](../../../../drivers/wave_prop_driver.cpp#L261);
- material jumps on mesh faces (theory T2.3): [`CountElementsAcrossJumps` · `wave_prop_driver.cpp:272`](../../../../drivers/wave_prop_driver.cpp#L272);
- operator: [`NitscheWaveOperator op` · `wave_prop_driver.cpp:289`](../../../../drivers/wave_prop_driver.cpp#L289), constructor at [`NitscheWaveOperator(ParMesh &mesh` · `nitsche_wave_operator.hpp:299`](../../../../domain/nitsche_wave_operator.hpp#L299);
- step size (theory T4.1): [`ComputeMaxDt(op` · `wave_prop_driver.cpp:291`](../../../../drivers/wave_prop_driver.cpp#L291), defined at [`ComputeMaxDt` · `nitsche_cfl.hpp:69`](../../../../solver/nitsche_cfl.hpp#L69);
- loop (theory T3.5): [`ode.Step` · `wave_prop_driver.cpp:419`](../../../../drivers/wave_prop_driver.cpp#L419).

What the operator does inside a step, for reference (existing code; phase W1 changed none of it, phase W2 added the source term, see the point-source doc 3.2):

- [`ImplicitSolve` · `nitsche_wave_operator.hpp:414`](../../../../domain/nitsche_wave_operator.hpp#L414) is called once per step by MFEM's `NewmarkSolver::Step` with $U^{n+1}$ and $V^\ast$ of theory (T3.2), (T3.3);
- [`StepAcceleration_` · `nitsche_wave_operator.hpp:1522`](../../../../domain/nitsche_wave_operator.hpp#L1522) solves theory (T3.5) with the inverse of $M + \tfrac12\Delta t\,C$ per element;
- [`UseDeviceStep_` · `nitsche_wave_operator.hpp:1550`](../../../../domain/nitsche_wave_operator.hpp#L1550) turns on the device step when a device is enabled and the product is matrix-free. It refuses prescribed-displacement walls, which a wave deck cannot have.

### 3.3 `ProjectBoxSine`

[`ProjectBoxSine` · `wave_initial_field.hpp:26`](../../../../wave/wave_initial_field.hpp#L26)

- Projects the start field of theory (T5.1) on the operator's space.
- **In:** the space, the amplitude $\mathbf a$. **Out:** the vector $U^0$.

```text
lo, hi = bounding box of the mesh over all ranks
u0(x) = a * sin(pi (x - lo_x)/L_x) * sin(pi (y - lo_y)/L_y) * sin(pi (z - lo_z)/L_z)
U = nodal values of u0
```

### 3.4 The gate helper `seas_test_wave_prop` and the gate script

- [`WriteMesh` · `test_wave_prop.cpp:128`](../../../../tests/verification/test_wave_prop.cpp#L128): a box $[-L, L]^2 \times [-L, 0]$ of $2N \times 2N \times N$ hexahedra, 24 tetrahedra each; attribute 1 on the top face, 5 on the other five (the tags of the SeisSol mesh). **In:** `--n N` (2), `--half-width L` (30 000 m). **Out:** an MFEM mesh file.
- [`Reference` · `test_wave_prop.cpp:164`](../../../../tests/verification/test_wave_prop.cpp#L164): the hand loop. It builds the operator itself, without `LoadWaveDeck` (it reads the few numbers it needs straight from the deck, including `kv_eta` and the layers of a layered material, and holds its own copy of $C(p)$), and writes out theory (T3.2) to (T3.6) operation for operation, as MFEM's `NewmarkSolver::Step` does. **In:** deck, mesh, order, steps. **Out:** `PATH.r<rank>`.

```text
a = op.Mult(x, v)                               # (T3.6)
repeat steps times:
    x += dt v;  x += dt^2/2 a;  v += dt/2 a     # (T3.2), (T3.3)
    a = op.ImplicitSolve(0, dt/2, x, v)         # (T3.5)
    v += dt/2 a;  t += dt                       # (T3.4)
```

- [`Compare` · `test_wave_prop.cpp:293`](../../../../tests/verification/test_wave_prop.cpp#L293): two dumps, rank by rank. `--tol 0`: every byte equal and the fields not zero. `--tol X`: $\lVert A - B\rVert \le X\,\lVert A\rVert$ for $U$ and for $\dot U$.
- The helper's modes `--source-checks` and `--compare-load` and the W2 gates of the script are described in the point-source doc, sections 3.5 and 4 (U1 to U5, S-1, S-1r, GD1). `Reference` reads `[[source.point]]` tables itself and starts from rest when the deck has no `[initial_condition]`.
- The gate script [`pair()` · `run_wave_prop_gates.sh:75`](../../../../tests/verification/run_wave_prop_gates.sh#L75) (`make test-wave-prop`) runs the gates of section 4 on the box of `wave/configs/w1_box.toml`; `pair` runs the driver and the hand loop on one deck and compares them. Each program run has a time limit (`W1_TIMEOUT`, 300 s), so a run that hangs fails its gate.

## 4. Tests and what they showed

All in the cloud container on 12-04 (host CPU; the "debug" device is MFEM's device emulation on the host, not a GPU). Box of 768 tetrahedra; 40 steps unless said; `cfl` 0.9 without damping. Outputs in `/mnt/project-files/cvmsi-wave-propagation/w1-review/`: `gates.out` (58 PASS lines, 0 FAIL), `d2.out`, `extra.out`. The runs were made on the uncommitted tree of this change; their logs name it as the base commit plus the md5 of the code diff (the package README gives both).

| Test | What | Result | Source |
|---|---|---|---|
| D-1 | driver against the hand loop, $U$ and $\dot U$ byte for byte; matrix-free at orders 2 and 5, assembled at order 2; 1, 2 and 4 ranks | 9 of 9 pass: 0 differing values (23 040 dofs at order 2, 129 024 at order 5); the log names the commit it was given | `gates.out`, lines "D-1 " |
| D-1r | a deck with `[friction]`, `[stress]`, `[nucleation]`, an unknown table, without `[mesh] order`, and a mesh attribute in no boundary list each stop the driver with its message | 6 of 6 pass | `gates.out`, lines "D-1r" |
| D-1k | with Kelvin-Voigt damping (`kv_eta` 0.1, `cfl` 0.5): driver against hand loop byte for byte (matrix-free orders 2 and 5, assembled order 2; 1 and 2 ranks); debug device against host (orders 2 and 5; 1 and 2 ranks) | 6 of 6 byte-equal; device against host 4 of 4, largest difference $\dot U$ $8.3\times10^{-14}$ | `gates.out`, lines "D-1k" |
| D-1m | layered material (two layers, jump at 15 km on a mesh surface): driver against hand loop byte for byte, order 2, 1 and 2 ranks; a jump at 10 km (inside 256 elements) and a layer without `interp` stop the driver | 2 of 2 byte-equal; 2 of 2 refusals | `gates.out`, lines "D-1m", "layered" |
| GD0 | debug device against host, both matrix-free, orders 2 and 5, 1, 2 and 4 ranks; needs relative difference $\le 10^{-12}$ and the log line "device step: yes" | 6 of 6 pass. Largest difference: $U$ $1.9\times10^{-15}$, $\dot U$ $8.6\times10^{-14}$ at order 2 and $6.4\times10^{-13}$ at order 5 | `gates.out`, lines "GD0" |
| D-2 | (phase W1) the existing tests of the wave operator still pass: W1 edited no existing source or header (it added files and Makefile rules only; phase W2 edits two headers, see the point-source doc, section 4) | `make test-nitsche-p3`: 32 of 32 pass on 1 rank, 18 of 18 on 2 ranks (16 min 48 s) | `d2.out` |
| Extra 1 | matrix-free against assembled product, order 2, 1 rank, 40 steps (two driver dumps) | relative difference $U$ $4.2\times10^{-14}$, $\dot U$ $1.7\times10^{-13}$ | `extra.out` |
| Extra 2 | the box at order 5 to the deck's end time (20 s), 1 rank, host: the state stays finite and the motion leaves through the walls | 2 319 steps of 8.63 ms to 20.008 s; $\lVert U\rVert$ falls from 84.9 to 4.97, $\lVert\dot U\rVert$ ends at 3.80; 53 ms per step | `extra.out` |
| Extra 3 | the run of Extra 2 on the debug device against the host run, at the end (2 319 steps) | relative difference $U$ $2.3\times10^{-14}$, $\dot U$ $2.8\times10^{-12}$ (not a gate; above the $10^{-12}$ of the 40-step gate; see below) | `extra.out` |
| Extra 4 | damping `kv_eta` 0.1 at `cfl` 0.9, orders 2 and 5, 1 rank, 40 steps | unstable: $\lVert U\rVert$ reaches $2.4\times10^{14}$ (order 2) and $4.1\times10^{17}$ (order 5) | `extra.out` |
| Extra 5 | damping `kv_eta` 0.1 at `cfl` 0.5, order 5, 1 rank, to 20 s | bounded: 4 173 steps, $\lVert U\rVert$ falls from 84.9 to 4.88 | `extra.out` |

- D-1 shows that the driver's path (deck loader, placeholders, MFEM's solver) gives the same numbers as an operator built by hand and stepped by hand. Both sides use the same operator code, so D-1 does not test the operator itself; the tests of the order benchmark and the existing Nitsche tests do that. The plan words D-1 as "the hand loop of test_nitsche_p3"; it is built here as the same loop in a new helper (decision D-13).
- GD0 at order 5 passes with a factor 1.6 to spare on $\dot U$ after 40 steps. Over the full run (Extra 3) the relative difference of $\dot U$ is $2.8\times10^{-12}$, but the absolute difference has not grown: $6.45\times10^{-13} \times 20.08 = 1.30\times10^{-11}$ m/s after 40 steps and $2.79\times10^{-12} \times 3.80 = 1.06\times10^{-11}$ m/s after 2 319 (norms over all dofs). The relative value rose because $\lVert\dot U\rVert$ fell 5.3 times. Reading, not proven: round-off between the host and the device form of the same kernels. A device gate for long runs needs a tolerance set for a decaying field (open point 5.2).
- **Damping needs a smaller step.** With `kv_eta` 0.1 and `cfl` 0.9 this box grows without bound (Extra 4). With `cfl` 0.5, the value of the rupture decks with damping, it stays bounded over the full run at order 5 (Extra 5). That is one box and one `kv_eta`; where the limit lies between 0.5 and 0.9 is not measured (the independent review estimates about 0.49 at order 5, which Extra 5 does not confirm on this box but does not rule out on another mesh). The constants $C(p)$ are measured without damping (theory T3.3, last point). The driver checks only that the state is finite at its log lines (open point 5.7).

## 5. Open points

1. **No GPU run yet.** GD0 (and GD1 of phase W2) used MFEM's debug device on the host. A run on a real GPU needs a Horizon clone of this branch and a job, each on Andy's words (point-source doc, open point 1). The job is written: `jobs/horizon/h_w2_build.sbatch` (build only by default; with `RUN_GPU=1` the GPU run [`gpu_pair` · `h_w2_build.sbatch:133`](../../../../jobs/horizon/h_w2_build.sbatch#L133), gate GD0c); not run yet.
2. **Device against host over a long run:** relative $2.8\times10^{-12}$ in $\dot U$ after 2 319 steps at order 5, absolute about $1\times10^{-11}$ m/s as after 40 steps (Extra 3). The tolerance of a long-run device gate (phase W2, GD1) has to be set from such a measurement, not from the 40-step gate.
3. **Four copies of $C(p)$** (rupture driver, order benchmark test, `wave_deck.hpp`, the gate helper). Gate D-1 fails if the driver's and the helper's differ; nothing checks them against the other two. One shared header would need an edit of the rupture driver, which this part leaves alone; it fits phase K5 (decision D-11).
4. **Every rank reads the whole mesh.** For the 6 million tetrahedra of the Manhattan Beach mesh the rupture driver's "rank 0 reads and sends the parts" set-up will be needed; it comes with the first large run (phase W6).
5. **The 3-D material table** (`sidecar_hdf5`) is refused until phase W6.
6. **No output besides the log.** Stations, the peak map and snapshots come with later phases.
7. **Stable step with damping.** The driver takes the deck's `cfl` as typed, also with `kv_eta` > 0, where the stable fraction is lower (section 4). No deck of this part turns damping on. Before a wave deck does, the limit has to be measured for its order and `kv_eta` (power iteration with the damping term, as phase K2 did without it), so that the driver can refuse an unstable pair.

## 6. Where it lives

- Driver `drivers/wave_prop_driver.cpp`; headers `wave/wave_deck.hpp`, `wave/wave_initial_field.hpp`; deck `wave/configs/w1_box.toml`. The source: point-source doc, section 6.
- Tests `tests/verification/test_wave_prop.cpp`, `tests/verification/run_wave_prop_gates.sh`; Makefile targets `seas_wave_prop_driver`, `seas_test_wave_prop`, `test-wave-prop`.
- Plan: wave plan rev7, section 5.4 and phase W1 (`/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`). Review package: `/mnt/project-files/cvmsi-wave-propagation/w1-review/`.
