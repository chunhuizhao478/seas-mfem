---
title: "CVM-SI wave propagation: decision log"
feature: cvmsi-wave
branch: scec-wave-propagation
updated: 2026-12-04
---

# CVM-SI wave propagation: decision log

One entry per decision, newest at the bottom, never edited after the fact: a changed decision gets a new entry that names the one it supersedes. Times are PST.

Each entry: **Decision** (what was chosen), **Why**, **Alternatives** (and why not), **Decided by** (Andy's words, or "thread" for a choice inside an approved plan), **Code** (commit), **Doc** (section that explains it), **Status**.

The log starts with the order benchmark (K4); D-01 is the plan-level entry it rests on. Sources for this first fill: project memory notes `seas-mfem-cvmsi-wave-*` and the result and review folders under `/mnt/project-files/cvmsi-wave-propagation/`.

---

### D-01 · 2026-11-28 · Wave plan rev7: general-order matrix-free, GPU first

- **Decision:** build the matrix-free wave operator for orders 1 to 6, GPU first (Horizon) with the CPU path kept (Vista); benchmark the orders before choosing one (phase K4).
- **Why:** Andy's direction after the cost estimate of 11-28; the order that is cheapest for a given accuracy is to be measured, not assumed.
- **Alternatives:** stay at p ≤ 4 with assembled blocks (memory per tet grows too fast); CPU first (not wanted).
- **Decided by:** Andy, 11-28 4:51 pm ("then can we implement GPU version directly", "let's not use CPU for this"), and 11-28 10:12 pm "approve the plan rev7" (both in project memory note `seas-mfem-cvmsi-wave-propagation`, entries of 11-28).
- **Code:** fe9a7e85 onward. **Doc:** wave plan rev7. **Status:** active.

### D-02 · 2026-11-30 · Benchmark design: step cost on a walled box, error on a periodic cube

- **Decision:** measure the cost of a step on a box with absorbing walls on the target device, and the error per period on a periodic cube with a plane S wave on the host.
- **Why:** on a box with exact wall data the walls feed the exact wave back in and the error stops growing (measured: 5 against 20 periods, comment at `BenchPeriodicMF`); in a periodic cube the error grows with distance, which is what a long run sees. The error does not depend on the device, so it is run once on the host.
- **Alternatives:** error on the walled box (does not grow, see above); error on the GPU too (same numbers, costs GPU time).
- **Decided by:** thread, inside plan rev7 phase K4; committed 11-30 10:01 pm (3d5be583) after the independent review (`k4-review/README.md`) and Andy's approval of that commit (project memory note `seas-mfem-cvmsi-wave-history`).
- **Code:** 3d5be583. **Doc:** implementation/order-benchmark.md 3.2, 3.3; theory/order-benchmark.md T3. **Status:** active.

### D-03 · 2026-12-01 · Order for the wave runs: p = 4 recommended

- **Decision:** none yet. Recommendation: p = 4.
- **Why:** p4 is the cheapest order on the GPU at both targets (1e-3 and 1e-4 per period); p1 and p2 lose the wave; p3 cannot reach 1e-4; p5 and p6 need fewer dofs but their GPU kernels cost 2.4 to 3.4 times more per dof-step (Horizon job 115037, Vista job 1186540, `k4-job-1186540/README.md`).
- **Alternatives:** p5 (cheapest on the CPU at 1e-4; would win on the GPU if its kernel ran at the p4 rate); p3 (close at 1e-3 only).
- **Decided by:** open; recommended to Andy 12-01.
- **Code:** none. **Doc:** implementation/order-benchmark.md 4. **Status:** open: Andy's choice.

### D-04 · 2026-12-01 · 144-rank excess on Vista: use the ideal CPU time, measure the cause

- **Decision:** the CPU column of the cost table uses the ideal time (1-rank cost over 144 cores), and the cause of the excess is measured with a diagnostic job before any job script is changed. The bound-against-unbound test carries a gate (a bound run must print one core per rank) and a reading rule fixed before the run.
- **Why:** 144-rank steps took 10 to 23 ms more than the ideal time at every order (job 1186540). Job 1187470 showed the excess is waiting in MPI, with every rank free to run on all 144 cores. `/usr/local/bin/ibrun` on Vista (read 12-02) sets `--bind-to none` when called with `-n`/`-o` and is expected to bind ranks when called plain (read from the script text, not measured yet). That unbound ranks are the cause is a reading until job 1188823 has run.
- **Alternatives:** change the benchmark job to plain `ibrun` at once (unproven; a premature edit was reverted); blame the missing knem device (ruled out: same stalls under smsc=cma, ob1+sm and pml=ucx, job 1187470).
- **Decided by:** Andy, 12-01 3:51 pm "let's investigate the cause"; 12-01 "approve the K4 Vista diagnostic commit"; 12-02 10:17 am "approve the K4 Vista bind test commit" (ask quoted in `k4-vista-diag-review/README.md` and `k4-vista-bind-review/README.md`; approvals in project memory note `seas-mfem-cvmsi-wave-k4-state`).
- **Code:** d5a0208d, f6b539c8. **Doc:** implementation/order-benchmark.md 3.2, 3.6; theory/order-benchmark.md T6. **Status:** open: result of job 1188823.

### D-05 · 2026-12-02 · Cost table counts vector dofs: factor 3 corrected

- **Decision:** the cost per cubic wavelength is $3\,n_\lambda^3 \times S \times \tau$; the table of 12-01 used $n_\lambda^3$ and was 3 times too low in every node-hour value. Corrected in `k4-job-1186540/README.md` and `cost.py`.
- **Why:** the time per dof-step $\tau$ is per vector dof (three per node); found while deriving theory (T2.4) and (T4.3). The ranking of the orders and the nodes per wavelength do not change.
- **Alternatives:** none.
- **Decided by:** thread (correction of an error; reported to Andy 12-02).
- **Code:** none (result files). **Doc:** theory/order-benchmark.md T2.4, T4.3; implementation/order-benchmark.md 3.4, 4. **Status:** active.

### D-06 · 2026-12-03 · Full-node Vista runs are launched bound (plain ibrun), with a gate

- **Decision:** in the Vista benchmark job, a run on all tasks of the job goes through plain `ibrun`; each `BENCH step` block of such a step run must print one core per rank with all cores distinct, or the run fails. Runs on fewer ranks keep `ibrun -n N -o 0`. `STEP_ONLY=1` reruns the step table alone. This closes the open point of D-04.
- **Why:** job 1188823 (f6b539c8, i617-011): bound 144-rank steps take 0.66 to 0.73 ms at p1 and 22.2 ms at p4; unbound 6.8 to 32 ms and 25.7 to 38.7 ms; the empty barrier is 1e-5 s bound and up to 0.037 s unbound (`k4-vista-bind-1188823/README.md`). The rule fixed before the run is met in 3 of 4 cases; at p4 the unbound runs are 1.16 to 1.74 times the smallest, under its 2 times. The test cannot separate binding from socket placement; plain `ibrun` gives both.
- **Alternatives:** `MY_MPIRUN_OPTIONS` with an explicit `--bind-to core` under `ibrun -n` (untested; plain ibrun is TACC's default and is measured); leaving two cores free (142 unbound ranks still stall, same job).
- **Decided by:** thread, as the consequence of D-04 (Andy 12-01 3:51 pm "let's investigate the cause", `k4-vista-diag-review/README.md`); the commit needs his approval.
- **Code:** the commit of this entry. **Doc:** implementation/order-benchmark.md 3.5, 4, 5. **Status:** active; the bound step table for p1 to p6 is still to be measured.

### D-07 · 2026-12-04 · Bound step table measured; closes the open point of D-06

- **Decision:** none new. The measurement left open in D-06 is done: the bound 144-rank step table for p1 to p6.
- **Why:** Vista job 1192180 (8163ffec, i614-011): bound steps are 1.06 to 1.24 times the ideal time at p1 and p3 to p6; p2 was 2.46 times in its one run, not explained (`k4-vista-bound-step-1192180/README.md`).
- **Alternatives:** none.
- **Decided by:** Andy, 12-03 6:48 pm "submit the K4 Vista bound step table" (project memory note `seas-mfem-cvmsi-wave-k4-state`).
- **Code:** 8163ffec. **Doc:** implementation/order-benchmark.md 4, 5. **Status:** active; D-06 stays active with its open point closed here.

### D-08 · 2026-12-04 · The wave runs target order 5

- **Decision:** the wave phases W1 to W7 are built and run at polynomial order $p = 5$, the order of the SeisSol reference run (SeisSol "order 6" counts the convergence order, which is polynomial degree 5). This closes the open choice of D-03, whose recommendation was $p = 4$.
- **Why:** Andy's choice: the same order as SeisSol, so that the two codes are compared like for like on the Manhattan Beach case. Cost of the choice, from the K4 tables (implementation/order-benchmark.md, section 4; node-hours per cubic wavelength and period, ratios of the rounded table values): on a GPU node order 5 costs about 2.3 times order 4 at the target 1e-3 per period (4.3e-7 against 1.9e-7) and about 1.1 times at 1e-4 (1.1e-6 against 9.8e-7); on a CPU node 1.4 times at 1e-3 (1.46e-6 against 1.04e-6) and 0.69 times at 1e-4 (3.68e-6 against 5.30e-6).
- **Alternatives:** $p = 4$ (cheapest on the GPU at both targets and on the CPU at 1e-3; D-03); $p = 6$ (needs the opt-in shared-memory layout with damping on the GPU).
- **Decided by:** Andy, 12-04 10:05 am PST: "we should target on the same order SeisSol uses, p5" (project memory note `seas-mfem-cvmsi-wave-k4-state`).
- **Code:** `wave/configs/w1_box.toml` (`order = 5`); the gates of W1 run orders 2 and 5. **Doc:** implementation/wave-driver.md 4. **Status:** active.

### D-09 · 2026-12-04 · The wave deck goes through the shared loader with placeholders for the fault

- **Decision:** `LoadWaveDeck` refuses the fault's tables in a wave deck, then hands the shared deck loader a completed copy with placeholder entries for what that loader insists on (`[meta] law`, an empty `[friction.slip_weakening]`, a zero `[stress]`, `[pore_pressure]`, `[velocity] use_sidecar = false`, a fault attribute that no boundary list holds). The copy is written as text, parsed again and compared with the tree before it is used.
- **Why:** plan rev7, section 5.4, asks for both "reads the same deck format" and "refuses `[friction]`, `[stress]`, `[nucleation]`", and "the rupture driver is not edited". The shared loader (`spatial/code/spatial_friction.cpp`) stops without those tables (found when writing W1; the plan did not see it). The placeholders keep one parser for mesh, material, numerics, time and boundary, and leave the loader and every rupture run untouched. They are never read: the operator gets no fault setup, and the driver stops if a mesh face carries the placeholder attribute.
- **Alternatives:** (a) a "no fault" switch in the shared loader: cleaner to read, but edits a file every rupture driver compiles, and touches about ten checks spread over 1 000 lines; a candidate for phase K5. (b) a second parser for the wave deck's material tables: duplicates the layered-material parsing.
- **Decided by:** thread (implementation detail inside the approved plan); flagged for Andy with the W1 commit request.
- **Code:** the commit of this entry (`wave/wave_deck.hpp`). **Doc:** implementation/wave-driver.md 3.1. **Status:** active.

### D-10 · 2026-12-04 · W1 scope: matrix-free by default, two material kinds, every rank reads the mesh

- **Decision:** in `seas_wave_prop_driver` (a) `--matrix-free` defaults to 1; the assembled product stays available with `--matrix-free 0` up to order 4 on the host; (b) W1 takes the constant and the layered material and refuses the 3-D table until phase W6; (c) every rank reads the mesh file and MFEM cuts it; (d) damping takes `kv_eta` only, with the rupture driver's default scaling; `kv_scale` and `kv_length` are not wave-deck keys.
- **Why:** (a) order 5 exists only matrix-free, and it is the path K4 measured; the driver is new, so no earlier run changes. (b) the table's set-up code (frame, shared memory per node) lives inside the rupture driver's `main`; copying it now would add code that no W1 gate runs. (c) is the simplest correct set-up for the small gate meshes. (d) no gate of this driver runs the other scalings (independent review, re-check of 12-04).
- **Alternatives:** (a) default 0 as in the rupture driver (would make the default refuse the target order); (b) copy the table set-up now; (c) the rupture driver's "rank 0 reads and sends the parts" set-up now.
- **Decided by:** thread (implementation detail); flagged for Andy with the W1 commit request.
- **Code:** the commit of this entry (`drivers/wave_prop_driver.cpp`). **Doc:** implementation/wave-driver.md 2.2, 5. **Status:** active; (b) and (c) are revisited in phase W6.

### D-11 · 2026-12-04 · The constants C(p) get a copy in the wave driver's header

- **Decision:** `kWaveCeig` in `wave/wave_deck.hpp` repeats the six constants of the step rule. With the rupture driver's `kCeig`, the benchmark test's `kCtable` and the gate helper's own copy this makes four.
- **Why:** the rupture driver's table sits in that file's anonymous namespace, and the plan leaves the rupture driver unedited. Gate D-1 fails if the driver's and the helper's copies differ; nothing checks them against the other two (found by the independent review, `/mnt/project-files/reviews/cvmsi-w1-wave-driver-review-2026-12-04.md`).
- **Alternatives:** one shared header included by all four: the right end state, but it edits the rupture driver and the benchmark test; planned with the port to the rupture branches (phase K5).
- **Decided by:** thread (implementation detail); flagged for Andy with the W1 commit request.
- **Code:** the commit of this entry. **Doc:** implementation/wave-driver.md 3.1, 5. **Status:** active until K5.

### D-12 · 2026-12-04 · A start displacement as a deck table

- **Decision:** the wave deck gets the table `[initial_condition]` with one kind, `"box_sine"` (theory/wave-driver.md T5.1). Without the table a run starts at rest.
- **Why:** gate D-1 of plan rev7 needs "a fault-free box with initial displacement", and W1 has no source. A deck table keeps the gate on the driver's normal path (deck, loader, loop) with no test-only switch in the code.
- **Alternatives:** a command-line flag for the test field; a test that links the driver's code as a library.
- **Decided by:** thread (implementation detail); flagged for Andy with the W1 commit request.
- **Code:** the commit of this entry (`wave/wave_initial_field.hpp`). **Doc:** implementation/wave-driver.md 2.1, 3.3. **Status:** active.

### D-13 · 2026-12-04 · Gate D-1 is built with the hand loop in a new helper

- **Decision:** gate D-1 compares the driver's final state with a hand loop in `seas_test_wave_prop --reference`, which repeats the loop of `TestVerletPin` in `seas_test_nitsche_p3` operation for operation on an operator it builds itself, without the driver's deck loader.
- **Why:** plan rev7 words the gate as "the same U bit for bit as the hand loop of test_nitsche_p3". That loop lives inside a test function with its own box, its own walls (prescribed displacement) and no deck; the driver cannot run that case (a wave deck has free-surface and absorbing walls only). The helper keeps the loop and takes the driver's deck and mesh. `seas_test_nitsche_p3` itself still shows that this loop equals MFEM's solver bit for bit (T-09(d), gate D-2).
- **Alternatives:** add a deck mode to `seas_test_nitsche_p3` (edits an existing test, against gate D-2's "unchanged").
- **Decided by:** thread; it changes how a plan gate is built, so it needs Andy's acceptance with the W1 commit request (open).
- **Code:** the commit of this entry (`tests/verification/test_wave_prop.cpp`). **Doc:** implementation/wave-driver.md 3.4, 4. **Status:** open: Andy's acceptance.
