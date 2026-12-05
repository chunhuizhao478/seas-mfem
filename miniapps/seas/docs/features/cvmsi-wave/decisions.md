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

### D-14 · 2026-12-04 · Moment from magnitude with the constant 9.1; a comparison with another code passes the moment itself

- **Decision:** the source tool computes $M_0 = 10^{1.5 M_w + 9.1}$ N m (the IASPEI standard form). It also takes the moment directly (`--m0`, N m), and a catalogue tensor carries its own. For the cross-check with SeisSol (phase W7) the moment is read in N m from that run's source file and passed with `--m0`.
- **Why:** plan rev7 (2.1) uses 9.1. The paper of Hanks and Kanamori gives 9.05, a factor 1.122 (12 %) in $M_0$; codes use one or the other (found by the independent review of the theory note, `/mnt/project-files/reviews/cvmsi-w2-point-source-theory-review-2026-12-04.md`). Two codes given the same $M_w$ could then differ by 12 % in amplitude for no physical reason.
- **Alternatives:** 9.05 as default (differs from the plan and from the SeisSol deck's own tool, whose constant is not read yet); a `--mw-constant` switch (one more way to get it wrong).
- **Decided by:** thread, inside plan rev7; flagged for Andy with the W2 commit request.
- **Code:** the commit of this entry (`scripts/wave/make_source.py`). **Doc:** theory/point-source.md T1.1; implementation/point-source.md 2.2, 5. **Status:** active.

### D-15 · 2026-12-04 · The point search of the station writer moves to a shared header

- **Decision:** the test "which tetrahedra hold this point" moves, unchanged, from `dynamic/body_station_writer.hpp` to `dynamic/tet_point_search.hpp`; the station writer and the point-source load both call it.
- **Why:** plan rev7, section 5.2, asks for it, so that a source and a station at the same point are held by the same elements. This is the first edit of a file the rupture driver compiles since W1 (which edited none). Measured: the writer's unit test passes on 1, 2 and 3 ranks (11 of 11 each), and its station files are byte for byte those of a build with the old header (implementation/point-source.md, section 4, Extra 2).
- **Alternatives:** call the writer's static function from the source load and repeat its bounding-box test there (no edit of the writer, but two copies of the test that could drift apart).
- **Decided by:** thread, as plan rev7 section 5.2 words it; flagged for Andy with the W2 commit request because it touches rupture code.
- **Code:** the commit of this entry. **Doc:** implementation/point-source.md 3.6. **Status:** active.

### D-16 · 2026-12-04 · Shape of the source load and of its deck table

- **Decision:** (a) `PointSourceLoad` stores its entries per loaded unknown (unknown, then its list of source and value) and `Add` is one loop over those unknowns, the same loop on the host and on the device; (b) every key of `[[source.point]]` is required, `stf` has no default, and $t_0 \ge 0$; (c) the Brune function is evaluated by its power series for $\omega_c\tau < 1$ and by its formula above.
- **Why:** (a) plan rev7 words the device form as "a short list of entries added in one forall". With two sources in one element a loop over entries writes one unknown from two iterations, a race on a GPU; a loop over unknowns writes each once, for any number of sources. (b) plan rev7 (deck sketch, "typed, no default"); a source that starts before $t = 0$ would break the start from rest (theory T7.2). (c) the formula forms the small number $w^2/2$ from numbers near 1: its relative error is $7\times10^{-13}$ at $w = 10^{-4}$ and $2\times10^{-8}$ at $w = 10^{-8}$, also in the form with `expm1` that the first draft used (measured by the independent review of the code and repeated here against 50-digit arithmetic). The first steps of a run have $w$ of that size. The series is accurate to about $10^{-15}$ (a few units in the last place) for every $w < 1$ (at most $7.8\times10^{-16}$ over 50 000 values, independent review).
- **Alternatives:** (a) one loop per source (fine for one source, slow for a rupture of thousands of points); (b) defaults for `t0` and `stf`.
- **Decided by:** thread (implementation detail inside plan rev7); flagged for Andy with the W2 commit request.
- **Code:** the commit of this entry (`domain/point_source_load.hpp`, `wave/wave_deck.hpp`). **Doc:** implementation/point-source.md 2.1, 3.2. **Status:** active.

### D-17 · 2026-12-04 · How the W2 gates are built

- **Decision:** (a) gate U4 ("no source: acceleration bit-identical to before") is the W1 gates run through the changed operator, plus a one-off comparison of the 53 state files they write with those written by the binaries of commit 45df6dff, byte for byte; (b) two gates are added to the plan's list: S-1 (driver with two sources against the hand loop, byte for byte) and S-1r (six refusals); (c) GD1 runs on MFEM's debug device, as the plan words it, and compares the state after 40 steps (the plan says "acceleration").
- **Why:** (a) the gate script has no old binary to compare with, so the "before" side can only be a recorded one-off; the W1 gates in the script still fail if a no-source run changes against the hand loop. (b) U1 to U3 test the load vector but not that the driver reads the deck and wires the load; S-1 does. (c) the state after 40 steps contains 41 accelerations with the source on, and is what the W1 device gate compares.
- **Alternatives:** (a) keep reference state files in the repository (they depend on compiler and BLAS to the last bit); (c) dump one acceleration vector (a new test-only output path in the operator).
- **Decided by:** thread; (a) and (c) change how plan gates are built, so they need Andy's acceptance with the W2 commit request (open).
- **Code:** the commit of this entry (`tests/verification/run_wave_prop_gates.sh`, `tests/verification/test_wave_prop.cpp`). **Doc:** implementation/point-source.md 3.5, 4. **Status:** open: Andy's acceptance.

### D-18 · 2026-12-04 · The source theory lists the triangle forms; the code is tetrahedra only

- **Decision:** theory/point-source.md derives the load for a tetrahedron, states that the wave driver is three-dimensional only (assumption S0), and lists the forms for a triangle (T5.4) without code.
- **Why:** the rule for theory notes is "triangles and tetrahedra"; the wave driver refuses any mesh that is not three-dimensional tetrahedra, so a 2-D source has nothing to run in. The derivation does not depend on the dimension (found by the independent review of the theory note).
- **Alternatives:** code and test a 2-D load now (no driver uses it).
- **Decided by:** thread; flagged for Andy with the W2 commit request.
- **Code:** none. **Doc:** theory/point-source.md T4, T5.4. **Status:** active.
