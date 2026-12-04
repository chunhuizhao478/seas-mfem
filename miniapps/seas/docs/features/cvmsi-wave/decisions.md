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
