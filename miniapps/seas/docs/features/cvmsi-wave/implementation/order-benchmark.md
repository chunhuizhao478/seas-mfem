---
title: "Order benchmark and cost model: implementation"
feature: cvmsi-wave
kind: implementation
branch: scec-wave-propagation
doc_revision: 3
updated: 2026-12-04
---

# Order benchmark and cost model: implementation

Part of the [CVM-SI wave propagation feature](../README.md). Theory (T1 to T6, cited below as "theory T…"): [theory doc](../theory/order-benchmark.md). Decisions: [decisions.md](../decisions.md) (entries D-01 to D-07).

**Code:** branch `scec-wave-propagation`; code links are relative (same commit as this doc).

**What this part does:** it measures, for orders 1 to 6 of the matrix-free wave operator, what a time step costs (on a GPU node and on a CPU node) and what accuracy a step buys (error of a plane wave per period). The two measurements feed the cost model of theory T4, which ranks the orders. It also carries the per-rank timing lines and the Vista job that look for the cause of slow steps on 144 ranks.

## 1. Workflow

![Two measurements feed one cost table](../figures/fig1_benchmark_workflow.png)

1. **Cost of a step.** `seas_test_nitsche_p3 --bench-mf step` runs `BenchStepMF` (3.2) once per order on a box with absorbing walls and prints seconds per step, their split and the memory. Jobs: Horizon GPU (3.5), Vista CPU (3.5).
2. **Error per period.** `--bench-mf periodic` runs `BenchPeriodicMF` (3.3) on a periodic cube and prints the error per period for each number of wavelengths in the box (theory T3). Host only; run in the Vista job.
3. **Cost table.** `cost.py` in the result folder evaluates theory (T5.1) and (T5.2) from the printed numbers (section 4).
4. **Rank diagnostic.** The same `step` run prints where each rank's time goes and where the ranks sit (3.2, lines "over ranks", "over steps", "ranks:"). The Vista diagnostic job (3.6) runs it unbound and bound to cores.

## 2. Command-line keys (`seas_test_nitsche_p3 --bench-mf`)

This part has no deck keys. Parsed at [`--bench-mf` · `test_nitsche_p3.cpp:1465`](../../../../tests/verification/test_nitsche_p3.cpp#L1465).

| Key | Default | Meaning |
|---|---|---|
| `step` or `periodic` | required | which measurement |
| `--pmin`, `--pmax` | 1, 6 | orders to run (clamped to 1 … 6) |
| `--n` | 2 | `step`: box of $2n \times 2n \times n$ hexes, $96\,n^3$ tets; `periodic`: cube of $n^3$ hexes, $24\,n^3$ tets |
| `--cfl` | 0.5 | fraction $f$ of theory (T1.5); `step` takes one value, `periodic` a list |
| `--steps` | 20 | `step`: timed steps (one more step is taken first and not timed) |
| `--device`, `--device-id` | `cpu`, -1 | `step`: MFEM device; `periodic` always runs on the host |
| `--shared-optin` | off | `step`: the opt-in shared-block layout of K3 |
| `--waves` | 1,2,3 | `periodic`: wavelengths in the box, a list |
| `--periods` | 10 | `periodic`: periods to run, $n_T$ of theory (T3.1) |

## 3. Functions

### 3.1 Step size: `kCtable`, `ComputeMaxDt`

[`kCtable` · `test_nitsche_p3.cpp:954`](../../../../tests/verification/test_nitsche_p3.cpp#L954) · [`ComputeMaxDt` · `nitsche_cfl.hpp:69`](../../../../solver/nitsche_cfl.hpp#L69) · [`NitscheElementLength` · `nitsche_cfl.hpp:41`](../../../../solver/nitsche_cfl.hpp#L41)

- `kCtable` is $C(p)$ of theory (T1.5), a copy of the driver's table [`kCeig` · `nitsche_dyn_driver.cpp:392`](../../../../drivers/nitsche_dyn_driver.cpp#L392). Entries 1 to 4 were measured in phase P3; 5 and 6 are $2/\omega_{\max}$ by power iteration (`--cfl-mf`: 0.37137, 0.40041) less 1 % (K2, commit 862dcd9b).
- `ComputeMaxDt` returns $\min_e h_e/(p^2 c_{p,e})$ over all ranks; `NitscheElementLength` is $h_e = 6V_e/A_e$.
- **In:** material sample, mesh, order, fraction. **Out:** $\Delta t$.
- Implements theory (T1.5). The benchmark box has absorbing walls and no damping; the step is the undamped one (theory assumption A1).

```text
dt = f * kCtable[p] * min over elements and ranks of h_e / (p^2 * c_p,e)
```

### 3.2 `BenchStepMF`: what a step costs

[`BenchStepMF` · `test_nitsche_p3.cpp:970`](../../../../tests/verification/test_nitsche_p3.cpp#L970)

- Builds the box, the matrix-free operator and a plane S wave as initial field, takes one untimed step (it builds the operator data and the mass inverse), then times `steps` steps.
- **In:** order $p$, size $n$, steps, fraction $f$, opt-in flag; the MFEM device and the MPI ranks of the run. **Out:** printed lines (below); two checks: matrix-free on with a bounded field, and the device step on when a device is configured.
- Implements the measurements of theory (T4.2) ($t_{\text{step}}$ and $D$), (T6.1) (1-rank run) and (T6.3) (many-rank run).

```text
mesh  = box 2n x 2n x n hexes, 24 tets per hex, all walls absorbing
op    = matrix-free Nitsche wave operator of order p, stage timers attached
U, V  = plane S wave, 8 hex cells per wavelength
dt    = 3.1
one step (not timed); reset timers; MPI_Barrier
for s in 1..steps:  time one central-difference step on this rank -> step_sec[s]
per rank r:   step_r, stiffness_r, wait_r  (timers / steps);  own_r = stiffness_r - wait_r
print  "step:"        loop wall time / steps  (largest over ranks), per element step
print  "split"        stiffness, damping, mass inverse  (largest over ranks)
print  "over ranks"   min, mean, max of step_r, stiffness_r, wait_r, own_r;
                      the rank of each max with its elements and neighbour ranks
print  "over steps"   min, median, max over s of (max over ranks of step_sec[s]);
                      mean time of 200 empty MPI_Barrier calls
print  "ranks:"       smallest and largest number of cores a rank may run on,
                      number of distinct cores the ranks sit on now
```

- `wait_r` is the timer `DynHaloWait`: the `MPI_Waitall` of the face-neighbour exchange ([`HaloEnd_` · `nitsche_sipg_operator.hpp:1111`](../../../../domain/nitsche_sipg_operator.hpp#L1111)). It lies inside the stiffness timer and also holds the time a rank waits for a slow neighbour. So `own_r` is the rank's own stiffness work.
- The "ranks:" line reads the affinity mask and the current core ([`sched_getaffinity` · `test_nitsche_p3.cpp:1091`](../../../../tests/verification/test_nitsche_p3.cpp#L1091)); Linux only (elsewhere it prints -1). "1 to 1, distinct cores in use R of R ranks" means every rank is bound to its own core.
- Memory lines: peak resident set summed over ranks, matrix-free data, dense blocks (0 when matrix-free), GPU memory in use at the end. One order per process gives clean memory numbers (the peak is the process's).

### 3.3 `BenchPeriodicMF`: what a step buys

[`BenchPeriodicMF` · `test_nitsche_p3.cpp:1172`](../../../../tests/verification/test_nitsche_p3.cpp#L1172)

- Carries a plane S wave along $x$ through a periodic cube and prints the relative $L^2$ error at the end, in total and per period.
- **In:** order $p$, size $n$, list of wavelengths in the box $m$, list of fractions $f$, periods $n_T$. **Out:** one line per $(m, f)$: `nodes_per_wavelength`, `steps`, `rel_L2_error`, `per_period`; one check: error finite and matrix-free on.
- Implements theory (T2.2), (T2.3), (T3.1), (T3.2).

```text
mesh    = periodic cube of n^3 hexes (24 tets each), edge L; no boundary
h_min   = min h_e, taken before the mesh is made periodic
spacing = (L^3 / (elements * (p+1)(p+2)(p+3)/6))^(1/3)          # (T2.2)
for m in waves:
    wave = plane S wave, wavelength L/m, period T0;  T = n_T * T0
    for f in cfls:
        dt = f * kCtable[p] * h_min / (p^2 * c_p);  steps = ceil(T/dt);  dt = T/steps
        err = relative L2 error at time T against the exact wave   # (T3.1)
        print nodes_per_wavelength = (L/m)/spacing, steps, err, err/n_T   # (T2.3), (T3.2)
```

- The check is only "finite": a run whose wave is lost (error near 1) passes. Such rows are marked in the result table.

### 3.4 Cost table: `cost.py`

Not in the repository: `/mnt/project-files/cvmsi-wave-propagation/k4-job-1186540/cost.py`, with the numbers of the two jobs typed in.

- **In:** per order: $(n_\lambda, \varepsilon)$ at four wavelengths on one mesh, steps of the 40-period run, GPU (4 GPUs) and CPU (1 rank) seconds per step with their dofs. **Out:** per order and target: $n_\lambda^\ast$, steps per period, dofs per cubic wavelength, node-hours per cubic wavelength and period.
- Implements theory (T5.1), (T4.1), (T2.4), (T4.3).

```text
for target in (1e-3, 1e-4), p in 1..6:
    n*   = log-log interpolation between the two measured points around target   # (T5.1)
           (none reaches it: "not reached"; target above the coarsest: "coarser than tested")
    S    = (steps of the 40-period run at 2 wavelengths / 40) * n* / n_0          # (T4.1)
    D    = 3 * n*^3                                                               # (T2.4)
    tau  = GPU: s/step / dofs;   CPU: 1-rank s/step / dofs / 144                  # (T4.2)
    W    = D * S * tau / 3600                                                     # (T4.3), node-hours
```

### 3.5 Benchmark jobs

[`bench` · `h_k4_bench.sbatch:111`](../../../../jobs/horizon/h_k4_bench.sbatch#L111) · [`bench` · `v_k4_cpu_bench.sbatch:143`](../../../../jobs/vista/v_k4_cpu_bench.sbatch#L143)

- Both jobs: repository guard (pushed commit, clean tree, no other job in the clone), build of `seas_test_nitsche_p3` with `build_horizon.sh`, a smoke run, then the runs; each run's log in `$SCRATCH/wave_k4/<job>_<id>/`.
- Horizon (1 node, 4 GPUs): `step` on $n = 12$ with 4 ranks and $n = 8$ with 1 rank, orders 1 to 6, one order per process.
- Vista (1 node, 144 cores): `step` on $n = 12$ with 144 ranks and $n = 2$ with 1 rank; `periodic` on $n = 6$. `BUILD_ONLY=1` stops after the build and the smoke run ([`BUILD_ONLY` · `v_k4_cpu_bench.sbatch:86`](../../../../jobs/vista/v_k4_cpu_bench.sbatch#L86)).
- Launch on Vista: a run on all tasks of the job goes through plain `ibrun`, which binds one rank to one core; `ibrun -n N -o 0` leaves the ranks unbound and is used for the 1-rank runs only (D-06). Every `BENCH step` block of a full-node step run must print "cores a rank may run on 1 to 1, distinct cores in use N of N ranks", or the run fails (also when it prints no block). A step run stops after 600 s. `STEP_ONLY=1` stops after the step table ([`STEP_ONLY` · `v_k4_cpu_bench.sbatch:171`](../../../../jobs/vista/v_k4_cpu_bench.sbatch#L171)).
- The Horizon job launches with `ibrun -n N -o 0` (one rank per GPU; not examined for binding).
- Job 1186540 ran before this change, with every run unbound: its 144-rank step times hold the stalls of section 4.

### 3.6 Vista diagnostic job

[`run` · `v_k4_cpu_diag.sbatch:147`](../../../../jobs/vista/v_k4_cpu_diag.sbatch#L147) · [`cases` · `v_k4_cpu_diag.sbatch:175`](../../../../jobs/vista/v_k4_cpu_diag.sbatch#L175)

- Measures only; changes no result. Guard and build as the benchmark job.
- **In:** the node (chosen with `sbatch -w`). **Out:** `node.txt` and one log per run; exit 1 when the build, a required run, or the binding check of a bound run fails.

```text
[0] node state: uptime, busiest processes, NUMA layout, Open MPI components, ibrun placement
[1] 3 times: cases unbound (ibrun -n 144 -o 0), then cases bound (plain ibrun)
[2] n = 12, p = 1 and 4 on 142, 72, 36, 1 rank(s), unbound
[3] cases under OMPI_MCA_smsc=cma; pml=ob1 + btl=self,sm; pml=ucx   (reported only)
[4] cases unbound and bound once more
cases = { n = 2 with p = 1, 2;  n = 12 with p = 1;  n = 12 with p = 4 }, 50 steps each
run(bound): plain ibrun; every BENCH block must print
            "cores a rank may run on 1 to 1, distinct cores in use N of N ranks",
            else "NOT BOUND" and the job fails
```

- **Reading rule (fixed before the run, in the script header):** per case take the smallest "step:" time of its 8 runs. Binding is the cause when all 4 bound runs are within 1.5 times that time with an empty barrier under 1e-4 s, and at least one unbound run is above 2 times. Bound runs that stall too: not the binding alone. Plain `ibrun` also places ranks by socket, so a mixed result cannot separate binding from placement.

## 4. Tests and what they showed

| Test | What | Result | Source |
|---|---|---|---|
| GPU step cost, $n = 12$, 165,888 tets, 4 GPUs | ns per dof-step, p1 to p6 | 0.144, 0.145, 0.185, 0.240, 0.584, 0.807; p5 and p6 run with team batch 1 | Horizon job 115037, commit 5c1c9d6c, `k4-job-115037/README.md` |
| GPU operator set-up at p6 | seconds | 132 (CPU: 6.4) | same; Vista job 1186540 |
| CPU 1-rank step cost, $n = 2$, 768 tets | s per element step, p1 to p6 | 5.11e-7, 2.16e-6, 6.78e-6, 1.67e-5, 4.26e-5, 1.149e-4 | Vista job 1186540, commit 8472619a, `k4-job-1186540/README.md` |
| CPU 144-rank step, $n = 12$, unbound | excess over theory (T6.2) with the 1-rank cost of the $n = 2$ run, p1 to p6 | 13.0, 11.3, 10.3, 13.7, 18.2, 23.2 ms per step | same (derived by `cost.py`) |
| Error per period, periodic cube 5,184 tets, $f = 0.9$, 40 periods | $\varepsilon$ per order | p1, p2: wave lost or no better than 1.4e-2; p3 best 2.2e-4; p4 1.1e-5 at 28.3 nodes per wavelength; p6 2.6e-6 at 37.9 | same |
| Growth with distance (theory A3) | $E/n_T$ at 5, 20, 40 periods | p4: 2.5e-5, 1.3e-5, 1.1e-5 (an offset plus about 9.7e-6 per period, so $E(40)/40$ is about 17 % above the growth); p6: 2.6e-6 at all three | same |
| Cost table, target 1e-3 per period | $n_\lambda^\ast$; GPU node-h per cubic wavelength and period | p3 14.8, 2.2e-7; **p4 12.7, 1.9e-7**; p5 11.8, 4.3e-7 | `cost.py` (derived) |
| Cost table, target 1e-4 per period | same | **p4 19.0, 9.8e-7**; p5 14.9, 1.1e-6; p6 14.5, 1.6e-6; p3 not reached | `cost.py` (derived) |
| Rank diagnostic, unbound, node i617-011 | where the excess is | in the halo wait (2e-6 to 0.04 s); own work steady; empty barrier up to 0.04 s; same under three transports; absent on 72 and 36 ranks; every rank may run on all 144 cores | Vista job 1187470, commit d5a0208d, `k4-vista-diag-1187470/README.md` |
| Rank diagnostic, unbound, node i617-041 | same as the row above on a second node | not run: job cancelled before it started | Vista job 1188276 (cancelled 12-02) |
| Rank diagnostic, bound against unbound, node i617-011 | step time on 144 ranks, 4 runs each | $n = 12$, p1: bound 0.66 to 0.73 ms, unbound 6.8 to 32 ms; p4: bound 22.2 ms, unbound 25.7 to 38.7 ms; empty barrier 1e-5 s bound, up to 0.037 s unbound. Reading rule of 3.6: met for 3 of the 4 cases; at $n = 12$, p4 the unbound runs are 1.16 to 1.74 times the smallest, under the 2 times of the rule | Vista job 1188823, commit f6b539c8, `k4-vista-bind-1188823/README.md` |
| Bound 144-rank step against theory (T6.2) | measured / ideal; here the 1-rank cost is that of the same job on the full $n = 12$ mesh (5.858e-7 and 1.6585e-5 s per element step), not the $n = 2$ cost of job 1186540 used in the excess row above | p1 0.98 to 1.08; p4 1.16 | same |
| 142 unbound ranks | two cores left free | still stalls (p1 0.040 s a step) | same |
| CPU 144-rank step, $n = 12$, bound | ms per step, p1 to p6; ratio to theory (T6.2) with the 1-rank cost of the same job ($n = 2$) | 0.679, 6.17, 9.63, 22.6, 55.0, 143; ratios 1.14, 2.46, 1.24, 1.18, 1.13, 1.06. p2 is one slow run with bound ranks (halo wait 3.1 ms mean over ranks; the "over steps" line, the median over the steps of the largest rank time of each step, reads 22.8 ms, which does not fit the 6.17 ms mean and is not resolved); cause not measured | Vista job 1192180, commit 8163ffec, node i614-011, `k4-vista-bound-step-1192180/README.md` |
| CPU node against GPU node, same box | bound CPU step / 4-GPU step | 2.37, 8.55, 5.24, 5.40, 3.38, 4.25 for p1 to p6 | same; Horizon job 115037 |
| Cost table with the measured bound CPU time | CPU node-h per cubic wavelength and period | target 1e-3: p3 1.17e-6, **p4 1.04e-6**, p5 1.46e-6; target 1e-4: p4 5.30e-6, **p5 3.68e-6**, p6 6.76e-6 | same (derived with theory (T4.3)) |

Result folders are under `/mnt/project-files/cvmsi-wave-propagation/`.

## 5. Open points

- The bound-against-unbound test cannot separate binding from placement: plain `ibrun` both binds the ranks and places them by socket.
- The bound p2 run on 144 ranks was 2.46 times the ideal time in its one run (job 1192180); not repeated, cause not measured.
- The cost table in `k4-job-1186540/README.md` keeps the ideal CPU column; the measured bound column is in `k4-vista-bound-step-1192180/README.md`.
- The order for the wave runs is not decided (D-03 is a recommendation).
- p5 and p6 GPU kernels run one element per block and cost 2.4 to 3.4 times more per dof-step than p4; not investigated.
- GPU operator set-up at p6 is 132 s against 6.4 s on the CPU; not investigated.
- Limits of the cost table: uniform tets, uniform material, a plane wave in a periodic cube; one mesh at four wavelengths; values between are interpolated (theory A5); the p6 row at the 1e-3 target lies below the coarsest tested mesh.

## 6. Where it lives

- Commits: 3d5be583 (benchmark mode, Horizon job), 5c1c9d6c (Vista job), 8472619a (Vista build with HDF5, `BUILD_ONLY`), d5a0208d (per-rank lines, diagnostic job), f6b539c8 (bound runs); 8163ffec (benchmark job launches full-node runs bound).
- Files: `tests/verification/test_nitsche_p3.cpp`, `jobs/horizon/h_k4_bench.sbatch`, `jobs/vista/v_k4_cpu_bench.sbatch`, `jobs/vista/v_k4_cpu_diag.sbatch`.
- Jobs: Horizon 115037; Vista 1186482 (build check), 1186540 (benchmark, unbound), 1187470 (diagnostic, i617-011), 1188276 (diagnostic, i617-041, cancelled before it ran), 1188823 (bound test, i617-011), 1192180 (bound step table, i614-011).
- Plan: wave plan rev7, phase K4, `/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`.
- Reviews: `/mnt/project-files/reviews/cvmsi-k4-vista-{fix,diag}-review-2026-12-01.md`, `cvmsi-k4-vista-bind-review-2026-12-02.md`.
