---
title: "QD stage solve with PCG: implementation"
feature: ucerf-3d
kind: implementation
branch: fully-dynamic-fault-opening-3d
doc_revision: 1
updated: 2026-12-04
---


# QD stage solve with PCG: implementation

Part of the [3D UCERF feature](../README.md). Theory (derivations T1 to T5, cited below as "theory T…"): [theory doc](../theory/qd-stage-solve.md). Decisions behind it: [decisions.md](../decisions.md) (entries D-01 and D-03 to D-12).

**Code:** branch `fully-dynamic-fault-opening-3d`. Code links are relative, so on GitHub they open the code of the same commit as this doc; the PDF pins them to the commit it was built from. `docs/tools/check_docs.py` checks every link against that commit. Written against `28b6f40e`.

**What this part does:** in the quasi-dynamic (QD) regime of the cycle, every Runge-Kutta stage computes the fault traction from a static elastic solve of the whole volume, $K u = b$. This part solves that system with preconditioned conjugate gradients (PCG) instead of a direct factorization, because a factor of $K$ does not fit in memory on the target 3D UCERF mesh.

---

## 1. Workflow

![One QD stage and where the PCG solve sits](../figures/fig1_stage_workflow.png)

1. The PETSc integrator (DP5) asks for the time derivative of the fault state at a stage. The state is the slip $s$ and the state variable $\psi$ at every fault node.
2. **Two paths, chosen by `[cycle.qd] operators`** (3.0). With `"matrix"` (required on a GPU) the stage uses the products of steps 3 and 5 below. With the default `"loops"` it expands the slip to local fault vectors, assembles $b$ by face loops (`Solve`) and computes the traction by face loops. Both paths solve the same $K u = b$ with the same solver, so everything about PCG below applies to both.
3. **Right-hand side.** The slip and the boundary loading give $b = B\,s + D\,g(t)$ (theory T1).
4. **Volume solve.** PCG solves $K u = b$ for the displacement $u$, from a starting guess (theory T2 to T4).
5. **Traction.** The fault traction is read out linearly, $T = C_u u + C_\delta s$ ("matrix"), or by face loops ("loops").
6. **Friction.** The rate-and-state solve turns $T$ into the slip rate $V$, then $\dot\psi$. Both go back to the integrator.
7. **After an accepted step.** `PcgAfterStep_` prints one `[QD-PCG]` log line and, with `pcg_tol_rule = "step_error"`, sets the PCG tolerance of the next step's solves (theory T5). On a GPU, `StateFromTS_` then copies the accepted state to the host for the monitor (3.10).
8. **Restart points.** A new TS, a switch back from the dynamic phase, or a checkpoint resets the tolerance to `pcg_rel_tol`. A checkpoint also drops the starting-guess basis, so a restarted run makes the same solves bit for bit.

Set-up, once per run: $K$ is assembled, the two symmetric-positive-definite (SPD) conditions are checked, and the preconditioner is built (its AMG hierarchy included). $K$ never changes during a run.

## 2. Deck keys (`[cycle.qd]`)

All `pcg_*` keys need `solver = "pcg"`; the deck parser refuses them otherwise ([`pcg_rel_tol` · `cycle_config.hpp:1300`](../../../../cycle/cycle_config.hpp#L1300)).

| Key | Default | Meaning |
|---|---|---|
| `solver` | `"mumps"` | `"pcg"` selects this part |
| `pcg_rel_tol` | `1e-10` | stop at $\lVert r\rVert_{M^{-1}} \le \text{tol}\,\lVert b\rVert_{M^{-1}}$ (T2) |
| `pcg_max_it` | `1000` | more iterations abort the run |
| `pcg_preconditioner` | `"amg"` | `"amg"` (BoomerAMG on $K$) or `"aux_h1"` (two-level, T3) |
| `pcg_amg_strength` | `0.8` | BoomerAMG strength threshold, `"amg"` only |
| `pcg_smoother` | `"default"` | `"default"` (l1 Gauss-Seidel, host only), `"l1_jacobi"`, `"chebyshev"` |
| `pcg_guess` | `"zero"` | `"zero"`, `"last"`, `"projection"` (T4) |
| `pcg_guess_vectors` | `8` | basis size $m_{\max}$, `"projection"` only |
| `pcg_tol_rule` | `"fixed"` | `"fixed"` or `"step_error"` (T5) |
| `pcg_tol_min`, `pcg_tol_max` | `1e-12`, `1e-6` | clamp of the rule |
| `pcg_tol_safety` | `0.1` | $\theta$ in (T5.7) |
| `pcg_tol_traction_factor` | `100` | $C$ in (T5.1) |
| `pcg_tol_rate` | `1e-6` | $\varepsilon_V$ in (T5.9); 0 switches the limit off |
| `pcg_log_every` | `1` | a `[QD-PCG]` line every N accepted steps; 0 = none |
| `operators` | `"loops"` | must be `"matrix"` for a GPU run (D-11) |

## 3. Functions

Each entry: what it does, inputs and outputs, pseudocode, link. Order follows the workflow.

### 3.0 `SeasOperator`: which stage path runs

[`qd_matrix_` · `seas_operator.hpp:592`](../../../../solver/seas_operator.hpp#L592) · [`Solve` · `seas_operator.hpp:612`](../../../../solver/seas_operator.hpp#L612)

- Inside the stage evaluation of the QD operator. Picks the path from `[cycle.qd] operators` (a Green's-function run, `[cycle.qd.green]`, is a third branch before these and is refused with PCG).
- **In:** $t$, owned slip $s$. **Out:** displacement, traction (and normal traction).
- Path tags used below: **[matrix]** runs only with `operators = "matrix"`; **[both]** runs on both paths.

```text
else if operators == "matrix":     SolveStage(t, s, u, T, Tn)                      (3.1)
else ("loops", default):           expand s to local fault vectors
                                   Solve(t, local slip, u)     # face-loop b, then SolveLoadedRHS -> solver.Mult
                                   traction by face loops
```

### 3.1 `ElasticityDomainOperator::SolveStage` [matrix]

[`SolveStage` · `elasticity_operator_qd.inl:584`](../../../../domain/elasticity_operator_qd.inl#L584)

- One stage of the QD regime: right-hand side, solve, traction.
- **In:** time $t$; owned fault slip $s$.
- **Out:** displacement $u$; owned fault traction $T$ (2 components); optionally the normal traction.

```text
if K not assembled: AssembleStiffness()        # builds the solver too (3.3)
QDStageRHS(t, s, b)                            # b = B s + D g(t)        (3.2)
SolveLoadedRHS(u)                              # solver.Mult(b, u)       (3.4)
QDStageTraction(u, s, T)                       # T = Cu u + Cd s         (3.2)
```

### 3.2 `QDStageRHS` and `QDStageTraction` [matrix]

[`QDStageRHS` · `elasticity_operator_qd.inl:532`](../../../../domain/elasticity_operator_qd.inl#L532) · [`QDStageTraction` · `elasticity_operator_qd.inl:557`](../../../../domain/elasticity_operator_qd.inl#L557)

- Matrix products with the stage operators $B, D, C_u, C_\delta$ (and $N_u, N_\delta$ for the normal traction), built once by `BuildQDStageOperators`.
- **In:** $t$, $s$ (RHS); $u$, $s$ (traction). **Out:** $b$; $T$ (and $T_n$).
- Both refuse a slip vector of the wrong width (hypre would read past it silently).

```text
QDStageRHS:       b = B s;  evaluate g(t) on Dirichlet faces;  b += D g;  b += substrate load (2.5D only)
QDStageTraction:  T = Cu u + Cd s;   [Tn = Nu u + Nd s]
```

### 3.3 `MakeQDLinearSolver` (PCG branch) and its caller [both]

[`MakeQDLinearSolver` · `qd_linear_solver.hpp:550`](../../../../solver/qd_linear_solver.hpp#L550) · [`epsilon_` (caller checks) · `elasticity_operator_assembly.inl:365`](../../../../domain/elasticity_operator_assembly.inl#L365)

- Builds the solver once, after $K$ is assembled; logs a `[QD-SOLVER]` line with the set-up time.
- **In:** kind `PCG`, $K$ (`HypreParMatrix`), `QDPCGConfig`, the DG space (needed by `aux_h1`).
- **Out:** a `QDPCGSolver`, set-up seconds (slowest rank).
- The caller refuses PCG unless $K$ is SPD (theory T1.4): SIPG with $\epsilon = -1$ ([`epsilon_` · `elasticity_operator_assembly.inl:365`](../../../../domain/elasticity_operator_assembly.inl#L365)), and at least one Dirichlet face ([`dirichlet_attrs` · `elasticity_operator_assembly.inl:371`](../../../../domain/elasticity_operator_assembly.inl#L371)).
- With an MFEM device, the stage vectors $b$ and $u$ are device vectors, so the products and the solve stay on the GPU (D-08).

```text
require method == IP and epsilon == -1          # K symmetric
require Dirichlet faces exist                   # K nonsingular
solver = QDPCGSolver(K, pcg_config, dg_space)
if device enabled: B_.UseDevice(true); X_.UseDevice(true)
print "[QD-SOLVER] PCG + <preconditioner> ...: AMG setup <s> s"
```

### 3.4 `QDPCGSolver` (constructor and `Mult`) [both]

[`QDPCGSolver` · `qd_linear_solver.hpp:242`](../../../../solver/qd_linear_solver.hpp#L242) · [`Mult` · `qd_linear_solver.hpp:313`](../../../../solver/qd_linear_solver.hpp#L313)

- MFEM `CGSolver` on a fixed $K$, preconditioned by BoomerAMG (`"amg"`) or `QDAuxH1Preconditioner` (`"aux_h1"`). Its stopping test (theory T2.2) is MFEM's [`rel_tol` · `solvers.cpp:919`](../../../../../../linalg/solvers.cpp#L919).
- **In (constructor):** $K$, config, DG space. Checks every key's range; refuses `smoother = "default"` when hypre runs on the GPU (l1 Gauss-Seidel is host-only in hypre).
- **In (`Mult`):** $b$. **Out:** $u$. Aborts if not converged within `max_it`, because an unconverged $u$ would hand friction a wrong traction.
- Counters for the log: iterations, solves, seconds, last relative residual.
- Order matters in the constructor: `SetOperator` before `SetPreconditioner`. The other order made MFEM rebuild BoomerAMG and drop the per-cycle smoother settings (bug found 11-28).

```text
constructor:
  check rel_tol in (0,1), max_it >= 1, preconditioner, smoother, guess
  prec = aux_h1 ? QDAuxH1Preconditioner(K, dg, smoother)
                : BoomerAMG(K, strength, smoother), hierarchy built now
  cg.SetRelTol(rel_tol); cg.SetAbsTol(0); cg.SetOperator(K); cg.SetPreconditioner(prec)

Mult(b, x):
  if guess != "zero": MultWithGuess_(b, x); return           (3.5)
  cg.Mult(b, x)                                               # from x = 0
  count iterations, solves, seconds
  abort unless converged
```

### 3.5 `QDPCGSolver::MultWithGuess_` [both]

[`MultWithGuess_` · `qd_linear_solver.hpp:384`](../../../../solver/qd_linear_solver.hpp#L384)

- The solve from a starting guess $x_0$: `"last"` (the solution of the solve before) or `"projection"` (Fischer 1998).
- **In:** $b$; the stored basis $W = \{w_i\}$ and $KW = \{K w_i\}$, or the last solution. **Out:** $u$; the basis updated.
- Stops at the same residual as the zero guess, $\text{tol}\cdot\lVert b\rVert_{M^{-1}}$, so every guess gives the answer to the same accuracy (T2.3).
- Extra cost per solve: one preconditioner call (for $\lVert b\rVert_{M^{-1}}$) and one product with $K$; `"projection"` stores $2m$ vectors.

```text
nb = sqrt(b . M^-1 b)                        # one preconditioner call
if nb == 0: x = 0; return
x0, r0:
   projection:  x0 = sum_i (w_i . b) w_i ;  r0 = b - sum_i (w_i . b) K w_i       (T4.4)
   last:        x0 = last solution ;        r0 = b - K x0
PCG on K e = r0 from e = 0, absolute stop tol * nb                                (T2.3)
x = x0 + e
last:        keep x
projection:  if basis full (m = m_max): basis = {} and e = x       # restart from x
             z = K e
             for each i: c = w_i . z ;  e -= c w_i ;  z -= c K w_i    # K-orthogonalize (T4.5)
             if e . K e > 1e-12 * (its value before): scale e, z by 1/sqrt(e . K e); append
```

### 3.6 `QDAuxH1Preconditioner` [both]

[`QDAuxH1Preconditioner` · `qd_linear_solver.hpp:120`](../../../../solver/qd_linear_solver.hpp#L120) · [`Mult` · `qd_linear_solver.hpp:185`](../../../../solver/qd_linear_solver.hpp#L185)

![The two spaces and one application of the aux_h1 preconditioner](../figures/fig2_two_level.png)

- Two-level preconditioner: a smoother on the DG matrix $K$, plus one AMG V-cycle on the continuous $p = 1$ space of the same mesh (T3).
- **In (constructor):** $K$, the DG space, the smoother name. Builds $P$ (continuous $p=1$ into DG), $K_c = P^T K P$, the smoother $S$, and BoomerAMG in systems mode on $K_c$.
- **In (`Mult`):** $b$. **Out:** $x = M^{-1} b$.
- Smoother $S$: one l1-GS sweep (`"default"`), two l1-Jacobi sweeps (`"l1_jacobi"`), or one Chebyshev sweep (`"chebyshev"`). The last two also run on the GPU.

```text
constructor:
  for each element e, each DG node i of e, each continuous vertex j of e:
      P[dg dof (i, c), h1 dof (j, c)] = phi_j(node_i)      for each component c
  P  = P_local * (H1 true-dof map)
  Kc = P^T K P                                             # Galerkin coarse matrix
  S  = HypreSmoother(K, type from smoother)
  AMG = BoomerAMG(Kc), systems mode (3 components), smoother; set up now

Mult(b, x):
  x  = S b
  x += P AMG(P^T (b - K x))
  x += S (b - K x)
```

### 3.7 `QDSetAMGSmoother` [both]

[`QDSetAMGSmoother` · `qd_linear_solver.hpp:98`](../../../../solver/qd_linear_solver.hpp#L98)

- Sets the relaxation of a BoomerAMG cycle. **In:** the AMG, the smoother name. **Out:** none (AMG changed).
- hypre's two-stage Gauss-Seidel (relax types 11, 12) is not offered: both are forward sweeps, so the cycle is not symmetric and CG did not converge with it (measured, hypre 2.28).

```text
"default":   leave hypre's default
"l1_jacobi": relax type 18
"chebyshev": relax type 18, then type 16 going down and going up
```

### 3.8 `QDPhase::PcgAfterStep_` [both]

[`PcgAfterStep_` · `qd_phase.hpp:2303`](../../../../cycle/qd_phase.hpp#L2303) · called from the post-step callback at [`PcgAfterStep_` · `qd_phase.hpp:2254`](../../../../cycle/qd_phase.hpp#L2254)

- After each accepted QD step: the `[QD-PCG]` log line, and with `pcg_tol_rule = "step_error"` the tolerance of the next step (T5). Collective.
- **In:** step number, next step size $\Delta t$; fault slip rate $V$, elastic traction $T$, normal stress $\sigma$ of the last stage; $a_i$, $b_i/D_{c,i}$ per node (stored at set-up, [`pcg_a_` · `qd_phase.hpp:357`](../../../../cycle/qd_phase.hpp#L357)).
- **Out:** new `rel_tol` set on the solver; one log line on rank 0.
- Reads $V$, $T$, $\sigma$ on the host once per accepted step (read from the code). Job 115315 measured 6 fault-sized copies between steps on 1 GPU, not attributed to this function by range.

```text
if rule == "step_error":
   for each owned fault node i:
       Tmax   = max(Tmax, |T_i|)                       # over all nodes, before the skips
       skip i if open
       sigma_i = sigma_n - relaxation reduction, at least the floor
       skip i if sigma_i <= 0
       s_i    = V_i / (a_i sigma_i) ;  q_i = 1 / (a_i sigma_i)
       if eta > 0: s_i = min(s_i, 1/eta) ;  if V_i > 0: q_i = min(q_i, 1/(eta V_i))
       smax   = max s_i * max(1, b_i/Dc_i) ;   qmax = max q_i
   MPI max over ranks
   tol = theta * ts_atol / (C * Tmax * dt * smax)            (T5.7)
   if eps_V > 0: tol = min(tol, eps_V / (C * Tmax * qmax))   (T5.9)
   tol = clamp(tol, tol_min, tol_max);  solver.SetRelTol(tol)
print "[QD-PCG] step n: solves, iterations, s per solve, rel_tol, next ..."
```

Names against the theory doc: `s_i` here is $\chi_i$ of (T5.4), and `ts_atol` (PETSc's absolute tolerance) is $\varepsilon_a$ of (T5.6).

### 3.9 `QDPhase::PcgRestart_` [both]

[`PcgRestart_` · `qd_phase.hpp:2266`](../../../../cycle/qd_phase.hpp#L2266)

- Back to `pcg_rel_tol`; with `guess = true` also `ResetGuess()`. Rebases the log counters.
- Called with `false` when a new TS starts ([`PcgRestart_` · `qd_phase.hpp:1043`](../../../../cycle/qd_phase.hpp#L1043)) and with `true` from `RestartStage` at a checkpoint ([`PcgRestart_` · `qd_phase.hpp:1278`](../../../../cycle/qd_phase.hpp#L1278)).
- Why drop the basis at a checkpoint: the basis is not written to the checkpoint, so a restarted run has none. Dropping it in the run that goes on keeps both runs identical (test U-Q4). Cost: the first step after a checkpoint has no guess (110 iterations against 47 in the next steps, Q1.3 review).

### 3.10 `QDPhase::StateFromTS_` [both]

[`StateFromTS_` · `qd_phase.hpp:2120`](../../../../cycle/qd_phase.hpp#L2120) · called from the post-step callback right after `PcgAfterStep_` ([`StateFromTS_` · `qd_phase.hpp:2255`](../../../../cycle/qd_phase.hpp#L2255))

- Copies the accepted slip and state from PETSc's TS solution into the host copy of the state, before the monitor writes station rows, snapshots or checkpoints. It returns at once unless `Device::Allows(DEVICE_MASK)` holds and the device memory type is `DEVICE` or `MANAGED`, so it does nothing on the host and on the debug device.
- **Why:** during the TS solve PETSc advances the state on the device, while the host copy that the monitor reads stays stale (read from the code). Horizon job 115873 (0f766ea4) wrote the $t = 0$ slip and state in every row, next to correct slip rate and traction. Confirmed by the rerun with this function: Horizon job 116949 (28b6f40e), slip and state match MUMPS in every row (1 GPU: slip within 7.0e-13, state identical; the largest measure of any field, 3.7e-11, is the slip rate).
- **In:** the TS. **Out:** the host copy of the state is the valid copy (a later device read sends the same values back).

```text
if no device memory: return
U = TSGetSolution(ts)
check size(U) == size(state)
h = state.HostWrite()
copy U's values to h (skip if they share memory)
```

## 4. Tests and what they showed

| Test | What | Result | Source |
|---|---|---|---|
| U-Q1 | PCG against MUMPS, 10 right-hand sides, T-plane $p=1$ | both preconditioners reach true residual $\le 1.1\times10^{-10}$; error / tol at tol 1e-10: amg 31 (displacement), aux_h1 56 (shear traction); at tol 1e-12: amg 27, aux_h1 137 (shear) and 164 (normal). Bound set to 100 × tol, checked at 1e-10 | Q1.1 review, `ucerf-3d/q1-1-pcg-review/README.md` |
| U-Q2 | bad decks refused | 19 of 19 | Q1.3 review |
| U-Q3 | starting guess on 50 recorded solves, T-bend patch, 4 ranks, tol 1e-10 | iterations per solve: zero 24.5, last 21.3, projection $m=8$ 12.4; seconds per solve 2.52 → 1.42 | Q1.2 review, `ucerf-3d/q1-2-guess-review/README.md` |
| U-Q3t | tolerance rule, runs to the same end time | rule (T5.7)+(T5.9): 6.9 iterations per solve, slip and state 8.4e-11, slip rate 5.2e-7 against fixed 1e-12 | Q1.3 review, `ucerf-3d/q1-3-tolerance-review/README.md` |
| U-Q4 | checkpoint restart, 1 rank | global and checkpoint files byte-identical; PCG lines of steps 4 to 6 identical | Q1.3 review |
| U-Q5 | GPU (hypre on device) against host | Horizon job 113841: 39 pass, 0 fail (cycle gate 1e-10 on 20 fixed steps) | `ucerf-3d/q1-4c-job-113841/README.md` |
| V-Q5t | time of one stage, T-bend, 1 GPU | 23.2 ms (solve 97.8 %); 4 host ranks 516 ms | job 115315, `ucerf-3d/q1-4d-job-115315/README.md` |
| S-Q1 | 50 QD steps of 3D BP5 1000 m, PCG against MUMPS | cloud $p=1$, 4 ranks: 6.5e-11 at tol 1e-12 (gate 1e-8). Vista 1187633 (0f766ea4), $p=1$, 576 ranks: PASS, 1.02e-10. Horizon 115873 (0f766ea4): FAIL, slip and state of $t=0$ in every output row. Horizon 116949 (28b6f40e), GPU, `l1_jacobi`: $p=1$ PASS on 1 GPU (3.67e-11; 21.0 iterations, 0.046 s per solve) and 4 GPUs (3.44e-11; 0.078 s); $p=2$ 5-step smoke PASS on 1 GPU (2.54e-12; 94.2 iterations, 0.76 s per solve). Final runs at 0e94e1a1, 50 fixed steps, all PASS: Vista 1190636, 576 ranks: $p=1$ 2.26e-11 (13.5 iterations, 0.113 s per solve), $p=2$ 5.71e-11 (41.0 iterations, 0.602 s); Horizon 117055, $p=2$: 1.17e-10 on 1 GPU (64.3 iterations, 0.529 s) and on 4 GPUs (64.3 iterations, 0.317 s) | Q1.5 review; `ucerf-3d/q1-5-jobs-1187633-115873/README.md`; `ucerf-3d/q1-5-job-116949/README.md`; `ucerf-3d/q1-5-jobs-117055-1190636/README.md` |
| U-Q5a | averaged vertex normals on the device: U-Q5's cycle part on T-bend with the 20 degree bend averaged and a constant-tensor prestress, debug device against host, 1 and 2 ranks (`make -f tests/ucerf3d/ucerf3d.mk test-qd-device-avg`) | cloud: 3 QD steps identical in every row, same PCG solves and iterations; 30 dynamic steps and back within 4.0e-12 (gate 1e-9). Without the start-state fix of D-15 the $t=0$ row differs (max $V$ 1.05e-46 against 1e-3 m/s) and the test fails. Not yet run on a GPU | D-15 |
| S-Q2 | 200 adaptive QD steps on the 2 km pilot (504,801 tets, 15.1 M unknowns at $p=2$), last-solution against projection guess; Vista on 1, 2, 4 and 8 nodes (D-13), Horizon on 1 GPU and 1, 2 and 4 nodes | 200-step runs not finished yet. 5-step smokes at 2b06cef6, $p=2$, both PASS: Vista 1193574, 1 node: last 93.0 iterations and 22.7 s per solve, projection 42.7 and 10.7 s; Vista 1193575, 8 nodes: last 97.8 and 4.36 s, projection 44.7 and 2.14 s. The 1-node job peaked at 116.3 GiB of the 118.8 GiB node limit. Horizon 120673 stopped at deck load (GPU build refused averaged vertex normals; lifted, D-15). Test [`totals` · `test_qd_pilot_timing.sh:96`](../../../../tests/ucerf3d/test_qd_pilot_timing.sh#L96), deck [`cycle.qd` · `ucerf3d_pilot_qd_A.toml:110`](../../../../ucerf3d/configs/ucerf3d_pilot_qd_A.toml#L110), jobs [`PINNING` · `v_ucerf3d_q21.sbatch:121`](../../../../jobs/vista_ucerf3d/v_ucerf3d_q21.sbatch#L121) and [`RANKS` · `h_ucerf3d_q21.sbatch:119`](../../../../jobs/horizon/h_ucerf3d_q21.sbatch#L119) | plan rev5 10.5 |

The S-Q1 fixed step is set from the adaptive run since 28b6f40e: `FIXED_DT=auto` takes `FIXED_DT_FACTOR` (0.5) times the smallest step the adaptive MUMPS run took ([`FIXED_DT` · `test_qd_pcg_bp5.sh:190`](../../../../tests/ucerf3d/test_qd_pcg_bp5.sh#L190)). Measured in job 116949: at $p=2$ the adaptive run rejects 0.01 s and takes 2.623e-3 s first, so the old fixed 0.01 s was about 4 times too large; with 1.31e-3 s both $p=2$ MUMPS references finish. At $p=1$ the rule gives 2.81e-3 s.

Paths are under `/mnt/project-files/`. Test sources: `miniapps/seas/tests/ucerf3d/` (`make -f tests/ucerf3d/ucerf3d.mk test-qd-pcg`, `test-qd-guess`, `test-qd-tol`).

## 5. Open points

- **Constant $C$ of the tolerance rule.** The rule assumes $C = 100$. Measured traction error / tol: `amg` up to 31; `aux_h1` with the default CPU smoother 56 at tol 1e-10 but 137 (shear) and 164 (normal) at 1e-12 (Q1.1 review); `aux_h1` + `l1_jacobi` 330 to 543 on GPU and 354 to 530 on the host (job 113841). So $C = 100$ fails for `aux_h1` + `l1_jacobi` (the GPU choice, since l1 Gauss-Seidel is refused there) already at tol 1e-10, and for `aux_h1` with the CPU smoother at 1e-12. In job 117055 the $p=2$ GPU runs at tol 1e-10 give a largest measure of 1.07e-8, just over the 1e-8 that the gate tolerance 1e-12 meets (reported only). Not yet changed.
- **Several GPUs against 1.** 2 and 4 GPUs are slower than 1 on the T-bend mesh (40 ms against 23 ms per stage), and per solve on 3D BP5 at $p=1$ with 4 GPUs (0.078 against 0.046 s, job 116949; the whole fixed run was still shorter on 4 GPUs, 43 s against 61 s). At $p=2$ on 3D BP5 4 GPUs are faster than 1 (0.317 against 0.529 s per solve, job 117055). GPU-aware MPI was off; the cause is not measured.
- **$p=2$ needs about 3 times the iterations of $p=1$** with either smoother, over 50 fixed steps of 3D BP5: CPU l1 Gauss-Seidel 41.0 against 13.5 (Vista 1190636); GPU `l1_jacobi` 64.3 against 21.0 (Horizon 117055, 116949). The GPU runs take 1.55 ($p=1$) and 1.57 ($p=2$) times the CPU iterations; the two sides differ in smoother, sweeps and partition (1 GPU against 576 ranks), so the smoother alone is not shown to be the cause. The 94 per solve of the 5-step smoke (job 116949) were the first steps only. Why $p=2$ needs 3 times the iterations is not measured.
- **Rank pinning on Vista not measured.** The S-Q1 runs use `ibrun -n 576` on 4 full nodes and the ibrun banner prints no binding. No solve stalled in job 1190636 (seconds per solve per step: $p=1$ median 0.109, max 0.233; $p=2$ median 0.579, max 1.106; the largest are the first steps, which have the most iterations), but the CPU seconds are not shown to be the best Vista can do.
- **`ts_atol` mixes units.** The integrator applies one absolute tolerance to slip (m) and to $\psi$ (dimensionless). The rule (T5.7) inherits that. Noted while writing this doc; not discussed before.
- **Sensitivity bound (T5.4) assumes $x \gg 1$** in the friction law. True in every run so far by a wide margin, but not checked in the code.

## 6. Where it lives

- Branch `fully-dynamic-fault-opening-3d`, commits 79280a8a (Q1.1), f308ad30 (Q1.2), df3c9ddc (Q1.3), 86e55e36 (Q1.4a+b), 59f69534 / 3b690383 / 990442fc (Q1.4d), 1c845d5c (Q1.5), 0f766ea4 (Q1.5b, job scripts), 28b6f40e (Q1.5c).
- Files: `solver/qd_linear_solver.hpp`, `cycle/qd_phase.hpp`, `cycle/cycle_config.hpp`, `domain/elasticity_operator_qd.inl`, `domain/elasticity_operator_assembly.inl`, `tests/ucerf3d/`.
- Plan: UCERF 3D plan rev5 section 10.4; Q1.4 plan rev2 and rev3 (gates) (`/mnt/project-files/ucerf-3d/`).
- Theory references: see the [theory doc](../theory/qd-stage-solve.md#references).
