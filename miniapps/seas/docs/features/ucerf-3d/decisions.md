---
title: "3D UCERF: decision log"
feature: ucerf-3d
branch: fully-dynamic-fault-opening-3d
updated: 2026-12-04
---

# 3D UCERF: decision log

One entry per decision, newest at the bottom, never edited after the fact: a changed decision gets a new entry that names the one it supersedes. Times are PST.

Each entry: **Decision** (what was chosen), **Why**, **Alternatives** (and why not), **Decided by** (Andy's words, or "thread" for a choice inside an approved plan), **Code** (commit), **Doc** (section that explains it), **Status**.

The pilot covers the QD stage solve; D-01 and D-02 are the plan-level entries it rests on. Sources for this first fill: project memory notes `seas-mfem-ucerf-3d*` and the review folders under `/mnt/project-files/ucerf-3d/`.

---

### D-01 · 2026-11-21 · QD traction from a volume solve at every stage, iterative

- **Decision:** the QD regime solves the whole volume at every Runge-Kutta stage, with PCG + AMG; no boundary-element method.
- **Why:** a BEM or precomputed Green's function fixes a linear-elastic response and blocks evolving off-fault nonlinearity later; a direct factor of $K$ does not fit at the target size (cuDSS 41.4 GiB already at 1.9 M DOFs, target 80 times larger; plan rev5 §7.1).
- **Alternatives:** BEM (blocks nonlinearity); dense $G$ (kept as an opt-in linear cross-check only); direct MUMPS/cuDSS (memory).
- **Decided by:** Andy, 11-21 (volume solve, iterative; project memory note `seas-mfem-ucerf-3d`); "no BEM" restated in his comment 7 on plan rev4, 11-22 (`plan-rev5/rev5-comment-map.md`).
- **Code:** Q1.1 79280a8a onward. **Doc:** implementation/qd-stage-solve.md 1; theory/qd-stage-solve.md T1. **Status:** active.

### D-02 · 2026-11-22 · Plan rev5 choices D1 to D9

- **Decision:** loading options A and B both; 25 km depth; constant stress tensor; no mixed precision; CPU runs on Vista or LS6; keep three separate surfaces (D6: saf2's ends are cut back until the gap to its neighbours is at least 2 km and 2 elements at every depth, plan rev5 §4); GPU runs on Horizon; GPU LTS later; 5 to 10 events; elastic (inelastic hook held).
- **Why:** Andy's answers to the seven comments on plan rev4.
- **Decided by:** Andy, 11-22 10:32 am (comments on rev4), "start the implementation; I approve each phase and any cluster job".
- **Code:** G0 68151de5 onward. **Doc:** `/mnt/project-files/ucerf-3d/plan-rev5/rev5-comment-map.md`. **Status:** active.

### D-03 · 2026-11-24 · Preconditioners offered: "amg" and "aux_h1"; default "amg"

- **Decision:** offer BoomerAMG on $K$ (strength 0.8) and the two-level `aux_h1`; keep `"amg"` the default.
- **Why:** probes 11-24: BoomerAMG in elasticity mode on the DG $K$ needs 450 to 580 iterations; scalar BoomerAMG 30 to 36; `aux_h1` 27 to 29 and 1.4 times faster per solve.
- **Alternatives:** elasticity-mode AMG on $K$ (too many iterations, not offered); $p$-multigrid for $p=2$ (79 iterations, 58 s, not taken).
- **Decided by:** Andy, "approve the Q1.1 commit" (11-24, as quoted in commit 79280a8a, made 11-24 10:20 pm PST).
- **Code:** 79280a8a. **Doc:** implementation/qd-stage-solve.md 3.6; theory/qd-stage-solve.md T3. **Status:** active.

### D-04 · 2026-11-24 · PCG against MUMPS bound: 100 × tol

- **Decision:** the U-Q1 check of PCG against MUMPS uses 100 × tol, not the plan's 10 × tol.
- **Why:** both preconditioners reach the same true residual (≤ 1.1e-10) but leave errors up to 31 × tol (displacement, amg) and 56 × tol (traction, aux_h1) at tol 1e-10; a residual tolerance bounds the error only up to the condition number. At tol 1e-12 aux_h1 gives 137 × and 164 ×, above this bound (Q1.1 review table), so the bound holds only at 1e-10.
- **Decided by:** commit 79280a8a records "100 x tol (bound chosen 2026-11-25)" (a UTC date: the commit was made 11-24 10:20 pm PST); his words for the pick are not recorded in memory. Job 113841 part E uses 100 × tol for amg.
- **Code:** 79280a8a (test). **Doc:** implementation/qd-stage-solve.md 4; theory/qd-stage-solve.md T5.1. **Status:** active.

### D-05 · 2026-11-28 · Starting guess: "projection" offered, default "zero"

- **Decision:** add `pcg_guess = "last" | "projection"` (Fischer 1998, `pcg_guess_vectors` = 8); the default stays `"zero"`, so the Q1.1 path is unchanged.
- **Why:** iterations per solve 24.5 → 12.4 and seconds 2.52 → 1.42 on 50 recorded solves (U-Q3), same answer to tolerance.
- **Alternatives:** PETSc `KSPGUESSFISCHER` (the solve is MFEM's CG, not KSP).
- **Decided by:** Andy, "approve the Q1.2 commit" (11-28 3:29 pm). Basis size $m$ to be picked in Q2.
- **Code:** f308ad30. **Doc:** implementation/qd-stage-solve.md 3.5; theory/qd-stage-solve.md T4. **Status:** active; $m$ open.

### D-06 · 2026-11-28 · Tolerance rule tied to the step error, with a slip-rate limit; default "fixed"

- **Decision:** `pcg_tol_rule = "step_error"` opt-in; the rule takes the smaller of the step-error limit and a slip-rate limit (`pcg_tol_rate` = 1e-6); default stays `"fixed"`.
- **Why:** the step-error limit alone kept slip and state at 3.6e-9 but let the slip rate drift to 2.1e-5 (the slip rate is not integrated, so the step control does not see it); with the slip-rate limit 5.2e-7, at 6.9 iterations per solve.
- **Decided by:** Andy, "approve the Q1.3 commit" (11-28 4:57 pm), after asking what the slip-rate limit means.
- **Code:** df3c9ddc. **Doc:** implementation/qd-stage-solve.md 3.8; theory/qd-stage-solve.md T5. **Status:** active; constant $C$ open (see D-10 and implementation/qd-stage-solve.md 5).

### D-07 · 2026-11-28 · A checkpoint drops the starting-guess basis

- **Decision:** at a checkpoint the basis and the rule's tolerance are reset in the running job too, instead of writing the basis to the checkpoint.
- **Why:** a restarted run then makes the same solves bit for bit (U-Q4); cost is one step without a guess per checkpoint (110 against 47 iterations).
- **Alternatives:** store the basis ($2m$ volume vectors per checkpoint).
- **Decided by:** part of the Q1.3 commit (Andy's words as D-06).
- **Code:** df3c9ddc. **Doc:** implementation/qd-stage-solve.md 3.9. **Status:** active.

### D-08 · 2026-11-28 · Whole-run GPU hypre, no partial GPU

- **Decision:** with `--device cuda`, hypre runs on the GPU for the whole run, and the QD stage vectors live on the device; the solver-only GPU option is removed.
- **Why:** Andy: "revise the plan to adopt Whole-run GPU hypre, we don't want partial GPU" (11-28 5:49 pm).
- **Alternatives:** keep hypre on the host (GPU plan D1); GPU only inside the solve (coded, then removed).
- **Decided by:** Andy, 11-28 5:49 pm; Q1.4 plan rev2.
- **Code:** 86e55e36. **Doc:** implementation/qd-stage-solve.md 3.3. **Status:** active.

### D-09 · 2026-11-28 · Smoothers on the GPU: "chebyshev" added; l1 Gauss-Seidel refused there

- **Decision:** `pcg_smoother` (since Q1.1: `"default"`, `"l1_jacobi"`) gains `"chebyshev"`; `"default"` (l1 Gauss-Seidel) is refused when hypre runs on the device; two-stage Gauss-Seidel (11, 12) is not offered.
- **Why:** hypre runs l1-GS on the host only; types 11 and 12 are forward sweeps, so the cycle is not symmetric and CG did not converge (T3.5).
- **Decided by:** Q1.4 plan rev2, after independent review finding M2.
- **Code:** 86e55e36. **Doc:** implementation/qd-stage-solve.md 3.7; theory/qd-stage-solve.md T3.5. **Status:** active.

### D-10 · 2026-11-30 · Gates on fixed steps; adaptive runs reported only

- **Decision:** device-against-host cycle gates run 20 fixed steps (1e-10 at tol 1e-12); adaptive runs are reported, not gated.
- **Why:** the adaptive step control amplifies round-off. Adaptive, same host smoother, 1 against 4 ranks: 7.1e-10 at tol 1e-12 and still 5.0e-10 at 1e-14. Fixed steps (dt 0.1 s): 2 against 4 ranks agree to all digits, and two host smoothers on 4 ranks agree to 2.0e-12.
- **Decided by:** Andy, "approve the Q1.4 plan revision 3" (11-30 3:16 pm).
- **Code:** 9db704d0 (job 113841: 39 pass). **Doc:** implementation/qd-stage-solve.md 4. **Status:** active. Open from this plan: $C$ = 100 fails for `aux_h1` + `l1_jacobi` from tol 1e-10 down (330 to 543) and for `aux_h1` with the CPU smoother at 1e-12 (137 to 164).

### D-11 · 2026-12-01 · GPU decks use `operators = "matrix"`; copy gate on stage context

- **Decision:** a GPU run sets `[cycle.qd] operators = "matrix"` (the default `"loops"` runs host face loops); the copy gate counts fault-sized copies inside a stage only.
- **Why:** the Q1.4c gates had run with `"loops"`, so "whole-run GPU" was not what was tested (found by the nsys copy check, job 115036).
- **Decided by:** Andy accepted the copy-gate definition 12-01; "approve the Q1.4d-3 commit".
- **Code:** 3b690383, 990442fc (job 115315: 8 pass). **Doc:** implementation/qd-stage-solve.md 2. **Status:** active.

### D-12 · 2026-12-01 · S-Q1 compares fault fields by a vector measure

- **Decision:** PCG against MUMPS on 3D BP5 is judged by (vector difference) / (vector size) per fault field over 50 fixed steps, bound 1e-8.
- **Why:** a per-column relative compare fails on near-zero dip columns (2e-8) without saying anything about accuracy.
- **Decided by:** Andy, "approve the Q1.5 commit" (12-01 8:00 pm).
- **Code:** 1c845d5c. **Doc:** implementation/qd-stage-solve.md 4. **Status:** active. Vista 1187633 ($p=1$, CPU) passes at 1.02e-10. Horizon 116949 (28b6f40e) passes at $p=1$ on 1 and 4 GPUs (3.67e-11, 3.44e-11) and in the 5-step $p=2$ smoke (2.54e-12). Final runs at 0e94e1a1, 50 fixed steps: Vista 1190636 passes at $p=1$ (2.26e-11) and $p=2$ (5.71e-11) on 576 ranks; Horizon 117055 passes at $p=2$ on 1 and 4 GPUs (1.17e-10). Sources: `/mnt/project-files/ucerf-3d/q1-5-jobs-1187633-115873/README.md`, `/mnt/project-files/ucerf-3d/q1-5-job-116949/README.md`, `/mnt/project-files/ucerf-3d/q1-5-jobs-117055-1190636/README.md`.

### D-13 · 2026-12-04 · Q2.1 pilot timing on 1, 2, 4 and 8 Vista nodes

- **Decision:** S-Q2 runs on Vista on 1, 2, 4 and 8 nodes (144 ranks each), not the plan's 8, 16 and 32; Horizon stays at 1 GPU and 1, 2 and 4 nodes.
- **Why:** the built 2 km pilot has 504,801 tets, 15.1 M unknowns at $p=2$, against the 60 M the plan estimated; 32 nodes would leave about 3,300 unknowns per rank.
- **Decided by:** Andy, card "Choose the Vista node counts for the Q2.1 pilot timing", 12-04 8:52 am PST.
- **Code:** jobs/vista_ucerf3d/v_ucerf3d_q21.sbatch. **Doc:** implementation/qd-stage-solve.md 4. **Status:** active; not run yet.

### D-14 · 2026-12-04 · Q2.1 pilot timing deck uses one constant lower depth, 15.1 km

- **Decision:** `ucerf3d_pilot_qd_A.toml` sets the bottom of the velocity-weakening zone to 15.1 km on every fault, for the timing runs only. The P2.1 deck uses the UCERF lower depth of each section (10.2 to 16.8 km) from a `lower_depth_file`.
- **Why:** the per-section file is not written yet, and the timing measures the linear solve, whose matrix does not depend on the friction field. 15.1 km is the value of three neighbouring sections in the middle of saf1 (Carrizo, Big Bend, Mojave N), the most common of the 18 values (their mean and median are 14.1 km); no test separates 15.1 from 14.1 for this purpose.
- **Decided by:** Andy, with "approve the Q2.1 commit".
- **Code:** ucerf3d/configs/ucerf3d_pilot_qd_A.toml. **Doc:** implementation/qd-stage-solve.md 4. **Status:** active for Q2.1 only.

### D-15 · 2026-12-04 · GPU builds read `vertex_normals = "averaged"`

- **Decision:** the deck reader no longer refuses `[fault_geometry] vertex_normals = "averaged"` in a CUDA or HIP build. The refusal came from the 2D vertex-normal plan (rev1, D3: 2D, CPU only) and stayed when P1.1 added the 3D normals.
- **Why:** the pilot deck uses averaged normals and Horizon job 120673 stopped at deck load. The device kernels already take the fault frame per fault DOF, so no kernel changed. Measured on the debug device against the host: T-bend with the 20 degree bend averaged, QD rows identical and 30 dynamic steps within 4.0e-12; the pilot deck on the 6 km mesh, 2 QD steps, all rows identical. Not yet run on a GPU.
- **Alternatives:** run the Horizon timing with face normals and compare the two normals on the CPU (the card's recommended option); skip Horizon for now.
- **Limits:** 2D decks with averaged normals are now read by a GPU build too and have not been run on a device. Theory: no T-number is affected.
- **Found on the way:** two host accesses of device data at start-up with a tensor prestress (the start state written beside a stale device copy, which gave the $t=0$ solve the kernel's $\psi$; a host loop over the state in the driver). Both are general: any device run with a tensor or `amax` prestress had them. No earlier GPU run of this branch used such a deck (T-plane, T-bend and 3D BP5 decks: `fault_local_prestress`, BP5 `scec_fd`). Both fixed in the same commit.
- **Decided by:** Andy, card "Choose how to run the Q2.1 Horizon timing given the refused deck key", option "Add averaged normals to the GPU first", 12-04 11:33 am PST.
- **Code:** cycle/cycle_config.hpp, cycle/qd_phase.hpp, drivers/fd_cycle_driver.cpp; test `test-qd-device-avg` in tests/ucerf3d/ucerf3d.mk. **Doc:** implementation/qd-stage-solve.md 4. **Status:** active; GPU run pending.
