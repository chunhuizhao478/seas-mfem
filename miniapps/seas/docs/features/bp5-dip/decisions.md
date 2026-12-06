---
title: "BP5 dip slip: decision log"
feature: bp5-dip
branch: scec-benchmarks
updated: 2026-12-02
---

# BP5 dip slip: decision log

One entry per decision, newest at the bottom, never edited after the fact: a changed decision gets a new entry that names the one it supersedes. Times are PST.

---

### D-01 · 2026-11-30 · First test: a static Okada check

- **Decision:** test the dip traction first with one static solve against Okada's half-space solution, before any cycle run or code change.
- **Why:** after the FD p4 station plots, Andy noted the dip slip matches worst; a static check separates the operator's traction from the cycle's feedback and costs minutes.
- **Alternatives:** the other options on the decision card "Which dip-slip test should I set up first?" (cycle-level tests); not taken first.
- **Decided by:** Andy, "yes let's dig into the dip slip" (11-30 9:51 am) and his pick "Static Okada check" on that card (11-30 10:21 am).
- **Code:** ba3f834a. **Doc:** theory/okada-static-check.md T1-T4. **Status:** active.

### D-02 · 2026-11-30 · Test design of plan rev2

- **Decision:** one static solve of the deck's operator with the imposed patch; Okada by tiles of 500, 167 and 56 m (each a third of the last, so profile points stay tile centres) with a convergence guard (167 to 56 m, under 1 % for dip and strike); the box truncation bounded by $\mu\max|u_b|/d$; depth profiles at $x=0,16,30$ km and rows near the surface through the station interpolation; measures e_near, e_deep, e_strike and outcomes O-A, O-B, O-C; runs R1 (cloud), R2 (p3, p4 at 2.5 km) and R3 (p2 at 1 km).
- **Why:** a static check separates the operator's traction from the cycle; the guard bounds the reference's own error; the station interpolation is what the SCEC files use.
- **Decided by:** Andy, "approve the Okada plan" (11-30 10:47 am), on plan rev2 after its independent review.
- **Code:** ba3f834a (as changed by D-03). **Doc:** theory T4, T6; implementation 1. **Status:** active, changed by D-03.

### D-03 · 2026-11-30 · Changes made in the code over plan rev2

- **Decision:** (a) a second operator K with Okada's displacement as Dirichlet data replaces the truncation bound: P against K measures the truncation directly; (b) a check C0 measures the slip convention from the solved jump; (c) the 500 m tile grid is dropped, the guard keeps 167 and 56 m (500/3, 500/9 m); (d) 669 points (profiles every 0.5 km plus rows every 1 km); (e) P is freed before K is built.
- **Why:** (a) K measures the truncation instead of bounding it, for one more solve; (b) a wrong side sign would flip the sign of every compared traction, so the convention is measured, not assumed (the first C0 run, 0.038 S, caught a bug in the test's own face lookup, fixed before the commit); (c) the guard needs only the two finest grids; (e) two factorisations alive at once would double the memory.
- **Decided by:** in the code, reviewed (`/mnt/project-files/reviews/bp5-okada-static-code-review-2026-11-30.md`) and approved by Andy, "approve the Okada test commit" (11-30 3:16 pm).
- **Code:** ba3f834a (the test's header comment). **Doc:** implementation 1, 3.7, 3.8. **Status:** active.

### D-04 · 2026-11-30 · Run in the idle clone

- **Decision:** run the test on Vista in the idle clone `seas-mfem-scec-benchmarks`, linking the bp5qd clone's PETSc read-only and rebuilding MFEM in the job.
- **Why:** the bp5qd clone was running QD/FD jobs; the idle clone had no PETSc/MUMPS build.
- **Decided by:** Andy, "submit the Okada job in the idle clone" (11-30 3:16 pm, same message as D-03).
- **Code:** ba3f834a; job 1183594. **Doc:** implementation 3.10, 4. **Status:** active.

### D-05 · 2026-12-02 · Target traction at the fault trace

- **Decision:** none yet. The top-edge nodes carry about 0.55 $\mu\,\partial_xS$ of dip traction; the exact field gives 0 on the surface and about 0.21 $\mu\,\partial_xS$ along the fault.
- **Why open:** Andy, 12-01 9:48 am: "this needs careful thinking before proceed". Literature search (12-01) found no published treatment of this junction for faults.
- **Decided by:** open, Andy.
- **Code:** none. **Doc:** theory T5; implementation 5. **Status:** open: target value, then whether and how to change the operator shared with Tandem.

### D-06 · 2026-12-06 · Mirror mesh instead of half-domain code

- **Decision:** test BP5-FD on a mesh mirror-symmetric about the fault (Tandem's geometry on $y\ge0$, reflected) with the code as it is; the half-domain solver code of plan rev1 is not built.
- **Why:** on a mirror mesh the discrete solution of BP5 is exactly antisymmetric, the same as the half-domain model (plan rev1, Result 3); the half-domain code would only halve the cost. The corner (fault-trace) treatment works on the full mesh as well and stays a separate part (D-05).
- **Decided by:** Andy, "but why we don't test BP5-FD on mirror mesh? is that the same?" and "then we don't need this half geometry construction" (12-06 9:36-9:37 am).
- **Code:** this commit. **Doc:** implementation/mirror-mesh.md. **Status:** active.
