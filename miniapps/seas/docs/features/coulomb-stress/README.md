---
title: "Coulomb stress change on nearby faults"
feature: coulomb-stress
branch: coulomb-stress
updated: 2026-12-02
---

# Coulomb stress change on nearby faults

This feature computes, for a given earthquake, the Coulomb stress change $\Delta\text{CFS} = \Delta\tau + \mu'\Delta\sigma_n$ (tension positive) on the large faults around it, and shows the result. There are two engines:

- **Engine A:** closed-form triangular dislocations in a half-space (Python, cutde).
- **Engine B:** a static slip-jump solve with seas-mfem in the CVM-S4.26 velocity model.

The verification event is the 2019 Ridgecrest M7.1. The target is the 2026-11-28 Mw 5.0 Manhattan Beach event. Plan: Coulomb stress plan rev4 (`/mnt/project-files/coulomb-stress/coulomb-stress-plan-rev4.pdf`).

**Written against:** `a7b91696`. **Decisions:** [decisions.md](decisions.md).

## Workflow

1. **Inputs (C1).** Read the event, build the source patches and their slip, build the receiver patches with normal and rake, and run the input gates (theory: [theory/c1-inputs.md](theory/c1-inputs.md); code: [implementation/c1-inputs.md](implementation/c1-inputs.md)).
2. **Engine A (C2).** Compute the strain at each receiver centroid from every source triangle, then the stress, then the shear and normal stress on the receiver (plan eqs. 13 and 14, then eqs. 5 to 7), then ΔCFS for $\mu' \in [0, 0.8]$.
3. **Ridgecrest check (C3).** Compare with Coulomb 3 on the Garlock fault and its neighbours.
4. **Figures and report (C4).** Maps, fault-surface plots and a table of receivers ranked by ΔCFS.
5. **Engine B (C5, C6).** A mesh with the CFM surfaces, a static solve with MUMPS in CVM-S4.26, and a comparison with Engine A.

## Parts and their docs

| Part | What | Commits | Docs |
|---|---|---|---|
| **C1** | **event, source and receiver inputs, input gates** | 2a4c4539, a7b91696 | **[theory](theory/c1-inputs.md) · [implementation](implementation/c1-inputs.md)** |
| C2 | Engine A: ΔCFS with cutde | not started | written with the code |
| C3 | Ridgecrest vs Coulomb 3 | not started | written with the code |
| C4 | figures and report | not started | written with the code |
| C5, C6 | Engine B: seas-mfem static solve in CVM-S4.26 | not started | theory before the code |
