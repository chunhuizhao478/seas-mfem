---
title: "BP5 dip slip"
feature: bp5-dip
branch: scec-benchmarks
updated: 2026-12-06
---

# BP5 dip slip

Our BP5 runs carry dip slip at the surface stations, the same as Tandem's (QD p4 −0.355 m at strk+16dp+00, 1100 yr), while the boundary-element codes are near 0. FD is about 1.7 times QD there (−0.61 m). This feature finds where it comes from and, once Andy decides, fixes it. Plan: BP5 dip Okada plan rev2 (`/mnt/project-files/scec-database/bp5-dip-okada/bp5-dip-okada-plan-rev2.pdf`).

**Written against:** `ba3f834a`. **Decisions:** [decisions.md](decisions.md).

## Workflow

1. **Static check** (done): the QD operator against Okada's half-space solution for an imposed strike-slip patch ([theory](theory/okada-static-check.md) · [implementation](implementation/okada-static-check.md)).
2. **Decide the target at the fault trace** (open, D-05): the exact traction has no single value where the fault meets the surface (theory T5).
3. **Mirror mesh** (built, run not submitted): BP5 on a mesh mirror-symmetric about the fault, which removes the mesh-asymmetry normal stress ([implementation](implementation/mirror-mesh.md), D-06).
4. **Cycle effect and fix**: not started; each step on Andy's word.

## Parts and their docs

| Part | What | Commits | Docs |
|---|---|---|---|
| **okada-static-check** | **static Okada check of the QD dip traction** | ba3f834a | **[theory](theory/okada-static-check.md) · [implementation](implementation/okada-static-check.md)** |
| mirror-mesh | BP5 2500 m mirror mesh, FD p4 deck and job | this commit | [implementation](implementation/mirror-mesh.md) |
| fault-trace traction | treatment of the top-edge nodes | not started | written with the code |
