---
title: "2.5D heterogeneity in the earthquake-cycle model"
feature: hetero-2p5d
branch: fully-dynamic-fault-opening-hetergeneity
updated: 2026-12-02
---

# 2.5D heterogeneity in the earthquake-cycle model

The 2.5D in-plane UCERF cycle model (fault opening, Nitsche dynamic phase with LTS and PML, implicit QD option I) with a heterogeneous velocity model (CVM-S4.26) and a heterogeneous initial stress (so2 / SCEC CSM), both sampled at 10 km depth. Question: does heterogeneity give smaller events? Plan: heterogeneity plan rev 1 to rev 5 (project Library, `heterogeneity-plan-rev1.pdf` and later).

**Written against:** `b2911907`. **Decisions:** [decisions.md](decisions.md).

## Workflow of a run

1. **Inputs:** gridded velocity and stress fields at 10 km (`[velocity] kind = "grid"`, `[stress] kind = "grid_tensor"`), sampled per quadrature point.
2. **Set-up:** material and prestress on the mesh; the planar Green's function of the QD regime; option I's fault system, with its dense arrays held as the deck asks ([implementation/qd-green-storage.md](implementation/qd-green-storage.md)).
3. **QD regime:** implicit ESDIRK steps with contact (option I), `stage_guess = "safeguarded"`.
4. **Dynamic phase** at the slip-rate threshold; hand back to QD at the end of the event; 100 events per case (H5: base, +V, +S, +V+S).

## Parts and their docs

| Part | What | Commits | Docs |
|---|---|---|---|
| H0 to H3 | grid velocity and stress inputs, per-point material | (see plan rev 5) | to write |
| H4, H5 | decks and runs | 5eac046d, … | to write |
| A | safeguarded stage guess | c8795cc9 | to write |
| **B** | **dense Green's function storage: prebuilt gap columns, once per node** | 47cf17e8, 7048b5bd, b2911907 | **[theory](theory/qd-green-storage.md) · [implementation](implementation/qd-green-storage.md)** |

Only part B is written so far (docs rule of 2026-12-02: the part touched next is written first, no back-fill).
