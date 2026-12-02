---
title: "CVM-SI wave propagation"
feature: cvmsi-wave
branch: scec-wave-propagation
updated: 2026-12-02
---

# CVM-SI wave propagation

Wave propagation from a point source through the SCEC CVM-SI velocity model (Los Angeles basin) with the explicit SIPG Nitsche wave operator, matrix-free at orders 1 to 6, on GPUs (Horizon) and CPUs (Vista). SeisSol runs the Manhattan Beach reference; the general-order matrix-free build is later ported to the rupture branches. Plan: wave plan rev7 (`/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`).

**Decisions:** [decisions.md](decisions.md).

## Workflow of the feature

1. **General-order kernels** (K1 to K3): matrix-free stiffness, damping and mass inverse for orders 1 to 6, stable step for orders 5 and 6, GPU build and checks.
2. **Order benchmark** (K4): cost of a step and error per period for each order, and the cost model that ranks the orders (theory: [theory/order-benchmark.md](theory/order-benchmark.md); code: [implementation/order-benchmark.md](implementation/order-benchmark.md)).
3. **Port to the rupture branches** (K5).
4. **Wave runs** (W1 to W7): source, velocity model, attenuation, stations, comparison with SeisSol.

## Parts and their docs

| Part | What | Commits | Docs |
|---|---|---|---|
| G0 | merge of the GPU dynamic branch | fe9a7e85 | to write |
| K1 to K3 | general-order matrix-free kernels, step for p5 and p6, GPU checks, team layout | … 862dcd9b, 3c0fbb63, 8f5e1e7b | to write |
| **K4** | **order benchmark, cost model, Vista rank diagnostic** | 3d5be583 … f6b539c8 | **[theory](theory/order-benchmark.md) · [implementation](implementation/order-benchmark.md)** |
| K5, W1 to W7 | port to rupture branches, wave runs | not started | written with the code |

Only K4 is written (the part in work when the docs rule started, 12-02). Earlier parts are not back-filled.
