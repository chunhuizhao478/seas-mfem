---
title: "CVM-SI wave propagation"
feature: cvmsi-wave
branch: scec-wave-propagation
updated: 2026-12-04
---

# CVM-SI wave propagation

Wave propagation from a point source through the SCEC CVM-SI velocity model (Los Angeles basin) with the explicit SIPG Nitsche wave operator, matrix-free at orders 1 to 6, on GPUs (Horizon) and CPUs (Vista). SeisSol runs the Manhattan Beach reference; the general-order matrix-free build is later ported to the rupture branches. Plan: wave plan rev7 (`/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`).

**Decisions:** [decisions.md](decisions.md).

## Workflow of the feature

1. **General-order kernels** (K1 to K3): matrix-free stiffness, damping and mass inverse for orders 1 to 6, stable step for orders 5 and 6, GPU build and checks.
2. **Order benchmark** (K4): cost of a step and error per period for each order, and the cost model that ranks the orders (theory: [theory/order-benchmark.md](theory/order-benchmark.md); code: [implementation/order-benchmark.md](implementation/order-benchmark.md)).
3. **Port to the rupture branches** (K5).
4. **Wave runs** (W1 to W7): the fault-free driver (W1; theory: [theory/wave-driver.md](theory/wave-driver.md); code: [implementation/wave-driver.md](implementation/wave-driver.md)), the point source (W2; theory: [theory/point-source.md](theory/point-source.md); code: [implementation/point-source.md](implementation/point-source.md)), then surface output, velocity model, stations, comparison with SeisSol.

## Parts and their docs

| Part | What | Commits | Docs |
|---|---|---|---|
| G0 | merge of the GPU dynamic branch | fe9a7e85 | to write |
| K1 to K3 | general-order matrix-free kernels, step for p5 and p6, GPU checks, team layout | … 862dcd9b, 3c0fbb63, 8f5e1e7b | to write |
| **K4** | **order benchmark, cost model, Vista rank diagnostic** | 3d5be583 … 8163ffec | **[theory](theory/order-benchmark.md) · [implementation](implementation/order-benchmark.md)** |
| **W1** | **wave driver without a fault and without a source** | 45df6dff | **[theory](theory/wave-driver.md) · [implementation](implementation/wave-driver.md)** |
| **W2** | **point source: source tool, load vector, hook in the operator** | the commit of this row | **[theory](theory/point-source.md) · [implementation](implementation/point-source.md)** |
| K5, W3 to W7 | port to rupture branches, surface output, wave runs | not started | written with the code |

K4, W1 and W2 are written (K4 was the part in work when the docs rule started, 12-02). Earlier parts are not back-filled. The wave runs target order 5 (decision D-08).
