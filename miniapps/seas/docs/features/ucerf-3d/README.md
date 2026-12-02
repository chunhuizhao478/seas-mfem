---
title: "3D UCERF fault-opening model"
feature: ucerf-3d
branch: fully-dynamic-fault-opening-3d
updated: 2026-12-02
---

# 3D UCERF fault-opening model

The 2.5D UCERF relax5k model (fault opening version B: contact, LTS, CFS-PML, relaxation, quench) carried to real 3D fault surfaces from UCERF3 FM3.1, to 25 km depth, with a constant stress tensor. The QD regime solves the whole volume at every stage with PCG, on CPU and GPU. Plan: UCERF 3D plan rev5 (`/mnt/project-files/ucerf-3d/plan-rev5/ucerf3d-plan-rev5.pdf`).

**Written against:** `28b6f40e`. **Decisions:** [decisions.md](decisions.md).

## Workflow of a run

1. **Mesh** (P0): `ucerf3d/build_ucerf3d_mesh.py` builds the fault surfaces, creep extension, walls and box; `check_ucerf3d_mesh.py` checks them.
2. **Set-up**: deck → `CycleConfig::Load`; fault frames from averaged vertex normals (P1.1); tip and depth zones (P1.2); constant-tensor prestress (P1.5); loading option A or B (P1.6).
3. **QD regime**: DP5 steps; each stage = right-hand side, **volume solve with PCG**, traction, friction (theory: [theory/qd-stage-solve.md](theory/qd-stage-solve.md); code: [implementation/qd-stage-solve.md](implementation/qd-stage-solve.md)).
4. **Switch to the dynamic phase** when the slip rate crosses the threshold: explicit SIPG Nitsche wave steps with contact (P1.3), PML band and LTS (P1.4), on the GPU (P1.7 to P1.11).
5. **Hand back** to QD when the event ends; repeat for 5 to 10 events.

## Parts and their docs

| Part | What | Commits | Docs |
|---|---|---|---|
| P0 | geometry and meshes | f17662b4 | to write |
| P1.1 | averaged vertex normals on 3D fault surfaces | 0539d6bb | to write |
| P1.2 | tip and depth a-field | 54810ae8 | to write |
| P1.3 | contact in the 3D dynamic phase | 53b5fc95 | to write |
| P1.4, P1.5 | PML band, LTS, tensor prestress in 3D | a7b99ca0 | to write |
| P1.6 | loading options A and B | 74809c13 | to write |
| P1.7 to P1.11 | dynamic phase on the GPU | fe2009c4 … 8f38de8d | to write |
| **Q1.1 to Q1.5** | **QD stage solve with PCG, CPU and GPU** | 79280a8a … 28b6f40e | **[theory](theory/qd-stage-solve.md) · [implementation](implementation/qd-stage-solve.md)** |
| Q2, P2 to P5 | pilot speed, pilot cycle, option I, BP5-FD, target | not started | written with the code |

Pilot status: only the QD stage solve is written, to test the format. The other rows are filled one part at a time if the format is kept.
