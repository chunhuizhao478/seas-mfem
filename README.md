<p align="right"><a href="https://www.scec.org"><img src="miniapps/seas/docs/media/scec_logo.png" width="110" alt="Statewide California Earthquake Center logo"></a></p>

# SEAS-MFEM

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25108854.svg)](https://doi.org/10.5281/zenodo.25108854)

**Earthquake-cycle and dynamic-rupture simulation on top of [MFEM](https://mfem.org).**

**Author:** developed by **Chunhui Zhao**, Postdoctoral Researcher at the [Statewide California Earthquake Center (SCEC)](https://www.scec.org).  
**Contact:** [zhaochun@usc.edu](mailto:zhaochun@usc.edu)

> [!WARNING]
> SEAS-MFEM is under heavy development. Its features, input decks, options and output formats are subject to change without notice.

This repository is a fork of MFEM. Its application lives in [`miniapps/seas/`](miniapps/seas/): a parallel discontinuous Galerkin (DG) code for faults with rate-and-state or slip-weakening friction. It runs three kinds of problems:

- **Quasi-dynamic earthquake cycles (SEAS):** thousands of years of slow loading, nucleation and earthquakes, with radiation damping in place of inertia.
- **Fully dynamic rupture:** single events with elastic waves, on planar, branched and multi-fault geometries.
- **Fully dynamic earthquake cycles:** quasi-dynamic between events and full elastodynamics during them, switching on slip rate.

The code runs on CPUs (MPI) and NVIDIA GPUs (CUDA), and is tested on the TACC Vista and Horizon clusters.

> [!NOTE]
> **Preliminary results, code under development.** The 3-D and 2.5-D fully dynamic earthquake-cycle simulations below run on code branches that are still under development and are **not yet committed to this repository**. The figures show work in progress and may change.

<p align="center">
  <img src="miniapps/seas/docs/media/ucerf3d_fault_slip_rate.gif" width="49%" alt="Fault slip rate, 3-D UCERF fault model">
  <img src="miniapps/seas/docs/media/ucerf3d_surface_velocity.gif" width="49%" alt="Free-surface velocity, 3-D UCERF fault model">
</p>
<p align="center"><em>Preliminary 3-D fully dynamic earthquake cycle on a UCERF fault geometry: fault slip rate (left, log scale) and free-surface velocity (right) during one rupture.</em></p>

<p align="center">
  <img src="miniapps/seas/docs/media/ucerf2p5d_event24_fault_slip.gif" width="90%" alt="Event 24 (Mw 7.45): slip rate and slip of the event on the 2.5-D UCERF SAF-SJF fault system">
</p>
<p align="center">
  <img src="miniapps/seas/docs/media/ucerf2p5d_event14_fault_slip.gif" width="49%" alt="Event 14 (Mw 7.39)">
  <img src="miniapps/seas/docs/media/ucerf2p5d_event29_fault_slip.gif" width="49%" alt="Event 29 (Mw 7.36)">
</p>
<p align="center"><em>Preliminary results: 2.5-D UCERF San Andreas – San Jacinto fault system, fully dynamic earthquake cycle, constant-material base case (a = 0.008, Vista job 1202822). Events 24 (top, Mw 7.45), 14 (Mw 7.39) and 29 (Mw 7.36): slip rate (left, linear 0–2 m/s) and slip in the event (right), 0.5 s of simulated time per frame. The code runs on a development branch that is not yet in this repository.</em></p>

The code is verified against, and our results are contributed to, the SCEC benchmark suites: the [SEAS benchmarks](https://strike.scec.org/cvws/seas/) (sequences of earthquakes and aseismic slip) and the [SCEC/USGS Spontaneous Rupture Code Verification Project](https://strike.scec.org/cvws/) (dynamic rupture, TPV problems), where they can be compared with those of other codes.

## Features

| Area | What is there |
|---|---|
| Discretization | High-order DG elasticity (orders 1-4 in production runs) on unstructured tetrahedral meshes from Gmsh; interior-penalty (IP) and BR2 fluxes; 2D antiplane and 3D |
| Fault coupling | Nitsche coupling; upwind (Godunov) flux with an exact bimaterial Riemann solver; mixed flux |
| Friction | Rate-and-state (aging law, slip law with strong rate weakening), linear slip weakening, forced rupture, pore pressure, Prakash-Clifton regularization; per-node parameters from HDF5 |
| Time integration | Adaptive Dormand-Prince RK45 and PETSc TS (quasi-dynamic); central difference, ADER and RK4/RK45 (dynamic); clustered local time stepping |
| Materials and rheology | Heterogeneous and bimaterial media, velocity models from HDF5 or CVM tables; Drucker-Prager plasticity |
| Boundaries | Free surface, Dirichlet, absorbing (dashpot) and PML |
| Quasi-dynamic solvers | Assembled stiffness with MUMPS; Green's-function and H-matrix operators for long cycles |
| Hardware | CPUs (MPI) and NVIDIA GPUs (CUDA); tested on TACC Vista and Horizon |
| Parallel and I/O | MPI; checkpoint and restart; SCEC station files; ParaView VTU/PVD and VTKHDF (zfp or deflate) snapshots |

## Drivers

| Binary | Use |
|---|---|
| `seas_driver` | Quasi-dynamic cycles (BP1, BP2, BP5), configured by a TOML deck |
| `seas_fd_cycle_driver` | Fully dynamic cycles (BP5-FD) |
| `seas_nitsche_dyn_driver` | Dynamic rupture with Nitsche coupling and central-difference time stepping (TPV5/205, 6, 7, 12, 15, 22, 26, 27, 31, 102, 104) |
| `seas_spatial_dyn_driver` | Dynamic rupture with spatially varying material, prestress and friction; ADER/RK, upwind or mixed flux |
| `seas_tpv102_driver`, `seas_tpv104_driver`, `seas_tpv205_driver` | Earlier benchmark-specific ADER + Godunov drivers |

## Benchmarks

Gold runs are kept in `miniapps/seas/<benchmark>/gold/<run>/`. Each folder's README names the commit, cluster job, job script, deck and mesh (with sha256) it was produced from, so every result can be reproduced from GitHub.

| Benchmark | Physics | Gold runs |
|---|---|---|
| BP1, BP2 | 2D antiplane quasi-dynamic cycle | comparisons in `bp1/`, `bp2/` |
| BP5-QD | 3D quasi-dynamic cycle, 1800 yr | p = 4, 2.5 km (Vista) |
| BP5-FD | 3D fully dynamic cycle, 1800 yr | p = 2, 1 km (Vista) |
| TPV5/205 | slip weakening, heterogeneous prestress | 8 runs, p = 1-3 |
| TPV6, TPV7 | bimaterial fault | mixed flux and upwind, p = 1 |
| TPV12, TPV15 | dipping fault; branching fault with LTS | p = 3 |
| TPV22 | fault stepover | p = 3 |
| TPV26, TPV27 | depth-dependent prestress; elastic and Drucker-Prager plasticity | p = 2, p = 3 |
| TPV31 | layered velocity model | p = 1-3 |
| TPV102, TPV104 | rate-and-state (aging; slip law with strong rate weakening) | 7 runs each, p = 1-3, with LTS |

<p align="center">
  <img src="miniapps/seas/tpv205/gold/nitsche-kv0p1_p3_cd_pc_200m_jobid1080361_gitb50741b/plots/tpv205_200m_p3_vista1080361_p01_overview.png" width="900" alt="TPV205 slip rate at 16 on-fault stations">
</p>
<p align="center"><sub><b>TPV205:</b> strike slip rate at the 16 on-fault stations. Nitsche p = 1-3 and mixed-flux runs against DRDG3D (100 m and 200 m).</sub></p>

## Build

Requirements: MPI, METIS 5, hypre, LAPACK, MUMPS and PETSc, HDF5, and Python 3 with numpy and h5py for tests and plots. The SEAS Makefile builds against a parallel MFEM in the repository root.

```bash
git clone --recurse-submodules https://github.com/chunhuizhao478/seas-mfem.git
cd seas-mfem
make config MFEM_USE_MPI=YES MFEM_USE_METIS_5=YES MFEM_USE_MUMPS=YES MFEM_USE_PETSC=YES   # add the library paths of your system
make -j 16 parallel
cd miniapps/seas
make -j 16 seas_driver seas_nitsche_dyn_driver
make -f cycle/cycle.mk seas_fd_cycle_driver
```

[`miniapps/seas/jobs/fd_cycle/build_vista.sh`](miniapps/seas/jobs/fd_cycle/build_vista.sh) is a complete, tested build of every dependency on TACC Vista.

## Run

```bash
cd miniapps/seas

# dynamic rupture: TPV205, 200 m mesh, p = 3 (meshes are made from the .geo files with Gmsh)
gmsh -3 tpv205/mesh/tpv2053d_200m.geo -format msh22 -o tpv205/mesh/tpv2053d_200m.msh
mpirun -np 64 ./seas_nitsche_dyn_driver --config tpv205/configs/tpv205_nitsche.toml \
    --mesh tpv205/mesh/tpv2053d_200m.msh --order 3 --tfinal 12 --output-dir out_tpv205

# quasi-dynamic cycle from a TOML deck
mpirun -np 64 ./seas_driver config/bp5_production_new_driver.toml --override output.output_dir=out_bp5
```

Each gold folder's `jobs/` holds the exact job script and deck of that run.

## Tests

```bash
cd miniapps/seas
make test              # unit tests, a few minutes
make test-parallel     # MPI tests
make quick-check       # 8 ranks, 20 steps against a stored BP5 golden
make -f cycle/cycle.mk cycle-all
```

## Large data

Raw gold outputs and large meshes are archived on Zenodo, [doi:10.5281/zenodo.25076243](https://doi.org/10.5281/zenodo.25076243), in zips that keep their repository paths. Restore and check them with:

```bash
python3 miniapps/seas/large_data/fetch_large_data.py            # everything
python3 miniapps/seas/large_data/fetch_large_data.py --verify   # check files on disk
```

Other codes' SCEC reference results used by the comparison scripts are not redistributed here; download them from the [SCEC Code Verification](https://strike.scec.org/cvws/) or [SEAS](https://strike.scec.org/cvws/seas/) sites ([`REFERENCE_DATA.md`](miniapps/seas/large_data/REFERENCE_DATA.md) lists them).

See [`miniapps/seas/large_data/README.md`](miniapps/seas/large_data/README.md).

## Citing and license

If you use SEAS-MFEM or its results, please cite it: all releases are archived on Zenodo under [doi:10.5281/zenodo.25108854](https://doi.org/10.5281/zenodo.25108854) (v1.0: [doi:10.5281/zenodo.25108855](https://doi.org/10.5281/zenodo.25108855)), and GitHub's "Cite this repository" button gives the reference from [`CITATION.cff`](CITATION.cff). To cite the benchmark data, use [doi:10.5281/zenodo.25076243](https://doi.org/10.5281/zenodo.25076243).

Features under development are not yet in this repository. If you are interested in collaborating or in using capabilities that are not released, please contact [zhaochun@usc.edu](mailto:zhaochun@usc.edu).

SEAS-MFEM is distributed under the MFEM BSD-3 license (see [LICENSE](LICENSE) and [NOTICE](NOTICE)).

---

# About MFEM

The rest of this file is the original MFEM README.

                    Finite Element Discretization Library
                                   __
                       _ __ ___   / _|  ___  _ __ ___
                      | '_ ` _ \ | |_  / _ \| '_ ` _ \
                      | | | | | ||  _||  __/| | | | | |
                      |_| |_| |_||_|   \___||_| |_| |_|

                               https://mfem.org

[MFEM](https://mfem.org) is a modular parallel C++ library for finite element
methods. Its goal is to enable high-performance scalable finite element
discretization research and application development on a wide variety of
platforms, ranging from laptops to supercomputers.

We welcome contributions and feedback from the community. Please see the file
[CONTRIBUTING.md](CONTRIBUTING.md) for additional details about our development
process.

* For building instructions, see the file [INSTALL](INSTALL), or type "make help".

* Copyright and licensing information can be found in files [LICENSE](LICENSE) and [NOTICE](NOTICE).

* The best starting point for new users interested in MFEM's features is to
  review the examples and miniapps at https://mfem.org/examples.

* Instructions for learning with Docker are in [config/docker](config/docker).

Conceptually, MFEM can be viewed as a finite element toolbox that provides the
building blocks for developing finite element algorithms in a manner similar to
that of MATLAB for linear algebra methods. In particular, MFEM provides support
for arbitrary high-order H1-conforming, discontinuous (L2), H(div)-conforming,
H(curl)-conforming and NURBS finite element spaces in 2D and 3D, as well as many
bilinear, linear and nonlinear forms defined on them. It enables the quick
prototyping of various finite element discretizations, including Galerkin
methods, mixed finite elements, Discontinuous Galerkin (DG), isogeometric
analysis, hybridization and Discontinuous Petrov-Galerkin (DPG) approaches.

MFEM includes classes for dealing with a wide range of mesh types: triangular,
quadrilateral, tetrahedral and hexahedral, as well as surface and topologically
periodical meshes. It has general support for mesh refinement, including local
conforming and non-conforming (AMR) adaptive refinement. Arbitrary element
transformations, allowing for high-order mesh elements with curved boundaries,
are also supported.

When used as a "finite element to linear algebra translator", MFEM can take a
problem described in terms of finite element-type objects, and produce the
corresponding linear algebra vectors and fully or partially assembled operators,
e.g. in the form of global sparse matrices or matrix-free operators. The library
includes simple smoothers and Krylov solvers, such as PCG, MINRES and GMRES, as
well as support for sequential sparse direct solvers from the SuiteSparse
library. Nonlinear solvers (the Newton method), eigensolvers (LOBPCG), and
several explicit and implicit Runge-Kutta time integrators are also available.

MFEM supports MPI-based parallelism throughout the library, and can readily be
used as a scalable unstructured finite element problem generator. Starting with
version 4.0, MFEM offers support for GPU acceleration, and programming models,
such as CUDA, HIP, OCCA, RAJA and OpenMP. MFEM-based applications require
minimal changes to switch from a serial to a highly-performant MPI-parallel
version of the code, where they can take advantage of the integrated linear
solvers from the hypre library. Comprehensive support for other external
packages, e.g. PETSc, SUNDIALS and libCEED is also included, giving access to
additional linear and nonlinear solvers, preconditioners, time integrators, etc.

For examples of using MFEM, see the [examples/](examples) and [miniapps/](miniapps)
directories, as well as the OpenGL visualization tool GLVis which is available
at https://glvis.org.

## License

MFEM is distributed under the terms of the BSD-3 license. All new contributions
must be made under this license. See [LICENSE](LICENSE) and [NOTICE](NOTICE) for
details.

SPDX-License-Identifier: BSD-3-Clause <br>
LLNL Release Number: LLNL-CODE-806117 <br>
DOI: 10.11578/dc.20171025.1248
