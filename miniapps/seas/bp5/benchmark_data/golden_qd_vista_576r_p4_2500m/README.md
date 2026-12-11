# BP5-QD p = 4 on Tandem's 2500 m mesh, 0 to 1800 yr, Vista 576 ranks (jobs 1176246 + 1179717)

Produced from commit `a9b72e732851378becb5fb5a1c4b0c7e7ec73433` (branch `scec-benchmarks`) of
https://github.com/chunhuizhao478/seas-mfem:
https://github.com/chunhuizhao478/seas-mfem/commit/a9b72e732851378becb5fb5a1c4b0c7e7ec73433

Every result here comes from the binary `seas_fd_cycle_driver` built at a9b72e73 (build job 1176245); the driver's
raw output headers, catalog and run summary of both links record `commit: a9b72e73...`. The SCEC upload headers say
`version=4dbe973b...` instead: the job script passes the checkout HEAD of the link that runs the export (link 2) as
`--version` (see below).

The two links ran from checkouts at two commits:

- Link 1 (1176246): checkout HEAD a9b72e73, binaries built at a9b72e73.
- Link 2 (1179717): checkout HEAD `4dbe973b5d82c1fd149b05ab261cda7d7d612310`
  (https://github.com/chunhuizhao478/seas-mfem/commit/4dbe973b5d82c1fd149b05ab261cda7d7d612310), binaries built at
  a9b72e73. Between a9b72e73 and 4dbe973b only six new files changed, all under `config/fd_cycle/` and
  `jobs/fd_cycle/` for other runs (BP5-FD p2/p3/p4 decks and jobs and one BP5-QD patch-edge deck); no source file changed. The job script, build
  scripts and deck used here are byte-identical at both commits (checked with `git diff a9b72e73 4dbe973b -- <file>`),
  so link 2 ran the same code, deck and job script as link 1.

The Vista checkout (`$WORK/seas-mfem-scec-benchmarks-bp5qd`) had no uncommitted changes in tracked files; the only
untracked files were the build's `miniapps/seas/seas_fd_cycle_driver` and `miniapps/seas/BUILD_COMMIT_VISTA`
(= a9b72e73). The job script refuses to run otherwise (clean tree, HEAD on a remote-tracking branch, binaries
built at a commit present in the checkout and no source change since that build).

This README was written on 2026-12-04, after the run, from the job logs, sacct and the commits.

## Contents

- `scec_upload/`: the SCEC upload files of the BP5 description, section 4 (30 files): `fltst_strk*dp*.dat` (10 on-fault
  stations), `blkst_strk*.dat` (9 off-fault stations), `global.dat` (domain A source), `catalog.dat` (8 events),
  `slip_2_depth.dat`, `slip_3_depth.dat`, `stress_2_depth.dat`, `stress_3_depth.dat` and the `_strike` four (profiles),
  `rupture.dat` (event 1). Headers: problem SEAS Benchmark BP5-QD, code seas-mfem (seas_fd_cycle_driver), version
  4dbe973b... (link 2's checkout HEAD; same source as a9b72e73), date 2026/12/03, modeler Chunhui Zhao, element_size 2500 m, polynomial_degree 4. Written by the job script's own
  export call at the end of link 2.
- `jobs/`: the job script, build scripts, memory-log helper and deck exactly as at the commit, plus the Slurm out/err
  of the build (1176245), the two run links (1176246, 1179717), and for the H-matrix cache the earlier build (1173531)
  and the cancelled job that wrote the cache (1173532).
- `logs/`: the driver logs of both links (`run_<job>.log`; they contain NUL bytes, read with `tr -d '\000'` or
  `grep -a`), per-node memory logs, the event catalog and the events file (rupture area, average stress drop, slip).
- `compare/`: station comparison against Tandem P4 2.5 km, Tandem P6 4 km, Tri-BIE and EQsim to 1800 yr (PDF, event
  summary `summary.txt`, plotting script `bp5qd_std.py`).
- `MANIFEST.sha256`: sha256 of every file here. The 28 `scec_upload/` files are on Zenodo (see the end of this README); until they are restored, check with `sha256sum -c --ignore-missing MANIFEST.sha256`.

Not included (on Vista in the run folder `$SCRATCH/scec_bp5/qd_p4_2500m_1800_1176246`):
`bp5_qd_p4_2500m_1800yr_fault_snapshots.vtkhdf` (285 MB), `..._surface_snapshots.vtkhdf` (118 MB), the raw `*.txt`
outputs (310 MB), the per-rank checkpoints and the H-matrix cache (15.0 GB).

## Jobs

- Cluster: Vista (TACC), partition gg, account EAR24034, 4 nodes x 144 = 576 MPI ranks (ibrun), 48 h Slurm limit,
  driver wall limit 162000 s.
- Build 1176245 (`vista_build.sbatch`), 2026-11-28T02:55:09: `[build_vista] done: deps mfem seas at commit a9b72e73...`,
  `test_cycle_bench_run: PASSED`, `total 8099 s, failing steps: 0`.
- Link 1: job 1176246, nodes i618-[023-024,031-032], 2026-11-28T09:07:28 to 2026-11-30T06:07:48 (CST), a fresh run
  from t = 0 to 1188.7 yr (QD step 840296), stopped at the wall limit with a checkpoint (exit 8 after 162010 s, the
  designed hand-off), COMPLETED.
- Link 2: job 1179717, nodes i617-[133-134,141-142], 2026-12-02T15:11:54 to 2026-12-03T12:01:21 (CST), 1188.7 to
  1800 yr, restarted from link 1's checkpoint. Driver exit 0 after 74944 s with `status: done`, the job script wrote
  DONE ("reached tfinal: the chain is finished") and ran the SCEC export. COMPLETED.
- The `.err` files hold only `grep: ... binary file matches` (the job script's summary greps lack `-a` and the logs
  contain NUL bytes) and `cat: ..._switch.txt: No such file` (a QD-only run writes no regime switch file). Neither
  affects the results.

## Inputs

- Deck: `miniapps/seas/config/fd_cycle/bp5_qd_p4_2500m_1800yr.toml` (copy in `jobs/`): order 4, mesh_scale 1000,
  t_final 1800 yr (5.680368e10 s), IC scec_fd with eta V_i in tau0 and Tandem's V_i = 0.01, the QD regime only (no
  dynamic phases), MUMPS + PETSc TS rk5dp at atol 1e-8 (`tests/verification/petsc_ts_rk5dp_atol1e-8.cfg`) with the
  Green's-function H-matrix stage operator (eps 1e-10, checked against the solve path every 10000 stages).
- Mesh (path relative to `miniapps/seas`, in km, scaled x 1000; 13503 tets, 1708 fault triangles), sha256:

```
072a13b6f9bf9e1642ad779e5b86f1ef3d53ac94dea1c37ce5d2d57475476142  bp5/mesh/reference/bp5_tandem_2500m.msh
```

- H-matrix cache (read, not built, by both links): `$SCRATCH/scec_bp5/bp5_qd_p4_2500m_h1e-10.bin`, 15026589696
  bytes (Vista: /scratch/10024/zhaochun/scec_bp5/). It was built and written by job 1173532 (commit
  `39422639af761b25bcdf6cfd8721a62c0c993941`, build job 1173531), which was then cancelled.
  Between 39422639 and a9b72e73 the source changes are in `cycle/checkpoint.hpp`, `cycle/cycle_config.hpp` and
  `cycle/fd_cycle_output.hpp` (station rows on slip-rate change, row_dlog10_V), plus the unit test
  `tests/cycle/test_cycle_bench.cpp`, and the deck gained output-only keys (row_dlog10_V); none in the Green's
  function or the H-matrix. The run's own checks agree: link 2 reports `[QD-GREEN] stages 2465182, checks 246, largest rel.
  difference to the solve path: shear 1.295e-09, normal 1.220e-09`.

## Build

- Binary `miniapps/seas/seas_fd_cycle_driver`, sha256 1dcd3ffdc83845805556123184c1e11eb1240532b4506edfc082faff9a269142.
- Modules: gcc/13.2.0 openmpi/5.0.11 nvpl/26.9 cmake/3.31.5.
- Built by `sbatch vista_build.sbatch` from `miniapps/seas/jobs/fd_cycle` (which calls `build_vista.sh`); its log is
  `jobs/fdc_build_1176245.out`.

## Run

From `miniapps/seas` (as in `vista_qd_p4_2500m_1800yr.sbatch`):

```
ibrun ./seas_fd_cycle_driver --deck config/fd_cycle/bp5_qd_p4_2500m_1800yr.toml \
   --output-dir $SCRATCH/scec_bp5/qd_p4_2500m_1800_1176246 \
   --qd-green-hcache $SCRATCH/scec_bp5/bp5_qd_p4_2500m_h1e-10.bin --wall-limit 162000 --log-every 1000
# link 2 adds: --restart $SCRATCH/scec_bp5/qd_p4_2500m_1800_1176246/bp5_qd_p4_2500m_1800yr
```

Run summary (link 2): 1234992 TS steps, 50608 step rejections, 0 dynamic phases, 8 events, fault and surface
snapshots 181 each, `status: done`.

## SCEC export

Run by the job script at the end of link 2, from `miniapps/seas` at the same checkout:

```
python3 cycle/scec_bp5_export.py $SCRATCH/scec_bp5/qd_p4_2500m_1800_1176246 bp5_qd_p4_2500m_1800yr \
   $SCRATCH/scec_bp5/qd_p4_2500m_1800_1176246/scec --modeler "Chunhui Zhao" \
   --problem "SEAS Benchmark BP5-QD" --element-size "2500 m" --order 4 --version <HEAD>
```

(`<HEAD>` = 4dbe973b5d82c1fd149b05ab261cda7d7d612310, link 2's checkout HEAD.)

61037 rows per time series, 0 repeated times dropped; depth profiles 4133 rows x 41 points, strike profiles 4133 rows
x 77 points; rupture.dat 5207 positions (of 25620 fault DOF rows) from the event-1 file.

## Results against the references (see `compare/`)

- Event starts (yr): 0, 237.94, 475.59, 713.28, 950.98, 1188.68, 1426.39, 1664.09. Mean interval from the 2nd event
  237.69 yr against Tri-BIE 238.28 (-0.25 %), Tandem P4 2.5 km 239.56 (-0.8 %), Tandem P6 4 km 231.61, EQsim 225.12.
- Coseismic slip per event (onset + 1000 s minus onset - 60 s): 7.385 m at strk+00dp+10 (Tandem P4 7.454, Tri-BIE
  7.263) and 5.285 m at strk+00dp+00 (Tandem P4 5.295, Tri-BIE 5.329).
- Known open item: the dip-direction fault traction at the free-surface edge. The SIPG/Nitsche fault traction
  (Tandem Eq. 23a) is projected to nodal fault DOFs that include the top edge, where the fault meets the
  traction-free surface. There the exact field is discontinuous: an Okada near-trace probe gives an along-fault
  limit of about 0.21 mu dS/dx, while the static Okada check (job 1183594) gives our top-edge nodal traction at about
  0.55 mu dS/dx, the same in the three runs done (p = 3 and 4 at 2.5 km, p = 2 at 1 km). Without the top-edge row
  the near-surface error drops from about 0.5 to 0.05-0.10.
- In this cycle run the surface dip slip matches Tandem P4 (for example 0.318 vs 0.320 m at strk-36dp+00 at
  900 yr) and is 0.4-1.1 % of the strike slip at the surface stations at 900 yr; Tri-BIE keeps it near 0 and EQsim gives
  -0.22 to +0.17 m (`compare/`, page 2). It is suspected to come from the top-edge traction, but the effect in the
  cycle has not been measured, and the target value at the trace is an open decision (D-05 in the docs commit
  e7d791e9, "Docs: BP5 dip slip, static Okada check", `miniapps/seas/docs/features/bp5-dip/`).

## Raw data on Zenodo

The 28 large raw output files of this run (each 1 MB or more) are not in git. They are in zip `seas-gold-bp5` of Zenodo record [10.5281/zenodo.25076243](https://doi.org/10.5281/zenodo.25076243), byte for byte as at commit `6893f536`. Restore them with `python3 miniapps/seas/large_data/fetch_large_data.py seas-gold-bp5` (checked against `miniapps/seas/large_data/MANIFEST.sha256`).
