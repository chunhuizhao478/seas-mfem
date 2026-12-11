# TPV102 gold: ADER O3 upwind p2, symmetric mesh, 200 m (Frontera job 7774567)

- Code: seas-mfem commit b09dbfcc14e5000d666fa0be59b6c13621c889c1 (b09dbfc, on GitHub in origin/nitsche-benchmarks);
  driver seas_spatial_dyn_driver via ibrun. Built, as the sbatch says, by jobs/spatial_dyn_build.sbatch clean-rebuild
  (deletes the driver's objects, then `make seas_spatial_dyn_driver -j48`; the binary actually used is not recorded).
- Deck: jobs/tpv102_p2_pureupwind_200m_hybrid_normal.sbatch (same file as in the repo at b09dbfc) with
  tpv102/configs/tpv102_spatial_p2.toml. Rate-and-state aging law (a 0.008 / b 0.012 in the core, a 0.016 outside 30 x
  15 km, Dc 0.02 m, f0 0.6); tau 75 MPa, sigma_n 120 MPa; 25 MPa gradual overstress over 1 s at 7.5 km depth.
  Numerics: order 2, ader_order 3, interior_flux "scalar", fault_iterator "substep", cfl 0.25 (cfl_safety "dg"). The
  TOML says mixed_flux "adjacent"; the sbatch overrides it with --mixed-flux none and adds --ader-order 3
  --time-integrator ader --fault-overint 0 --deriv-cache --shared-ck-recursion --tfinal 12 --mesh (no
  over-integration, no resample).
- Mesh: tpv102/mesh/tpv102_200m_hybrid.msh, not in the repo (the sbatch runs the gmsh command below if it is missing);
  tpv102/mesh/tpv102_200m_hybrid.geo at b09dbfc: y-mirror structured prism strip each side of the fault (5 layers over
  1 km, lc_fault 200 m) in an unstructured box (lc 5 km), ~170 MB per the sbatch. Element count, sha256 and gmsh
  version: not recorded.
- Run: Frontera (the sbatch does not name the machine; the commit that added these golds, 4eeec87, calls them Frontera references), partition normal, account EAR20006,
  12 nodes x 600 ranks, wall limit 48:00:00, job 7774567. Run date, wall time used and restart segments: not recorded
  (run commit dated 2026-06-05).
- results/: the 9 SCEC station files tpv102_station_flt_<strike km>_<depth km>.dat (n = negative), 149,131 to 150,074
  rows, 7.431e-5 s apart; the run stops short of 12 s (last row at t = 11.08 to 11.15 s by station), as the sbatch
  warned 48 h might, and no restart segment is recorded. No units in the header; values are SI (tau2 7.5e7 Pa at t =
  0). First lines of tpv102_station_flt_0_12.dat:
  ```text
  # TPV102 station: flt_0_12 (along_strike=0, down_dip=12000)
  # Columns: time slip1 slip2 V1 V2 tau1 tau2 sigma_n log10_theta
  # BP5 convention: 1 = dip (tangent1), 2 = strike (tangent2). TPV102 is pure strike-slip so V1/slip1/tau1 ~ 0 and the interesting physics is in column 2.
  ```
- plots/: tpv102_overview.png and tpv102_flt_<station>.png for the 9 stations (plot script not recorded).

## Reproduce

```bash
git checkout b09dbfcc14e5000d666fa0be59b6c13621c889c1
# MFEM itself must be built with PETSc + MUMPS (config/config.mk; see build_frontera.sh)
sbatch miniapps/seas/jobs/spatial_dyn_build.sbatch clean-rebuild
(cd miniapps/seas && gmsh -format msh22 -3 tpv102/mesh/tpv102_200m_hybrid.geo -o tpv102/mesh/tpv102_200m_hybrid.msh)
sbatch miniapps/seas/jobs/tpv102_spatial/upwind_ader/tpv102_p2_pureupwind_200m_hybrid_normal.sbatch
```

Output: miniapps/seas/tpv102/out_p2_aderO3_pu_200m_hybrid_<jobid>/tpv102_station_*.dat. Mesh, config and tfinal are
set at the top of the sbatch; TPV102_RESTART=<previous OUT>/cp continues past the wall limit (same -n 600). On another
cluster adjust the module lines, `LD_LIBRARY_PATH=${TACC_HYPRE_LIB}:...`, ibrun, -p normal and -A EAR20006; the sbatch
has no absolute paths.

Gold folder added in 4eeec87 (2026-06-12); README added 2026-10-17 by Chunhui Zhao's request (trace and reproduce every gold from its commit).

## Raw data on Zenodo

The 9 large raw output files of this run (each 1 MB or more) are not in git. They are in zip `seas-gold-tpv102-tpv104` of Zenodo record [10.5281/zenodo.25076243](https://doi.org/10.5281/zenodo.25076243), byte for byte as at commit `6893f536`. Restore them with `python3 miniapps/seas/large_data/fetch_large_data.py seas-gold-tpv102-tpv104` (checked against `miniapps/seas/large_data/MANIFEST.sha256`).
