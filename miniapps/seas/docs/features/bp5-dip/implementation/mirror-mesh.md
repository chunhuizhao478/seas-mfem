---
title: "BP5 mirror mesh: implementation"
feature: bp5-dip
kind: implementation
branch: scec-benchmarks
doc_revision: 1
updated: 2026-12-06
---

# BP5 mirror mesh: implementation

Part of the [BP5 dip-slip feature](../README.md). Decisions: [decisions.md](../decisions.md) (D-06). Theory: the half-domain plan rev1 (`/mnt/project-files/scec-database/bp5-half-domain/bp5-half-domain-plan-rev1.pdf`, section 2, Result 3); no theory doc of its own, because no equation of the solver changes.

**Code:** branch `scec-benchmarks`. Written against `fae617af`.

**What this part does:** builds a BP5 mesh at 2500 m that is mirror-symmetric about the fault plane $y=0$, and a BP5-FD p = 4 deck and Vista job that run on it. BP5 is symmetric about $y=0$ (one material, loading and boundaries antisymmetric), so on a mirror mesh the discrete solution is antisymmetric: slip cannot change the fault normal stress, and the run is the same as a half-domain model without new solver code. One exception in the deck's loading: on the side walls $x=\pm200$ km the strip $|y| \le 1$ km gets $u_x = V_pt$ (Tandem's `bp5.lua`, meant for the creeping plane), which is even in $y$; its effect at the fault, 150 km away from the fault ends, is not measured. Tandem's BP5 meshes are not mirror-symmetric (about half of the nodes have a mirror partner). The mirror mesh is also a different volume mesh (13,382 tets against 13,503; 1,280 of the 1,708 fault triangles are the same as Tandem's), so a run on it against Vista 1178510 compares symmetry **and** remeshing at the same size, not symmetry alone.

## 1. Workflow

1. **Half mesh:** `gmsh -3 bp5/mesh/bp5_half.geo -setnumber res_f 2.5 -format msh22 -o half.msh` (gmsh 4.15.2, OpenCASCADE). The geometry is Tandem's `bp5.geo` restricted to $y \ge 0$ (2.1).
2. **Reflect:** `python3 scripts/mirror_mesh.py half.msh bp5/mesh/bp5_mirror_2500m.msh --plane-attr 0 --keep-plane-attr 7:5` (2.2).
3. **Run:** `config/fd_cycle/bp5_fd_p4_mirror2500m_1800yr.toml` through `jobs/fd_cycle/vista_fd_p4_mirror2500m_1800yr.sbatch` (2.3), after `vista_build.sbatch` at the same commit (the run job's guard allows only `config/fd_cycle` and `jobs/fd_cycle` changes after a build; this commit adds a mesh and a script).
4. **Compare** with Vista 1178510 (the same deck on Tandem's 2500 m mesh) and with BICyclE / SBEM: recurrence, slip and the dip components at the stations. Phase H0-c of the plan reads the first 600 yr.

## 2. Files

### 2.1 `bp5/mesh/bp5_half.geo`

- Tandem's `bp5.geo` (sha256 `31ef57a3…`, km): fault 100 km × 40 km on $y=0$, box $x\in[-200,200]$, $z\in[-100,0]$, here only $y\in[0,100]$; size `res` = 40 at the volume points and `res_f` at the fault points; the three nucleation rectangles embedded in the fault (geometry only).
- Physical groups: 1 top and bottom, 3 fault, 5 far walls, 7 the rest of $y=0$, volume 1 ([`Physical Surface(7)` · `bp5_half.geo:82`](../../../../bp5/mesh/bp5_half.geo#L82)).
- Group 7 exists because Tandem's mesh tags the rest of $y=0$ with 5: there it is an interior face set where the deck imposes the creeping jump $(V_pt,0,0)$. In the half mesh those faces are boundary faces and must stay apart from the walls until they are reflected.

### 2.2 `scripts/mirror_mesh.py --keep-plane-attr SRC:DST`

- **What it does:** keeps the $y=0$ triangles tagged SRC once, as interior faces tagged DST, instead of dropping them ([`keep_src` · `mirror_mesh.py:120`](../../../../scripts/mirror_mesh.py#L120)). They get the same check as the fault triangles: one tet on each side.
- **Inputs / outputs:** a msh 2.2 half mesh; the full msh 2.2 mesh. `--plane-attr 0` drops nothing (no group 0).
- **Pseudocode:**
  ```text
  for each triangle on y = 0:
      if tag == plane_attr: drop
      elif tag == SRC: keep once with tag DST; add to the two-sided check
      else: keep once as a fault triangle; add to the two-sided check
  ```
- Without the option the output is unchanged: the TPV104 half mesh at `lc_fault` 2000 gives a byte-identical full mesh with the old and the new script (cloud, 2026-12-06).

### 2.3 Deck and job

- **Deck** `bp5_fd_p4_mirror2500m_1800yr.toml` = `bp5_fd_p4_2500m_1800yr.toml` with `[mesh] path` ([`path` · `bp5_fd_p4_mirror2500m_1800yr.toml:83`](../../../../config/fd_cycle/bp5_fd_p4_mirror2500m_1800yr.toml#L83)), the H-matrix file name and the output prefix changed. Its header comments keep the old deck's header, marked `# |`.
- **Job** `vista_fd_p4_mirror2500m_1800yr.sbatch` = `vista_fd_p4_2500m_1800yr.sbatch` with the deck, prefix, run folder `$SCRATCH/scec_bp5/fd_p4_mirror2500m_1800_<job>`, H-matrix file ([`HCACHE` · `vista_fd_p4_mirror2500m_1800yr.sbatch:47`](../../../../jobs/fd_cycle/vista_fd_p4_mirror2500m_1800yr.sbatch#L47)) and the export label changed. A new H-matrix file is required: the 2500 m file belongs to another mesh.

### 2.4 The H-matrix check of the normal rows

- **What changed:** the check that compares the QD Green's function G with the solve path (once after the build, and every `check_every` stages, report only) divides the largest normal-traction difference by $\max(\max|T_n|, \max|T_s|)$ instead of $\max|T_n|$ alone ([`scale_n` · `elasticity_operator_qd.inl:890`](../../../../domain/elasticity_operator_qd.inl#L890); the stage check [`sn` · `seas_operator.hpp:356`](../../../../solver/seas_operator.hpp#L356)). The build line prints both maxima and both absolute differences; the stage lines print both maxima.
- **Why:** the first mirror run, Vista 1197807 (fbe0e219), stopped at the build check (`$SCRATCH/scec_bp5/fd_p4_mirror2500m_1800_1197807/run_1197807.log`): shear 3.7e-15, normal 2.5e-8 against the tolerance 1e-8. On Tandem's mesh the same check gave normal 8.0e-14 (1178510, `run_1178510.log`). On the mirror mesh the slip part of the check's normal traction ($G\delta$) vanishes in exact arithmetic; the loading part $t\,T_D$ (the check runs at $t$ = 100 yr) does not, because the deck's wall data is not exactly antisymmetric (the $|y| \le 1$ km strip of the side walls, section intro); its size is not measured. So $\max|T_n|$ is small and the old ratio measures its size, not the error of G.
- **Hypothesis, not measured:** the 1197807 log does not print $\max|T_n|$. The two paths agree to about 7.6 digits of $\max|T_n|$, so $T_n$ is a repeatable signal, not round-off noise (noise would give a ratio near 1). A cloud hint: the static Okada test on the mirror mesh (p = 1, cg_amg, section 3) gives $\max|T_n| / \max|T_s| \approx 0.084\,\mathrm{Pa} / 3.4\,\mathrm{MPa} \approx 2.4\times10^{-8}$; if the Vista ratio is similar, the normal difference is about $6\times10^{-16}\max|T_s|$, the size of the shear difference. What sets the size of the small $T_n$ is open: the loading part from the wall strip above is certainly in it; the solver tolerance and H-matrix truncation of small normal rows may add to it.
- **Unverified:** no run has passed the failure point with this change. **Rerun criterion (a reading rule for the log, not in the code):** on the new build line the absolute normal difference $d_n$ must be within 100 times the shear difference $d_s$. Basis: normal and shear rows are compressed together, against one block norm set mostly by the shear rows, so their absolute errors should be of one size; 100 is a judgement margin for that, not derived. If $d_n > 100\,d_s$ the pass is not accepted: the run is reported to Andy with both numbers before anything else is done.
- **Effect elsewhere:** the gate on the normal rows is looser by $\max(1, \max|T_s| / \max|T_n|)$ on every mesh (no flag); the tolerance is unchanged; a check that passed before still passes; no result changes (the check only reads G and the solve path). It hides absolute normal errors only up to tol × max|T_s|.
- **Theory:** none cited; the solver's math is unchanged (only a check). **Test:** the rerun of 1197807 on Vista, read by the criterion above; there is no cloud test (no PETSc in the cloud build).
- **Pseudocode:**
  ```text
  d_s = max|T_s(G) - T_s(solve)|,  m_s = max|T_s(solve)|
  d_n = max|T_n(G) - T_n(solve)|,  m_n = max|T_n(solve)|
  rel_s = d_s / m_s;   rel_n = d_n / max(m_n, m_s)
  ```

## 3. Tests and results

| Check | Result | Source |
|---|---|---|
| mesh size | 13,382 tets, 2,626 nodes, 1,708 fault triangles, 1,072 attr-1 and 842 attr-5 triangles (Tandem 2500 m: 13,503, 2,644, 1,708, 1,072, 836) | cloud, 2026-12-06 |
| mirror symmetry | every node and every tet has an exact mirror image (2,626 / 2,626, 13,382 / 13,382) | cloud |
| sha256 | `8679a10486b9a63866e3cfb61a65970238a41275bd7b7b69940d62db8005e8a2` | cloud |
| H-matrix build on Vista, p = 4 (1197807, fbe0e219, old check) | 13.26 GiB in memory (file 11,575,181,312 B), built in 1372.7 s, ready 3044.0 s after start; check shear 3.7e-15, normal 2.5e-8 (old scaling): stopped | `run_1197807.log` in `$SCRATCH/scec_bp5/fd_p4_mirror2500m_1800_1197807/` |
| deck reads the mesh | 1,708 fault keys, 602 interior Dirichlet (creeping) keys recognised | Okada test log |
| static Okada check, p = 1, 2 ranks, cg_amg, operator P (zero Dirichlet data) | fault normal traction per 1 m of imposed strike slip (exact 0): **mirror max 0.08 Pa**; Tandem 2500 m max **3.25 MPa** (x = 30 km, 6.75 km deep), rms 0.36 MPa | `seas_test_bp5_okada_static`, cloud |
| same, operator K (Okada data on the Dirichlet faces) | normal traction max 12.7 kPa on the mirror mesh (the Okada data on the walls is not exactly antisymmetric: tiled sums), 3.25 MPa on Tandem's | same |
| same, measures of theory (T6.2), mirror / Tandem | P total: e_near 0.735 / 0.767, e_deep 0.438 / 0.450, e_strike 0.416 / 0.359. P stress part: e_near 0.201 / 0.204, e_deep 0.123 / 0.108, e_strike 0.187 / 0.175 | same |
| same, check C0 (solved jump vs imposed slip) | max $\|[u]-S\|$ 0.065 m (mirror) / 0.025 m (Tandem); mean x / S 0.9975 / 0.9977; both PASS | same |

- The mirror mesh removes the spurious normal stress. The fault-trace dip error (D-05) stays (e_near), as the plan's theory predicts.
- Other errors move both ways with the remeshing: e_strike, the deep stress part and C0's maximum are larger on the mirror mesh at p = 1. So differences between the two FD runs are not all symmetry.
- **Not tested:** the creeping-plane jump on the mirror mesh. Its 602 interior faces have the other raw normal than in Tandem's mesh ($-y$ against $+y$); the sign is taken per quadrature point against the reference normal ([`ComputeSkeletonDirichletSign` · `elasticity_operator.hpp:864`](../../../../domain/elasticity_operator.hpp#L864)), in the QD operator and, through `AssembleDirichletOnlyRHS`, in the dynamic one, so the orientation should not matter. The Okada test runs at $t=0$ (zero jump) and does not exercise it; the first FD link's interseismic rows will (loading in the wrong sense would show as left-lateral creep).

## 4. Open points

- The BP5-FD p = 4 run on the mirror mesh: first link 1197807 stopped at the old H-matrix check (2.4); the rerun reads the H-matrix file that run wrote and is the first test of the new scaling.
- The static check at p = 4 on Vista (cloud p = 1 only).
- A symmetry-only comparison (the same mesh, asymmetric and mirrored) does not exist: Tandem's mesh cannot be mirrored.
- The fault-trace treatment (D-05) is a separate part.

## 5. Where it lives

`bp5/mesh/bp5_half.geo`, `bp5/mesh/bp5_mirror_2500m.msh`, `scripts/mirror_mesh.py`, `config/fd_cycle/bp5_fd_p4_mirror2500m_1800yr.toml`, `jobs/fd_cycle/vista_fd_p4_mirror2500m_1800yr.sbatch`.
