// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// cycle_config.hpp — fully dynamic BP5 cycle (plan rev 3, Section 3.3 a):
// CycleConfig::Load(deck).
//
// One TOML deck holds both parts of the run (rule M6):
//   - the shared sections, read by the existing loader
//     spatial::LoadSpatialFrictionConfig unchanged: [meta], [mesh],
//     [material_constant_fallback], [pore_pressure], [velocity], [stress],
//     [numerics], [time], [output], [boundary], [friction.rate_state];
//   - the new [cycle] section, read here.
//
// What the cycle takes from the shared sections:
//   [mesh] path, order;  [material_constant_fallback] lambda, mu, rho;
//   [pore_pressure];  [friction.rate_state] (the resolver's block);
//   [boundary] fault_attr, natural_attrs;  [time] tfinal, dt_initial;
//   [output] output_dir;  [stress] sigma_n_pa.
// [stress] is one of:
//   kind = "fault_local_prestress" with tau_strike_pa = tau_dip_pa = 0 and no
//     patches: the shear prestress is the steady state that BuildPrestress
//     computes, and a non-zero deck value would be ignored.  Its sigma_n_pa
//     must equal [friction.rate_state].sigma_n_default.
//   kind = "constant_tensor" (Chunhui Zhao, 2026-10-29): the global Cauchy
//     tensor sigma_xx_pa ... sigma_xz_pa (all six, tension positive), the
//     Nitsche driver's keys.  Its traction on every fault DOF, by the dynamic
//     operator's own projection (domain/fault_stress_projection.hpp), is the
//     prestress of both regimes: sigma0 and tau0 per DOF, |V_init| from
//     [cycle.fields] with the direction of -tau0 (the slip it drives), psi0
//     the balance at |V_init| (cycle/prestress.hpp, BuildTensorPrestress).
//     [friction.rate_state] must not set sigma_n_default (the tensor gives
//     sigma_n), [cycle.prestress].a must be "local" (a_max shapes the steady
//     state tau0, which the tensor replaces), and [[stress_region]] is
//     refused (the cycle reads one tensor).
//
// [cycle] keys (defaults in brackets):
//   ic                   "gold" | "scec_fd"                         [required]
//   switching            false: the QD regime only; true: the regime
//                        controller, which needs ic = "scec_fd".  The run
//                        starts dynamic at t = 0 if the QD balance's max V
//                        is above V_on (else in QD), switches back to QD at
//                        the end of each dynamic phase and to dynamic when
//                        the QD max V passes V_on again (P4), to t_final or
//                        [cycle.switch].max_dynamic_phases          [false]
//   qd_radiation_damping true; false is refused with "gold"         [true]
//   mesh_scale           vertex scale before the partition          [1.0]
//   plate_rate           Vp of the far-field and creep loading     [required]
//   device_step          the dynamic regime's step on the mfem device (UCERF
//                        3-D plan rev5, P1.7): the matrix-free product and
//                        the device fault of the Nitsche operator
//                        (SetMatrixFree, SetDeviceFault; the Nitsche driver's
//                        --matrix-free 1 --device-fault 1).  Needs an enabled
//                        device (--device cuda, or debug to check it on the
//                        CPU) and global time stepping; the operator refuses
//                        what its device step does not have yet       [false]
//   penalty_factor       IP penalty scale of BOTH regimes' K (one value,
//                        so the two stiffness matrices agree, plan 6.1) [1.0]
//   sigma_n_floor_pa     opt-in floor of the normal stress the friction law
//                        sees, in BOTH regimes [absent = off] (Chunhui Zhao,
//                        2026-10-30: the UCERF 2-D map-view run, sigma_n' < 0
//                        at trace bends).  > 0 Pa: the law uses max(sigma_n',
//                        floor); outputs keep the true sigma_n'; the dynamic
//                        regime's range check on [pore_pressure]
//                        min_sigma_n_pa is off (min_sigma_n_pa must be 0), and
//                        the prestress sigma_n' must be >= the floor at every
//                        fault DOF (the driver refuses otherwise).  A
//                        regularization, not fault opening.
//   [cycle.relaxation] t_relax_yr: opt-in sigma_n' relaxation of the friction
//                   law in both regimes [absent = off] (Chunhui Zhao,
//                   2026-11-02; cycle/normal_stress_relaxation.hpp): the law
//                   sees sigma0 + dsig - r (then the floor) with dr/dt =
//                   (dsig - r) / t_r in the QD regime and r frozen in the
//                   dynamic one.  t_relax_yr > 0 (years of 365.25 days).
//                   Refused with [friction.prakash_clifton]; outputs keep
//                   the elastic sigma_n' (the fault snapshots add r).
//                   opening = "elastic" (the default) | "relaxed": which
//                   normal stress the opening rule of [cycle.opening] mode =
//                   "contact" reads.  "relaxed" (Chunhui Zhao, 2026-11-13;
//                   [cycle.qd] integrator = "esdirk" only, which refuses the
//                   relaxation otherwise): a point opens where sigma0 + dsig
//                   - r would go below 0, an open point holds it at 0, and r
//                   keeps following dsig there (the gap closes over t_r).
//   [cycle.opening] mode: opt-in fault opening at tensile points [absent =
//                   off] (Chunhui Zhao, 2026-11-04: "start version A"; fault
//                   opening design rev 1.1, cycle/fault_opening.hpp).  mode =
//                   "shear_free" (version A): a fault DOF whose true elastic
//                   sigma_n' (no relaxation, no floor) is below 0 is open: in
//                   both regimes its shear traction is 0 (the dynamic closure
//                   V = X/gamma, the QD open-set solve on G), psi and the
//                   relaxation r are frozen, and the switch thresholds and the
//                   exit-7 guard take max V over the closed DOFs only.  The
//                   faces stay glued (sigma_n' stays tensile).  max_passes
//                   [20]: set updates per accepted QD state before the run
//                   stops.  Needs [cycle.qd.green] (decision D6) and a 2-D
//                   mesh; refused with [friction.prakash_clifton] and
//                   [cycle.probe].  mode = "contact" (version B, fault
//                   opening plan rev 1): full unilateral contact — the fault
//                   gains the opening unknown g (>= 0), an open DOF carries
//                   no traction at all and sigma_n' is bounded at 0 (the QD
//                   open-set solve imposes tau = sigma = 0 on G's extended
//                   map, the dynamic closure projects per point, plan eq.
//                   4.4).  sigma_tol_pa [1000]: the open/close hysteresis
//                   half-band (D-B7).  floor_taper [true]: the law's floor
//                   arm is capped by the true clamping stress (eq. 6.2), so
//                   strength -> 0 continuously at opening; needs
//                   [cycle].sigma_n_floor_pa > 0.  Also refused with
//                   [cycle.qd.green] compress or check_every.
//   [cycle.qd]      solver ("mumps" | "mumps_blr" | "pcg"), blr_tol,
//                   pcg_rel_tol [1e-10], pcg_max_it [1000],
//                   pcg_preconditioner ["amg" | "aux_h1"],
//                   pcg_amg_strength [0.8] ("amg" only), pcg_smoother
//                   ["default" | "l1_jacobi" | "chebyshev"]
//                   ("default", l1 Gauss-Seidel, is refused when hypre runs
//                   on the device; plan rev5 Q1.4), pcg_guess ["zero" | "last" |
//                   "projection"] (where a solve starts: x = 0, the last
//                   solution, or the projection of the right-hand side on
//                   the last pcg_guess_vectors [8] corrections; plan rev5
//                   Q1.2; pcg_guess_vectors needs "projection"),
//                   pcg_tol_rule ["fixed" | "step_error"] ("fixed": every
//                   solve to pcg_rel_tol; "step_error": after each accepted
//                   step the tolerance of the next step's solves is set so
//                   that the solve error stays below pcg_tol_safety [0.1]
//                   of ts_atol, within [pcg_tol_min [1e-12], pcg_tol_max
//                   [1e-6]] and the relative slip-rate error below
//                   pcg_tol_rate [1e-6] (0 = no slip-rate limit);
//                   pcg_tol_traction_factor [100]: fault traction
//                   error per unit relative residual, over the largest
//                   traction (U-Q1 measured up to 56); cycle/qd_phase.hpp,
//                   plan rev5 Q1.3; not with integrator = "esdirk"),
//                   pcg_log_every [1] (a [QD-PCG] line every N accepted
//                   steps, 0 = none) (the pcg_*
//                   keys need solver = "pcg"; solver/qd_linear_solver.hpp,
//                   plan rev5 Q1.1, not with [cycle.qd.green]),
//                   petsc_options (PETSc TS options file; it must pick an RK
//                   tableau with the FSAL property, see qd_phase.hpp),
//                   ts_atol, ts_rtol,
//                   operators ["loops"]: "matrix" runs each stage through
//                   the domain's prebuilt stage operators (seas_bp5_full
//                   --qd-operators matrix, QD speed item 1),
//                   exact_retry [false]: a rejected step's retry starts
//                   from a copy of the step's start state, not from PETSc's
//                   rollback (which turns a last-stage Inf rate into NaN
//                   in the state), and the driver scans the whole state for
//                   NaN after each step instead of its first 100 entries
//                   (cycle/exact_retry.hpp),
//                   integrator ["dp5"]: "esdirk" is option I (cycle/
//                   qd_implicit.hpp; Chunhui Zhao, 2026-11-09): every fault
//                   point implicit in every stage of a stiffly accurate
//                   ESDIRK (PETSc arkimex, fully implicit), with the contact
//                   condition inside each stage solve and the radiation row
//                   tau + eta V = 0 at open points.  It needs [cycle.opening]
//                   mode = "contact", a dense [cycle.qd.green] on a 2-D
//                   mesh, and no [cycle.relaxation]; petsc_options then
//                   gives the step controller's options only (its -ts_type
//                   is replaced).  "dp5" (the default) is the explicit path,
//                   every bit as before.  Only with "esdirk":
//                   esdirk_type ["3"] ("3", "4" or "5": PETSc's arkimex
//                   type), newton_tol [1e-4] (Newton stops when its update
//                   is below this fraction of the step's error weights),
//                   newton_max_it [20] (more is a failed solve: the step is
//                   rejected and shrunk), jacobian_reuse ["step"] ("step",
//                   "stage" or "iteration": how long one LU factor is
//                   kept), newton_local [true] (Newton on each point's own
//                   stage equation), dense_lu ["serial"] ("serial": every
//                   rank factors the Newton matrix, bit for bit as before;
//                   "shared": one factor by all ranks together,
//                   cycle/par_dense_lu.hpp, ScaLAPACK; the same solution to
//                   round-off), stage_guess ["previous"] ("previous": each
//                   stage's Newton starts from the stage before, bit for
//                   bit as before; "extrapolate": from the last step's
//                   dense output, PETSc's
//                   -ts_arkimex_initial_guess_extrapolate; the converged
//                   stages agree to within newton_tol)
//   [cycle.qd.green] the discrete Green's function stage (seas_bp5_full
//                   --qd-green, items 3 and 4); present means on unless
//                   enabled = false, and it needs operators = "matrix".
//                   Linear elastic bulk and loading g(t) = t g only, so it
//                   is never on by default.  compress [0 = dense G; eps in
//                   (0, 1): the H-matrix], cache, hcache (files read when
//                   they fit, else written; the driver's --qd-green-cache
//                   and --qd-green-hcache override them), block [64],
//                   tol [1e-8], leaf [64], eta [2], compress_mem_gib [64],
//                   check_every [0 = off]: seas_bp5_full's --qd-green-* values
//   [cycle.switch]  V_on [1e-2], V_off [1e-3], T_dwell [10], T_min [0],
//                   T_max [1200], max_dynamic_phases [0 = no limit; N > 0:
//                   the run stops at the end of the N-th dynamic phase,
//                   before switching back]
//   [cycle.probe]   V_off, T_dwell: arrays of positive numbers (both or
//                   neither; default none; a V_off above V_on is allowed,
//                   since the pairs are only measured).
//                   The switch probe of plan P3: the first dynamic phase
//                   runs on until every (V_off, T_dwell) pair would have
//                   switched back (or T_max), and at each pair's switch the
//                   driver solves the QD balance and writes the jump in tau
//                   and V at every station to _switch_probe.txt.  The run
//                   itself switches back with [cycle.switch]'s pair.
//   [cycle.quench]  on [false], d_per_s ["auto" = 2 pi c_s,min / L_max, or a
//                   number > 0], V_q [0 = [cycle.switch].V_off].  Dynamic
//                   relaxation during the dwell (quench plan rev1, Chunhui
//                   Zhao 2026-11-06): once the phase's max V drops below V_q
//                   the driver adds the damping C_q = d M_rho on every
//                   element (the sponge's rho d U' with one constant rate d),
//                   off again if max V rises above V_q or at the phase end.
//                   The term vanishes at rest (the static end state is
//                   unchanged) and enters the implicit damped mass (the step
//                   is unchanged).  Needs switching; not with [cycle.lts].
//   [cycle.prestress] V_background (V_bg of psi0)                   [required]
//                   eta_V_init: tau0 += eta |V_init| (BuildPrestress
//                   include_eta: eq. 20, and eq. 23 with dtau = eta V_i, the
//                   QD convention).  "gold" always adds it (false is
//                   refused); with "scec_fd" it is false by default (eq. 22,
//                   eq. 23 with dtau = 0) and true makes the dynamic regime
//                   start the BP5 patch at V_i = 0.03 m/s from u = u' = 0 (the
//                   balance tau0 - eta V = friction at t = 0 then holds at
//                   V_init, as in SBEM and BICyclE) instead of the 0.015 m/s
//                   of tau_i - eta V.  One tau0 for both regimes, the whole
//                   run; checkpoints record the IC set as
//                   "scec_fd+eta_V_init" (IcLabel)          [ic == "gold"]
//                   a: "local" (the DOF's own a in tau0, BP5) or "amax"
//                   (BP3: a_max = the global maximum of a in tau0, psi0 by
//                   inverting the law at V_init with the local a; cycle/
//                   prestress.hpp).  With "gold" it is BP3-QD (eqs 25-26,
//                   the kernel's inversion; IC set "gold+a_max"), with
//                   "scec_fd" BP3-FD (eqs 22-23, no eta V_init; the
//                   kernel takes BuildPrestress's psi0; IC set
//                   "scec_fd+a_max")                               ["local"]
//   [cycle.fields]  V_init_dip (the kernel dip component, either sign: on
//                   a 2-D BP3 mesh the in-plane slip rate, d down-dip), and
//                   the RectTaperFields a, Dc, V_init: center, axis1, axis2
//                   (3-vectors, global XYZ), half1, half2, taper, eps,
//                   inside, outside.  On a 2-D mesh the fault is a line:
//                   axis2 and half2 are left out and the taper runs along
//                   axis1 alone (CheckDimension)                   [required]
//                   kind ["rect_taper"].  [cycle.fields.a] may instead be
//                   kind = "tip_zone" (Chunhui Zhao, 2026-10-29):
//                   width W, taper, inside, tip [all required] and
//                   max_fraction [none]: a = tip within W - taper of the
//                   nearer free tip of the DOF's own fault chain (the
//                   distance along the chain), linear to inside at W, inside
//                   beyond; W = min(width, max_fraction L) on a chain of
//                   length L (cycle/fault_chains.hpp).  On a 3-D mesh
//                   (UCERF 3-D plan rev5, P1.2) d is the straight-line
//                   distance to the lateral tip edges of the DOF's fault
//                   surface, max_fraction is refused, and top_depth,
//                   top_taper, lower_depth or lower_depth_file, bottom_taper
//                   add velocity-strengthening depth zones
//                   (cycle/fault_surface_zones.hpp)
//   [cycle.output]  prefix, fast_V, dt_fast, dt_slow, event_V,
//                   event_dwell, plane_origin, plane_axis1, plane_axis2,
//                   station_sigma_n (a ninth station column, the normal
//                   stress; BP3) [false], handback_table (at every switch
//                   back, a file with one row per fault DOF: the dynamic
//                   regime's and the QD balance's slip rate, shear traction
//                   and sigma_n' from the same slip, psi and t) [false], and
//                   [[cycle.output.station]] name, x (global XYZ)
//   [cycle.checkpoint] every_qd_steps (0 = no checkpoint; else also one at
//                   the end of a run, as seas_bp5_full) [0]
//   [cycle.snapshots.fault], [cycle.snapshots.surface]  whole-field
//                   snapshots, one VTKHDF file per kind (cycle/snapshots.hpp).
//                   A table that is present is on unless enabled = false.
//                   dt_qd [3.15576e8 s = 10 yr]: a snapshot at the first QD
//                   step at or after each multiple of dt_qd since t = 0;
//                   dt_dyn [0.1 s]: at the first dynamic step at or after
//                   each multiple of dt_dyn since the phase started.  Plus
//                   one at the start, at every switch and at the end.
//                   surface only: attrs [[1]] (boundary attributes) and the
//                   plane n . x = plane_offset (plane_normal [[0, 0, 1]],
//                   plane_offset [0], plane_tol [1e-3] m): a boundary face
//                   is taken when its attribute is listed and all its
//                   vertices lie on the plane (attribute 1 also holds the
//                   bottom of the BP5 mesh).
//   [cycle.snapshots.volume]  displacement and velocity over the domain
//                   (Chunhui Zhao, 2026-10-28: "we should add the volume
//                   vtkdhf option, which saves the velocity and displacement
//                   data in the 2D domain"), dt_qd and dt_dyn as above, on
//                   every element (triangles on a 2-D mesh, tetrahedra on a
//                   3-D one) or, with box_min and box_max ([x, y] on a 2-D
//                   mesh, [x, y, z] on a 3-D one, in m), on the elements whose
//                   centroid lies in that box.  A snapshot holds 48 bytes per
//                   point (two 3-vectors in float64) and 3 (4 on tetrahedra)
//                   points per element at p = 1: size the cadence and the box
//                   with the line the driver prints at the start.
//   [cycle.benchmark]  the SCEC BP5 outputs beyond the on-fault stations
//                   (BP5 description section 4; cycle/bench_output.hpp),
//                   present means on unless enabled = false.  Plane
//                   coordinates (x2, x3) are those of [cycle.output]:
//                   (x - plane_origin) . plane_axis1 and . plane_axis2.
//                   region_x2, region_x3: [min, max] of the domain A of the
//                   source time series (max |V| and moment rate over A)
//                                                                [required]
//                   rupture_V: the rupture time is the first time |V| >=
//                   rupture_V in an event, and the rupture area of the
//                   catalog holds the DOFs that reached it        [event_V]
//                   profile_dt_slow, profile_dt_fast: the profile row
//                   cadence, dt_fast while max V > fast_V   [5 yr, 1 s]
//                   volume_axes: 3 unit vectors e1, e2, e3 (global XYZ; 2
//                   unit 2-vectors on a 2-D mesh); an off-fault row holds
//                   u . e_i and v . e_i     [required with volume stations]
//                   [[cycle.benchmark.volume_station]] name, x (global
//                   XYZ), toward (optional: the limit at x from the side
//                   it points to, for a station on the fault trace)
//                   [[cycle.benchmark.profile]] name, from, to (plane
//                   coordinates [x2, x3]), points (>= 2), coordinate ("x2"
//                   or "x3": the one the first row lists)
//                   profile_sigma_n: a fifth profile file, the normal
//                   stress (BP3) [false]
//   [cycle.lts]     local time stepping of the dynamic regime (the Nitsche
//                   driver's --lts rate2, solver/nitsche_lts_run.hpp):
//                   mode ["off" | "rate2"], cluster_cap [4], fault_buffer
//                   [3] (layers of tets around the fault in its cluster),
//                   fault_weight [0] (METIS weight per fault-face side),
//                   static_split [false] (step the change from the state
//                   handed over at the switch: NitscheLtsRun::SetStaticSplit),
//                   same_step [false] (test only: the same clusters and
//                   split, every cluster stepping at dt0, which is global
//                   stepping to round-off).
//                   With [cycle.pml] (kind "cfs", dt_rule "element"): the
//                   band's elements sit in one cluster and its memory
//                   steps at that cluster's step.
//                   rate2 needs [numerics] cfl <= 0.6 and kv_scale = "node",
//                   and partitions the mesh with BuildLtsAwarePartition
//                   (both regimes then use that partition)
//   [cycle.loading] the Dirichlet loading of both regimes (2D in-plane
//                   design rev 3, phase A; cycle/loading.hpp).  kind
//                   ["bp5": MakeBP5DirichletFunc, the fault plane y = 0,
//                   slip along x, band 1 km; no other key] or "plate":
//                   plane_point p [required], plane_normal m [the
//                   [fault_geometry] ref_normal], slip_dir s [required],
//                   band b [m, required]; unit m and s with s . m = 0, and m
//                   not in the fault plane (|m . ref_normal| >= 1e-6).
//                     d = (x - p) . m;  u = +(Vp t / 2) s  for d > b,
//                                       u = -(Vp t / 2) s  for d < -b,
//                                       u = sgn(-m . ref_normal) Vp t s inside
//                   (inside the band: the jump across the prescribed-slip
//                   faces, which ComputeSkeletonDirichletSign signs by the
//                   oriented normal; the factor keeps that jump equal to the
//                   side m points to moving by +(Vp t / 2) s)
//                   creep_attrs [none] (UCERF 3-D plan rev5, P1.6, loading
//                   option A): attributes of interior prescribed-slip
//                   faces that need not lie on the plane (creep surfaces
//                   below non-planar faults).  A face with oriented normal
//                   n takes the jump sgn(-m . n) Vp t s_n, s_n = unit
//                   (s - (s . n) n): the plate direction projected onto the
//                   face.  creep_min_alignment [0.05]: a face with |m . n|
//                   or |s - (s . n) n| below it is refused.  3-D meshes.
//   [cycle.absorbing]  the dynamic regime's absorbing outer boundary (P5,
//                   cycle/absorbing_faces.hpp; QD is unchanged): faces
//                   ["off" | "bottom" | "outer" | "all"]: "bottom" = the
//                   exterior traction-free faces that do not face up,
//                   "outer" = those and the exterior Dirichlet faces (the
//                   side walls, whose static reaction is frozen at each
//                   switch, hook H3), "all" = every exterior traction-free
//                   and Dirichlet face, no free surface kept and no up read
//                   (a box loaded through its walls, as around the UCERF
//                   2-D fault traces; Chunhui Zhao, 2026-10-27);
//                   free_surface_min_up [0.5; not with "all"]: an exterior
//                   traction-free face with outward normal n stays
//                   traction-free when n . up >= this.  Not with
//                   [cycle.lts] rate2 (the LTS run assembles its own load,
//                   and it is not tested on the dynamic regime's mesh copy).
//                   On a 2-D mesh n and up are taken in the (x, y) plane,
//                   so up needs an in-plane part (BP3: [0, 1]; 2D in-plane
//                   design rev 3, tests/2d_inplane/test_2d_absorbing.cpp)
//   [cycle.finite_width] the 2.5D finite-width model of a map-view deck
//                   [absent = off] (Chunhui Zhao, 2026-10-30): W_m,
//                   calibration ["wa2020"] or c, substrate,
//                   damping_ratio [0 = off] (the damper
//                   - 2 zeta sqrt(beta rho) u' of the dynamic regime); see
//                   cycle/finite_width.hpp
//
// The dynamic regime reads the keys the Nitsche driver reads, from the same
// shared sections (drivers/nitsche_dyn_driver.cpp:616-648, 708-736,
// 849-884), with its defaults:
//   [numerics]  cfl [0.5] (fraction of C(p); the shared loader reads it),
//               kv_eta [0 = Kelvin-Voigt off], kv_scale ["node" | "dt"],
//               kv_length ["inscribed" | "edge"], kv_layer_width [m; absent
//               = the whole domain].  No other key: penalty_factor lives in
//               [cycle], the velocity-stress keys mean nothing here.
//   [friction.prakash_clifton]  v_star, length (both required if present)
//   [fault_geometry]  ref_normal, up (the shared loader), orientation
//               ["propagated"], pin_by ["reference"], tangent ["pointwise"],
//               junction_policy ["refuse"] (the only implemented values),
//               pin_min_margin [the orientation's default], vertex_normals
//               ["face" | "averaged"; vertex-normal plan rev1: "averaged"
//               on 2-D meshes, and on 3-D meshes from UCERF 3-D plan rev5
//               P1.1; without [cycle.lts] and not in a GPU build (D3)],
//               vertex_normal_max_turn_deg
//               [5; > 0]
//   [pore_pressure] min_sigma_n_pa: the lower bound of sigma_n_eff [0]
//
// No solver header (rule M4).

#ifndef MFEM_SEAS_CYCLE_CYCLE_CONFIG_HPP
#define MFEM_SEAS_CYCLE_CYCLE_CONFIG_HPP

#include "mfem.hpp"
#include "fault_fields.hpp"
#include "prestress.hpp"
#include "../spatial/code/spatial_friction.hpp"

#ifdef SEAS_USE_TOML
#include <toml.hpp>
#endif

#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace mfem
{
namespace seas
{
namespace cycle
{

/// One on-fault station, global XYZ [m].  A volume station may name a
/// side (`toward`, [[cycle.benchmark.volume_station]]): the values are the
/// limit at x from the side the vector points to (a station on the fault
/// trace, BP3's x = 0+ and 0-); zero: no side.
struct StationSpec
{
   std::string name;
   std::array<real_t, 3> x = {{0.0, 0.0, 0.0}};
   std::array<real_t, 3> toward = {{0.0, 0.0, 0.0}};
};

/// [cycle.output]
struct OutputConfig
{
   std::string dir = ".";      ///< from the shared [output].output_dir
   std::string prefix;         ///< file prefix inside dir
   /// Row cadence of the station files: dt_fast while max V > fast_V, else
   /// dt_slow; a row is written once t - t_last >= 0.99 dt (io/
   /// bp5_parallel_output.hpp).  The SCEC spec says 0.1 s above 1e-3 m/s.
   real_t fast_V = 1.0e-3;
   real_t dt_fast = 0.1;
   real_t dt_slow = 0.1 * 365.25 * 24.0 * 3600.0;
   /// Event catalog: an event starts when max V > event_V and ends after
   /// event_dwell seconds below it (the SCEC definition).
   real_t event_V = 1.0e-3;
   real_t event_dwell = 10.0;
   /// The fault plane frame used to locate stations on the fault: 2-D
   /// coordinates (x - o).e1, (x - o).e2 of stations and fault DOFs.
   std::array<real_t, 3> plane_origin = {{0.0, 0.0, 0.0}};
   std::array<real_t, 3> plane_axis1 = {{1.0, 0.0, 0.0}};
   std::array<real_t, 3> plane_axis2 = {{0.0, 0.0, -1.0}};
   /// A ninth station column: sigma_n_eff, compression positive [MPa]
   /// (BP3's normal stress; BP5's files keep their eight columns).
   bool station_sigma_n = false;
   /// At every switch back: <prefix>_handback_phase<N>.txt, one row per
   /// fault DOF with both regimes' V, tau and sigma_n' (plan 6.3's jump).
   bool handback_table = false;
   std::vector<StationSpec> stations;
};

/// One [cycle.snapshots.<kind>] table.
struct SnapshotKindConfig
{
   bool enabled = false;
   real_t dt_qd = 10.0 * 365.25 * 24.0 * 3600.0;   ///< [s], marks from t = 0
   real_t dt_dyn = 0.1;                            ///< [s], marks from the phase start
};

/// [cycle.snapshots]: the fault, the free surface and the volume.
struct SnapshotConfig
{
   SnapshotKindConfig fault;
   SnapshotKindConfig surface;
   SnapshotKindConfig volume;
   std::vector<int> surface_attrs = {1};
   std::array<real_t, 3> surface_normal = {{0.0, 0.0, 1.0}};   ///< unit
   real_t surface_offset = 0.0;   ///< the plane n . x = offset [m]
   real_t surface_tol = 1.0e-3;   ///< [m]
   /// The volume's elements: all, or those whose centroid lies in the box
   /// [box_min, box_max] (bounds included) [m].
   bool volume_box = false;
   std::array<real_t, 3> volume_box_min = {{0.0, 0.0, 0.0}};
   std::array<real_t, 3> volume_box_max = {{0.0, 0.0, 0.0}};
   bool Any() const { return fault.enabled || surface.enabled || volume.enabled; }
};

/// [cycle.qd.green]: the Green's-function stage (seas_bp5_full --qd-green-*).
struct QDGreenDeck
{
   bool enabled = false;
   real_t compress = 0.0;        ///< 0: dense G; (0, 1): H-matrix tolerance
   std::string cache;            ///< dense G file (read if it fits, else written)
   std::string hcache;           ///< H-matrix file (likewise)
   int block = 64;
   real_t tol = 1e-8;
   int leaf = 64;
   real_t eta = 2.0;
   real_t compress_mem_gib = 64.0;
   int check_every = 0;
};

/// [cycle.qd]
struct QDConfig
{
   std::string solver = "mumps";   ///< "mumps", "mumps_blr" or "pcg"
   /// solver = "pcg" only (UCERF 3-D plan rev5, Q1.1): PCG
   /// (solver/qd_linear_solver.hpp).  Relative residual tolerance, the
   /// iteration limit (a solve that reaches it aborts the run), the
   /// preconditioner ("amg": BoomerAMG on K; "aux_h1": two-level, smoother
   /// on K plus AMG on the continuous p = 1 space), the AMG strength
   /// threshold ("amg" only), and the smoother: "default" (l1 Gauss-Seidel,
   /// host hypre only), "l1_jacobi" or "chebyshev"
   /// (QDPCGConfig::smoother).
   real_t pcg_rel_tol = 1e-10;
   int pcg_max_it = 1000;
   std::string pcg_preconditioner = "amg";
   real_t pcg_amg_strength = 0.8;
   std::string pcg_smoother = "default";
   /// solver = "pcg" only (plan rev5, Q1.2): where a PCG solve starts.
   /// "zero" (the Q1.1 path), "last" (the last solution) or "projection"
   /// (the K-orthogonal projection of the right-hand side on the last
   /// pcg_guess_vectors corrections).  Every choice stops at the same
   /// residual, pcg_rel_tol times the norm of the right-hand side.
   std::string pcg_guess = "zero";
   int pcg_guess_vectors = 8;
   /// solver = "pcg" only (plan rev5, Q1.3): the tolerance rule.  "fixed":
   /// pcg_rel_tol for every solve.  "step_error": QDPhase::PcgAfterStep_
   /// sets the tolerance of the next step's solves from that step's size
   /// and the fault's sensitivity (cycle/qd_phase.hpp), within
   /// [pcg_tol_min, pcg_tol_max]; the first step after a start, a switch
   /// back or a checkpoint uses pcg_rel_tol.
   std::string pcg_tol_rule = "fixed";
   real_t pcg_tol_min = 1e-12;
   real_t pcg_tol_max = 1e-6;
   real_t pcg_tol_safety = 0.1;
   real_t pcg_tol_traction_factor = 100.0;
   real_t pcg_tol_rate = 1e-6;   ///< relative slip-rate error allowed (0 = no limit)
   /// A [QD-PCG] log line every N accepted QD steps (0 = none).
   int pcg_log_every = 1;
   /// MUMPS-BLR tolerance.  1e-12 is the operator's default, and the value
   /// seas_bp5_full's BLR runs use: its --blr-tol default of 1e-10 is passed
   /// to SetBLRTol only when it differs from 1e-10.
   real_t blr_tol = 1e-12;
   std::string petsc_options = "tests/verification/petsc_ts_rk45_tandem.cfg";
   real_t ts_atol = 1e-7;
   real_t ts_rtol = 1e-50;
   std::string operators = "loops";   ///< "loops" or "matrix"
   /// Undo a rejected step by copying back its start state instead of
   /// PETSc's rollback, and scan the whole state for NaN after every step
   /// (cycle/exact_retry.hpp; the UCERF quench run's crash, 2026-11-07).
   bool exact_retry = false;
   /// "dp5": the explicit RK of petsc_options.  "esdirk": option I
   /// (cycle/qd_implicit.hpp), opt-in.
   std::string integrator = "dp5";
   std::string esdirk_type = "3";         ///< PETSc arkimex type
   real_t newton_tol = 1e-4;              ///< Newton update / TS error weights
   int newton_max_it = 20;                ///< more: a failed solve
   std::string jacobian_reuse = "step";   ///< "step", "stage" or "iteration"
   bool newton_local = true;              ///< Newton on the point stage equations
   std::string dense_lu = "serial";       ///< "serial" or "shared" (ScaLAPACK)
   std::string stage_guess = "previous";  ///< "previous" or "extrapolate"
   bool Esdirk() const { return integrator == "esdirk"; }
   QDGreenDeck green;
};

/// One [[cycle.benchmark.profile]]: points evenly spaced from `from` to `to`
/// (plane coordinates x2, x3) [m].
struct ProfileSpec
{
   std::string name;
   std::array<real_t, 2> from = {{0.0, 0.0}};
   std::array<real_t, 2> to = {{0.0, 0.0}};
   int points = 2;
   int coordinate = 0;   ///< 0: the first row lists x2; 1: x3
};

/// [cycle.benchmark]: the SCEC BP5 outputs of section 4 besides the on-fault
/// stations (see the file comment).
struct BenchmarkConfig
{
   bool enabled = false;
   std::array<real_t, 2> region_x2 = {{0.0, 0.0}};
   std::array<real_t, 2> region_x3 = {{0.0, 0.0}};
   real_t rupture_V = -1.0;   ///< < 0: [cycle.output].event_V
   real_t profile_dt_slow = 5.0 * 365.25 * 24.0 * 3600.0;
   real_t profile_dt_fast = 1.0;
   /// e_1 .. e_n, n = volume_dim (the mesh dimension), padded with zeros.
   std::array<std::array<real_t, 3>, 3> volume_axes = {};
   int volume_dim = 3;
   std::vector<StationSpec> volume_stations;
   std::vector<ProfileSpec> profiles;
   /// A fifth profile quantity: sigma_n_eff, compression positive [MPa]
   /// (BP3's normal_stress.dat).
   bool profile_sigma_n = false;
};

/// [cycle.lts]: local time stepping of the dynamic regime.
struct LtsConfig
{
   std::string mode = "off";   ///< "off" or "rate2"
   int cluster_cap = 4;
   int fault_buffer = 3;
   real_t fault_weight = 0.0;
   bool static_split = false;  ///< NitscheLtsRun::SetStaticSplit (the w form)
   bool same_step = false;     ///< test only: every cluster steps at dt0
   bool On() const { return mode == "rate2"; }
};

/// [cycle.absorbing] (P5): the dynamic regime's absorbing outer faces.
struct AbsorbingConfig
{
   std::string faces = "off";         ///< "off", "bottom", "outer" or "all"
   real_t free_surface_min_up = 0.5;  ///< n . up at or above it: free surface
   bool On() const { return faces != "off"; }
   bool Walls() const { return faces == "outer" || faces == "all"; }
   /// false for "all": every exterior traction-free face absorbs
   bool FreeSurface() const { return faces != "all"; }
};

/// [cycle.pml]: the PML band (PML design plan rev2, Section 7.2; decisions
/// D1-D6 at their Section 7.7 defaults, Chunhui Zhao 2026-11-04).  Off by
/// default.  P1 (this table) builds the QD band: QD uses K0 (C0 on band
/// elements and faces, the penalty times kappa).  P2: the dynamic phase
/// keeps the walls Dirichlet and runs the time-domain band (K_p, C_d and the
/// memory terms of domain/pml_memory.hpp), its CFL step divided by
/// sqrt(kappa_max).  Kelvin-Voigt damps K alone (it vanishes at rest).
/// P3: kind = "sponge", the comparator (dynamic damping only).
struct PmlConfig
{
   bool on = false;
   /// "cfs" (the CFS-PML, D1) or "sponge" (the comparator of plan rev2
   /// Section 7.4: the dynamic damping rho sum_a d_a U' alone, the same
   /// profile; QD and the walls' speed unchanged; f_alpha_hz not used)
   std::string kind = "cfs";
   std::vector<int> wall_attrs;    ///< boundary attributes whose faces are walls
   real_t thickness = 0.0;         ///< thickness_km, stored in m
   int power = 2;                  ///< N of the profile (2.13)
   real_t R0 = 1e-3;               ///< target round-trip amplitude at normal incidence
   real_t f_alpha = 0.0;           ///< f_alpha_hz, the CFS shift frequency [Hz]
   real_t c_ref = 0.0;             ///< c of (2.13) [m/s]; 0 in the deck = c_p of the material
   /// D3: the loaded walls move faster by this factor, (W + 2 Delta L) / W
   /// for "auto" (stored as 0, set by QDPhase from the band), or the number
   /// given; 1 = unchanged.
   real_t wall_speed_factor = 0.0;
   /// partition_weight: > 0 cuts the mesh with METIS weights 1 + this on the
   /// elements inside a band (cycle/pml_partition.hpp), so that the ranks
   /// share the band's work in the dynamic regime; 0 = MFEM's default cut
   /// (Chunhui Zhao, 2026-11-10: speed-ups from the code).
   real_t partition_weight = 0.0;
   /// dt_rule: the dynamic step with the band's penalty factor kappa.
   /// "kappa_max" (default): the mesh's CFL step / sqrt(kappa_max), every
   /// element pays for the band.  "element": min_e dt_e / sqrt(kappa_e) with
   /// kappa_e the largest factor at element e's own band points (1 off the
   /// band), so coarse band elements do not shrink the step of the fine ones.
   std::string dt_rule = "kappa_max";
   bool On() const { return on; }
   bool Sponge() const { return on && kind == "sponge"; }
   bool Cfs() const { return on && kind == "cfs"; }
   bool AutoWallSpeed() const { return wall_speed_factor == 0.0; }
};

/// [cycle.switch]: the regime controller (plan 3.3 g).  Defaults: Thrase's
/// BP1-FD thresholds, the spec's 10 s event end, T_max about six times the
/// longest Tandem p=1 phase (plan 6.5).
struct SwitchConfig
{
   real_t V_on = 1.0e-2;    ///< dynamic when the global max V exceeds it [m/s]
   real_t V_off = 1.0e-3;   ///< back to QD once max V stays below it ...
   real_t T_dwell = 10.0;   ///< ... for this long [s]
   real_t T_min = 0.0;      ///< no switch back before this phase time [s]
   real_t T_max = 1200.0;   ///< a longer dynamic phase stops the run [s]
   /// Stop at the end of this many dynamic phases; 0 = no limit.
   int max_dynamic_phases = 0;
};

/// [cycle.probe]: the switch probe of plan P3 (empty: off).  Every pair
/// (V_off[i], T_dwell[j]) is measured.
struct ProbeConfig
{
   std::vector<real_t> V_off;
   std::vector<real_t> T_dwell;
   bool Enabled() const { return !V_off.empty(); }
};

/// [cycle.quench]: dynamic relaxation during the dwell (quench plan rev1,
/// Chunhui Zhao 2026-11-06 "let's proceed with the plan").  Off by default.
/// Once the dynamic phase's global max V drops below V_q the driver adds the
/// damping C_q = d M_rho (NitscheWaveOperator::SetQuench: the sponge's term
/// rho d U' with one constant rate d on every element) and removes it when
/// max V rises above V_q again or the phase ends (DynPhase::Enter).  The
/// term vanishes at rest, so the static end state of the phase is unchanged;
/// it enters the implicit damped mass (M + dt/2 C), so the step and its CFL
/// limit are unchanged.
struct QuenchConfig
{
   bool on = false;
   /// d_per_s: the damping rate d [1/s]; 0 = "auto" = 2 pi c_s,min / L_max,
   /// the critical damping of the slowest shear mode of the box (DynPhase
   /// sets it from the mesh's bounding box and the material sample)
   real_t d = 0.0;
   /// V_q [m/s]: the quench is on while max V < V_q; the deck's 0 (or no
   /// key) = [cycle.switch].V_off, resolved by Load
   real_t V_q = 0.0;
   bool On() const { return on; }
   bool AutoRate() const { return d == 0.0; }
};

/// [cycle.loading] (see the file comment and cycle/loading.hpp).
struct LoadingConfig
{
   std::string kind = "bp5";                                ///< "bp5" | "plate"
   std::array<real_t, 3> plane_point = {{0.0, 0.0, 0.0}};   ///< p [m]
   std::array<real_t, 3> plane_normal = {{0.0, 1.0, 0.0}};  ///< m, unit
   std::array<real_t, 3> slip_dir = {{1.0, 0.0, 0.0}};      ///< s, unit, s . m = 0
   real_t band = 1000.0;                                    ///< b [m]
   real_t band_sign = 1.0;   ///< sgn(-m . ref_normal), set by Load
   /// creep_attrs (UCERF 3-D plan rev5, P1.6, loading option A): boundary
   /// attributes of prescribed-slip (creep) faces that need not lie on the
   /// plane; each face takes the jump sgn(-m . n) Vp t s_n, s_n the unit
   /// vector along s - (s . n) n, n the face's oriented normal
   /// (cycle/loading.hpp).  Empty (the default): off (option B, or creep
   /// faces on the plane with the walls' attribute, as before).
   std::vector<int> creep_attrs;
   /// the smallest |m . n| and |s - (s . n) n| a creep face may have
   real_t creep_min_alignment = 0.05;
   bool Plate() const { return kind == "plate"; }
   bool CreepFaces() const { return !creep_attrs.empty(); }
};

/// [cycle.finite_width] (Chunhui Zhao, 2026-10-30): the 2.5D finite-width
/// model, rho u'' = div sigma - beta (u - u_pl), beta = 4 c^2 mu / W^2
/// (cycle/finite_width.hpp).  Off unless the table is in the deck.
struct FiniteWidthConfig
{
   real_t W = 0.0;              ///< W_m, the seismogenic width [m]; 0 = off
   std::string calibration;     ///< c by name ("wa2020", "lehner"); "" when the deck gives c
   real_t c = 0.0;              ///< the long-fault stiffness factor, set by Load
   std::string substrate;       ///< "loading_plane" | "locked_reference"
   /// damping_ratio (Chunhui Zhao 2026-11-15, option A of the ring-train
   /// note): zeta of the damper - 2 zeta sqrt(beta rho) u' on the 2.5D term,
   /// dynamic regime only, every element; 0 = off (the default)
   real_t zeta = 0.0;
   bool On() const { return W > 0.0; }
   bool Damped() const { return On() && zeta > 0.0; }
   /// beta / mu = 4 c^2 / W^2 [1/m^2]
   real_t BetaOverMu() const { return 4.0 * c * c / (W * W); }
   /// l = sqrt(mu / beta) = W / (2 c) [m]
   real_t DecayLength() const { return W / (2.0 * c); }
};

/// The dynamic regime's numerics (see the file comment for the keys).
struct DynamicConfig
{
   real_t cfl = 0.5;
   real_t kv_eta = 0.0;
   std::string kv_scale = "node";
   std::string kv_length = "inscribed";
   real_t kv_layer_width = -1.0;   ///< < 0: the whole domain
   bool pc = false;                ///< Prakash-Clifton on
   real_t pc_v_star = 0.0;         ///< [m/s]
   real_t pc_length = 0.0;         ///< [m]
   std::array<real_t, 3> ref_normal = {{0.0, -1.0, 0.0}};
   std::array<real_t, 3> up = {{0.0, 0.0, 1.0}};
   real_t pin_min_margin = -1.0;   ///< < 0: the orientation's default
   bool averaged_vertex_normals = false;   ///< [fault_geometry] vertex_normals
   real_t vertex_normal_max_turn_deg = 5.0;
   real_t sigma_min = 0.0;         ///< [Pa]
};

/// [cycle.opening] (fault opening design rev 1.1 and plan rev 1,
/// cycle/fault_opening.hpp).
struct OpeningConfig
{
   std::string mode = "off";   ///< "off" | "shear_free" (A) | "contact" (B)
   int max_passes = 20;        ///< set updates per accepted QD state
   /// contact: the hysteresis half-band of the open/close rule [Pa]
   /// ([cycle.opening].sigma_tol_pa, plan 5.5, D-B7)
   real_t sigma_tol = 1000.0;
   /// contact: the tapered floor (plan eq. 6.2, D-B2); false = the hard
   /// floor (6.1), as version A
   bool floor_taper = true;
   bool On() const { return mode != "off"; }
   bool Contact() const { return mode == "contact"; }
};

/// A vector key the deck gave and its number of entries (2 or 3).
/// CycleConfig::CheckDimension matches it to the mesh (2D in-plane design
/// rev 3, section 5.5).
struct DeckVector
{
   std::string key;   ///< "[section].key"
   int entries = 3;
};

struct CycleConfig
{
   std::string deck_path;
   spatial::SpatialFrictionConfig shared;   ///< the shared sections, unchanged

   std::string ic = "gold";
   bool switching = false;
   bool qd_radiation_damping = true;
   real_t mesh_scale = 1.0;
   real_t plate_rate = 0.0;   ///< Vp [m/s] of the Dirichlet loading
   real_t penalty_factor = 1.0;   ///< IP penalty scale of both regimes
   real_t sigma_n_floor = 0.0;    ///< [cycle].sigma_n_floor_pa [Pa]; 0 = off
   /// [cycle].device_step (UCERF 3-D plan rev5, P1.7): the dynamic regime
   /// steps on the mfem device (matrix-free K u, device fault); off = host
   bool device_step = false;
   real_t relax_t = 0.0;          ///< [cycle.relaxation].t_relax_yr [s]; 0 = off
   bool Relaxation() const { return relax_t > 0.0; }
   /// [cycle.relaxation].opening: "elastic" (the default) or "relaxed"
   /// (cycle/normal_stress_relaxation.hpp; with integrator = "esdirk" only)
   std::string relax_opening = "elastic";
   bool RelaxedOpening() const { return Relaxation() && relax_opening == "relaxed"; }
   OpeningConfig opening;         ///< [cycle.opening] (default: off)

   QDConfig qd;
   SwitchConfig switch_cfg;
   ProbeConfig probe;
   QuenchConfig quench;           ///< [cycle.quench] (default: off)
   DynamicConfig dyn;
   PrestressConfig prestress;     ///< include_eta: [cycle.prestress].eta_V_init
   FaultFieldsConfig fields;
   OutputConfig output;
   SnapshotConfig snapshots;
   BenchmarkConfig bench;
   LtsConfig lts;
   LoadingConfig loading;         ///< [cycle.loading] (default: the BP5 function)
   AbsorbingConfig absorbing;
   FiniteWidthConfig finite_width;   ///< [cycle.finite_width] (default: off)
   PmlConfig pml;                    ///< [cycle.pml] (default: off)
   int checkpoint_every = 0;
   std::vector<DeckVector> deck_vectors;   ///< every vector key Load read

   // Shortcuts into `shared`, checked by Load.
   real_t t_final = 0.0;
   real_t dt_init = 0.0;
   real_t sigma_n = 0.0;   ///< NaN with the tensor: no scalar sigma_n
   int fault_attr = 3;
   /// [stress] kind = "constant_tensor": the global Cauchy tensor, row major,
   /// tension positive [Pa] (see the file comment).
   bool tensor_prestress = false;
   std::array<real_t, 9> stress_tensor = {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};

   bool IsGold() const { return ic == "gold"; }
   bool TensorPrestress() const { return tensor_prestress; }
   /// The IC set as checkpoints record it: "scec_fd+eta_V_init" when
   /// [cycle.prestress].eta_V_init adds eta |V_init| to the scec_fd tau0, so
   /// a restart refuses a deck with the other prestress.
   std::string IcLabel() const
   {
      std::string base = prestress.AMax() ? ic + "+a_max" : ic;
      if (tensor_prestress) { base += "+tensor"; }
      return (prestress.include_eta && !IsGold()) ? base + "+eta_V_init" : base;
   }

   static CycleConfig Load(const std::string &deck);

   /// 2D in-plane design rev 3, section 5.5: the deck's vectors against the
   /// mesh dimension, which Load cannot know (the mesh is read after it).  A
   /// 3-D mesh takes 3-entry vectors only, a 2-D mesh 2-entry ones only (z =
   /// 0); [fault_geometry] by spatial::CheckFaultGeometryDimension (its up
   /// may be [0, 0, +-1] in 2-D).  A vector of the other dimension is refused,
   /// never truncated or padded silently.
   void CheckDimension(int dim) const
   {
      MFEM_VERIFY(dim == 2 || dim == 3, "CycleConfig::CheckDimension: dim = " << dim);
      for (const DeckVector &v : deck_vectors)
      {
         MFEM_VERIFY(v.entries == dim, v.key << " has " << v.entries << " entries, but "
                     "the mesh is " << dim << "-D: give "
                     << ((dim == 2) ? "[x, y]" : "[x, y, z]"));
      }
      spatial::CheckFaultGeometryDimension(shared.fault_geometry, dim);
      // UCERF 3-D plan rev5: the 3-D dynamic phase has contact (P1.3,
      // tests/ucerf3d/test_contact_3d.cpp); a cycle also needs the QD phase's
      // open set, which is 2-D until P3.2, so the deck is still refused here
      MFEM_VERIFY(dim == 2 || !opening.On(), "[cycle.opening] on a 3-D mesh: the dynamic "
                  "phase has contact (UCERF 3-D plan rev5, P1.3), the QD phase does not yet "
                  "(P3.2: contact in the volume QD solve); the mesh is 3-D");
      // [cycle.fields]: two axes on a fault plane, one on a fault line.
      const std::pair<const char *, const RectTaperSpec *> fl[] =
      {{"a", &fields.a}, {"Dc", &fields.Dc}, {"V_init", &fields.V_init}};
      // UCERF 3-D plan rev5, P1.2: on a 3-D mesh the tip zone runs on the
      // fault surfaces (cycle/fault_surface_zones.hpp), with optional depth
      // zones; max_fraction (a chain length) is 2-D only
      MFEM_VERIFY(!fields.a_tip_zone.set || dim == 3 || !fields.a_tip_zone.Has3DKeys(),
                  "[cycle.fields.a] kind = \"tip_zone\": top_depth, top_taper, lower_depth, "
                  "lower_depth_file and bottom_taper are 3-D keys; the mesh is 2-D");
      MFEM_VERIFY(!fields.a_tip_zone.set || dim == 2 || fields.a_tip_zone.max_fraction == 0.0,
                  "[cycle.fields.a] kind = \"tip_zone\": max_fraction is for 2-D fault chains "
                  "(a chain length); the mesh is 3-D");
      for (const auto &f : fl)
      {
         MFEM_VERIFY(!f.second->set || f.second->two_axes == (dim == 3),
                     "[cycle.fields." << f.first << "] "
                     << ((dim == 3) ? "needs axis2 and half2 on a 3-D mesh (the fault is a "
                         "plane)" : "takes no axis2 or half2 on a 2-D mesh (the fault is a "
                         "line: the taper runs along axis1)"));
      }
   }
};

#ifdef SEAS_USE_TOML
namespace detail
{

inline real_t Real(const toml::value &t, const std::string &sec,
                   const std::string &key, real_t def, bool required = false)
{
   if (!t.contains(key))
   {
      MFEM_VERIFY(!required, "[" << sec << "]." << key << " is required");
      return def;
   }
   const toml::value &v = t.at(key);
   if (v.is_floating()) { return static_cast<real_t>(v.as_floating()); }
   if (v.is_integer()) { return static_cast<real_t>(v.as_integer()); }
   MFEM_ABORT("[" << sec << "]." << key << " must be a number");
   return def;
}

inline std::string Str(const toml::value &t, const std::string &sec,
                       const std::string &key, const std::string &def,
                       bool required = false)
{
   if (!t.contains(key))
   {
      MFEM_VERIFY(!required, "[" << sec << "]." << key << " is required");
      return def;
   }
   MFEM_VERIFY(t.at(key).is_string(), "[" << sec << "]." << key << " must be a string");
   return t.at(key).as_string();
}

inline bool Bool(const toml::value &t, const std::string &sec,
                 const std::string &key, bool def)
{
   if (!t.contains(key)) { return def; }
   MFEM_VERIFY(t.at(key).is_boolean(), "[" << sec << "]." << key << " must be true or false");
   return t.at(key).as_boolean();
}

inline int Int(const toml::value &t, const std::string &sec,
               const std::string &key, int def)
{
   if (!t.contains(key)) { return def; }
   MFEM_VERIFY(t.at(key).is_integer(), "[" << sec << "]." << key << " must be an integer");
   return static_cast<int>(t.at(key).as_integer());
}

/// A vector key: 3 numbers, or 2 (an in-plane vector of a 2-D deck, z = 0;
/// 2D in-plane design rev 3, section 5.5).  The key and its entries go to
/// `rec` for CycleConfig::CheckDimension.
inline std::array<real_t, 3> Vec3(std::vector<DeckVector> &rec, const toml::value &t,
                                  const std::string &sec, const std::string &key,
                                  const std::array<real_t, 3> &def, bool required = false)
{
   if (!t.contains(key))
   {
      MFEM_VERIFY(!required, "[" << sec << "]." << key << " is required");
      return def;
   }
   const toml::value &v = t.at(key);
   MFEM_VERIFY(v.is_array() && (v.as_array().size() == 2 || v.as_array().size() == 3),
               "[" << sec << "]." << key << " must be an array of 3 numbers (2 on a "
               "2-D mesh)");
   const int n = static_cast<int>(v.as_array().size());
   std::array<real_t, 3> out = {{0.0, 0.0, 0.0}};
   for (int d = 0; d < n; d++)
   {
      const toml::value &c = v.as_array()[d];
      MFEM_VERIFY(c.is_floating() || c.is_integer(),
                  "[" << sec << "]." << key << "[" << d << "] must be a number");
      out[d] = c.is_floating() ? static_cast<real_t>(c.as_floating())
                               : static_cast<real_t>(c.as_integer());
   }
   rec.push_back({"[" + sec + "]." + key, n});
   return out;
}

/// A non-empty array of positive numbers.
inline std::vector<real_t> PositiveReals(const toml::value &t, const std::string &sec,
                                         const std::string &key)
{
   MFEM_VERIFY(t.contains(key), "[" << sec << "]." << key << " is required");
   const toml::value &v = t.at(key);
   MFEM_VERIFY(v.is_array() && !v.as_array().empty(),
               "[" << sec << "]." << key << " must be a non-empty array of numbers");
   std::vector<real_t> out;
   for (const toml::value &c : v.as_array())
   {
      MFEM_VERIFY(c.is_floating() || c.is_integer(),
                  "[" << sec << "]." << key << " must hold numbers only");
      out.push_back(c.is_floating() ? static_cast<real_t>(c.as_floating())
                                    : static_cast<real_t>(c.as_integer()));
      MFEM_VERIFY(out.back() > 0.0, "[" << sec << "]." << key << " values must be > 0");
   }
   return out;
}

/// A non-empty array of integers.
inline std::vector<int> Ints(const toml::value &t, const std::string &sec,
                             const std::string &key, const std::vector<int> &def)
{
   if (!t.contains(key)) { return def; }
   const toml::value &v = t.at(key);
   MFEM_VERIFY(v.is_array() && !v.as_array().empty(),
               "[" << sec << "]." << key << " must be a non-empty array of integers");
   std::vector<int> out;
   for (const toml::value &c : v.as_array())
   {
      MFEM_VERIFY(c.is_integer(), "[" << sec << "]." << key << " must hold integers only");
      out.push_back(static_cast<int>(c.as_integer()));
   }
   return out;
}

/// Refuses keys a table does not know, so a misspelt key cannot fall back to
/// its default unnoticed.
inline void OnlyKeys(const toml::value &t, const std::string &sec,
                     const std::vector<std::string> &known)
{
   MFEM_VERIFY(t.is_table(), "[" << sec << "] must be a table");
   for (const auto &kv : t.as_table())
   {
      bool ok = false;
      for (const auto &k : known) { if (kv.first == k) { ok = true; break; } }
      MFEM_VERIFY(ok, "[" << sec << "] has an unknown key '" << kv.first << "'");
   }
}

/// One [cycle.snapshots.<kind>] table: present means on unless enabled = false.
inline SnapshotKindConfig SnapshotKind(const toml::value &t, const std::string &sec,
                                       const std::vector<std::string> &extra_keys)
{
   std::vector<std::string> known = {"enabled", "dt_qd", "dt_dyn"};
   known.insert(known.end(), extra_keys.begin(), extra_keys.end());
   OnlyKeys(t, sec, known);
   SnapshotKindConfig k;
   k.enabled = Bool(t, sec, "enabled", true);
   k.dt_qd = Real(t, sec, "dt_qd", k.dt_qd);
   k.dt_dyn = Real(t, sec, "dt_dyn", k.dt_dyn);
   MFEM_VERIFY(k.dt_qd > 0.0 && k.dt_dyn > 0.0,
               "[" << sec << "] dt_qd and dt_dyn must be > 0");
   return k;
}

inline RectTaperSpec Field(std::vector<DeckVector> &rec, const toml::value &fields,
                           const std::string &name)
{
   const std::string sec = "cycle.fields." + name;
   RectTaperSpec f;
   if (!fields.contains(name)) { return f; }
   const toml::value &t = fields.at(name);
   const std::string kind = Str(t, sec, "kind", "rect_taper");
   MFEM_VERIFY(kind == "rect_taper",
               "[" << sec << "] kind = \"" << kind << "\": "
               << ((kind == "tip_zone") ? "\"tip_zone\" is for [cycle.fields.a] only"
                   : "must be \"rect_taper\" (or \"tip_zone\" for a)"));
   OnlyKeys(t, sec, {"kind", "center", "axis1", "axis2", "half1", "half2", "taper", "eps",
                     "inside", "outside"});
   f.center = Vec3(rec, t, sec, "center", f.center, true);
   f.axis1 = Vec3(rec, t, sec, "axis1", f.axis1, true);
   // axis2 and half2 together (a fault plane) or neither (a fault line, 2-D;
   // CheckDimension matches the choice to the mesh).
   f.two_axes = t.contains("axis2") || t.contains("half2");
   f.axis2 = Vec3(rec, t, sec, "axis2", f.axis2, f.two_axes);
   f.half1 = Real(t, sec, "half1", 0.0, true);
   f.half2 = Real(t, sec, "half2", 0.0, f.two_axes);
   f.taper = Real(t, sec, "taper", 0.0);
   f.eps = Real(t, sec, "eps", 0.0);
   f.inside = Real(t, sec, "inside", 0.0, true);
   f.outside = Real(t, sec, "outside", 0.0, true);
   f.set = true;
   f.Validate(name);
   return f;
}

/// [cycle.fields.<name>] kind = "tip_zone" (cycle/fault_chains.hpp); unset
/// when the table is absent or of another kind (Field reads those).
inline TipZoneSpec TipZone(const toml::value &fields, const std::string &name)
{
   const std::string sec = "cycle.fields." + name;
   TipZoneSpec f;
   if (!fields.contains(name)) { return f; }
   const toml::value &t = fields.at(name);
   if (Str(t, sec, "kind", "rect_taper") != "tip_zone") { return f; }
   OnlyKeys(t, sec, {"kind", "width", "taper", "inside", "tip", "max_fraction", "top_depth",
                     "top_taper", "lower_depth", "lower_depth_file", "bottom_taper"});
   f.width = Real(t, sec, "width", 0.0, true);
   f.taper = Real(t, sec, "taper", 0.0, true);
   f.inside = Real(t, sec, "inside", 0.0, true);
   f.tip = Real(t, sec, "tip", 0.0, true);
   if (t.contains("max_fraction"))
   {
      f.max_fraction = Real(t, sec, "max_fraction", 0.0);
      MFEM_VERIFY(f.max_fraction > 0.0, "[" << sec << "] max_fraction must be > 0");
   }
   // 3-D surfaces (UCERF 3-D plan rev5, P1.2; cycle/fault_surface_zones.hpp)
   if (t.contains("top_depth"))
   {
      f.top_depth = Real(t, sec, "top_depth", 0.0);
      MFEM_VERIFY(f.top_depth >= 0.0, "[" << sec << "] top_depth must be >= 0");
   }
   f.top_taper = Real(t, sec, "top_taper", 0.0);
   if (t.contains("lower_depth"))
   {
      f.lower_depth = Real(t, sec, "lower_depth", 0.0);
      MFEM_VERIFY(f.lower_depth > 0.0, "[" << sec << "] lower_depth must be > 0");
   }
   f.lower_depth_file = Str(t, sec, "lower_depth_file", "");
   f.bottom_taper = Real(t, sec, "bottom_taper", 0.0);
   f.set = true;
   f.Validate(name);
   return f;
}

} // namespace detail
#endif // SEAS_USE_TOML

inline CycleConfig CycleConfig::Load(const std::string &deck)
{
#ifndef SEAS_USE_TOML
   MFEM_ABORT("CycleConfig::Load: built without toml11 (extern/toml11); "
              "rebuild with the submodule initialised");
   return CycleConfig();
#else
   using namespace detail;
   CycleConfig c;
   c.deck_path = deck;
   c.shared = spatial::LoadSpatialFrictionConfig(deck);
   const spatial::SpatialFrictionConfig &s = c.shared;

   // ---- shared sections the cycle relies on ----
   MFEM_VERIFY(s.law == spatial::FrictionLawKind::RateState && s.rate_state.has_value(),
               "fd_cycle: [meta].law must be \"rate_state\" with a [friction.rate_state] block");
   MFEM_VERIFY(!s.velocity.use_sidecar && s.material.kind == spatial::MaterialKind::Constant,
               "fd_cycle: P1 supports the constant material only "
               "([velocity].use_sidecar = false, [material] kind constant)");
   MFEM_VERIFY(s.stress.kind == spatial::StressSourceKind::FaultLocalPrestress ||
               s.stress.kind == spatial::StressSourceKind::ConstantTensor,
               "fd_cycle: [stress].kind must be \"fault_local_prestress\" (the cycle "
               "takes sigma_n from it; the shear prestress is BuildPrestress's steady state) "
               "or \"constant_tensor\" (sigma_n and tau0 projected from the tensor)");
   if (s.stress.kind == spatial::StressSourceKind::ConstantTensor)
   {
      // The loader required all six components; the Nitsche driver's layout.
      const spatial::StressSpec &t = s.stress;
      c.tensor_prestress = true;
      c.stress_tensor = {{t.sigma_xx_pa, t.sigma_xy_pa, t.sigma_xz_pa,
                          t.sigma_xy_pa, t.sigma_yy_pa, t.sigma_yz_pa,
                          t.sigma_xz_pa, t.sigma_yz_pa, t.sigma_zz_pa}};
      // No scalar sigma_n: the QD kernel reads the per-DOF values (QDPhase).
      c.sigma_n = std::numeric_limits<real_t>::quiet_NaN();
   }
   else
   {
      MFEM_VERIFY(s.stress.tau_strike_pa == 0.0 && s.stress.tau_dip_pa == 0.0 &&
                  s.stress.fault_local_patches.empty(),
                  "fd_cycle: [stress].tau_strike_pa and tau_dip_pa must be 0 and no "
                  "[[stress.patch]] given: the shear prestress is the steady state at "
                  "V_init (BuildPrestress), so a deck value would be ignored");
      c.sigma_n = s.stress.sigma_n_pa;
      MFEM_VERIFY(c.sigma_n == s.rate_state->sigma_n_default,
                  "fd_cycle: [stress].sigma_n_pa (" << c.sigma_n << ") must equal "
                  "[friction.rate_state].sigma_n_default (" << s.rate_state->sigma_n_default << ")");
   }
   MFEM_VERIFY(s.stress.pore_pressure.P_p_pa == 0.0 &&
               s.stress.pore_pressure.P_p_grad_pa_per_m == 0.0,
               "fd_cycle: [pore_pressure] must be zero: [friction.rate_state]."
               "sigma_n_default is the effective normal stress the QD kernel uses");
   for (const auto &r : s.rate_state->spatial)
   {
      MFEM_VERIFY(std::isnan(r.V_init),
                  "fd_cycle: a [[friction.rate_state.spatial]] rule sets V_init; the "
                  "initial slip rate comes from [cycle.fields.V_init] only");
   }
   c.fault_attr = s.boundary.fault_attr;
   MFEM_VERIFY(c.fault_attr == 3 && s.boundary.natural_attrs == std::vector<int>{1} &&
               s.boundary.absorbing_attrs.empty(),
               "fd_cycle: P1 uses the QD operator's far-field boundary layout "
               "(ElasticityDomainOperator legacy ctor, BCMode::FarField): fault 3, "
               "natural [1], Dirichlet 5, no absorbing.  Set [boundary] fault_attr = 3, "
               "natural_attrs = [1], absorbing_attrs = []");
   c.t_final = s.time.tfinal;
   c.dt_init = s.time.dt_initial;
   MFEM_VERIFY(c.t_final > 0.0, "fd_cycle: [time].tfinal must be > 0");
   MFEM_VERIFY(c.dt_init > 0.0, "fd_cycle: [time].dt_initial must be an explicit "
               "value > 0 (the first QD step; seas_bp5_full --tandem-time-stepping uses 0.01 s)");
   c.output.dir = s.output.output_dir;

   // ---- [cycle] ----
   const toml::value root = toml::parse(deck);
   MFEM_VERIFY(root.contains("cycle"), "fd_cycle: the deck has no [cycle] section");
   const toml::value &cy = root.at("cycle");
   if (c.tensor_prestress)
   {
      MFEM_VERIFY(!root.contains("stress_region"),
                  "fd_cycle: [[stress_region]] with [stress] kind = \"constant_tensor\": the "
                  "cycle reads the one tensor of [stress]");
      MFEM_VERIFY(!(root.contains("friction") && root.at("friction").contains("rate_state") &&
                    root.at("friction").at("rate_state").contains("sigma_n_default")),
                  "fd_cycle: [friction.rate_state].sigma_n_default with [stress] kind = "
                  "\"constant_tensor\": the tensor gives sigma_n at every fault DOF");
   }
   OnlyKeys(cy, "cycle", {"ic", "switching", "qd_radiation_damping", "mesh_scale",
                          "plate_rate", "penalty_factor", "sigma_n_floor_pa", "device_step",
                          "qd", "switch",
                          "probe", "quench", "relaxation", "opening",
                          "prestress", "fields", "output", "checkpoint", "snapshots",
                          "benchmark", "lts", "loading", "absorbing", "finite_width",
                          "pml"});
   c.ic = Str(cy, "cycle", "ic", "", true);
   MFEM_VERIFY(c.ic == "gold" || c.ic == "scec_fd",
               "[cycle].ic must be \"gold\" or \"scec_fd\"; got \"" << c.ic << "\"");
   c.switching = Bool(cy, "cycle", "switching", false);
   MFEM_VERIFY(!c.switching || !c.IsGold(),
               "[cycle].switching = true is refused with ic = \"gold\": that set starts "
               "at V = V_i = 0.01 m/s = V_on, so the start regime would depend on "
               "round-off (plan 4.2); use ic = \"scec_fd\"");
   c.qd_radiation_damping = Bool(cy, "cycle", "qd_radiation_damping", true);
   c.device_step = Bool(cy, "cycle", "device_step", false);
   MFEM_VERIFY(c.qd_radiation_damping || !c.IsGold(),
               "[cycle].qd_radiation_damping = false is refused with ic = \"gold\": "
               "that set's tau0 contains eta V (BP5 eq. 20)");
   MFEM_VERIFY(c.qd_radiation_damping, "[cycle].qd_radiation_damping = false is not "
               "implemented: the QD kernel always carries eta V");
   c.mesh_scale = Real(cy, "cycle", "mesh_scale", 1.0);
   MFEM_VERIFY(c.mesh_scale > 0.0, "[cycle].mesh_scale must be > 0");
   c.plate_rate = Real(cy, "cycle", "plate_rate", 0.0, true);
   MFEM_VERIFY(c.plate_rate > 0.0, "[cycle].plate_rate must be > 0");
   c.penalty_factor = Real(cy, "cycle", "penalty_factor", c.penalty_factor);
   MFEM_VERIFY(c.penalty_factor > 0.0, "[cycle].penalty_factor must be > 0");
   if (cy.contains("sigma_n_floor_pa"))
   {
      c.sigma_n_floor = Real(cy, "cycle", "sigma_n_floor_pa", 0.0);
      MFEM_VERIFY(std::isfinite(c.sigma_n_floor) && c.sigma_n_floor > 0.0,
                  "[cycle].sigma_n_floor_pa = " << c.sigma_n_floor << " must be > 0 Pa "
                  "(leave it out for no floor)");
   }
   if (cy.contains("relaxation"))
   {
      const std::string sec = "cycle.relaxation";
      const toml::value &rx = cy.at("relaxation");
      OnlyKeys(rx, sec, {"t_relax_yr", "opening"});
      const real_t ty = Real(rx, sec, "t_relax_yr", 0.0, true);
      MFEM_VERIFY(std::isfinite(ty) && ty > 0.0,
                  "[" << sec << "].t_relax_yr = " << ty << " must be > 0 (leave the "
                  "section out for no relaxation)");
      c.relax_t = ty * 365.25 * 24.0 * 3600.0;   // BP5Params::seconds_per_year
      c.relax_opening = Str(rx, sec, "opening", c.relax_opening);
      MFEM_VERIFY(c.relax_opening == "elastic" || c.relax_opening == "relaxed",
                  "[" << sec << "].opening = \"" << c.relax_opening << "\"; use "
                  "\"elastic\" (the default: the opening rule reads the elastic normal "
                  "stress) or \"relaxed\" (it reads the relaxed one; [cycle.qd] "
                  "integrator = \"esdirk\" only)");
   }
   if (cy.contains("opening"))
   {
      const std::string sec = "cycle.opening";
      const toml::value &op = cy.at("opening");
      OnlyKeys(op, sec, {"mode", "max_passes", "sigma_tol_pa", "floor_taper"});
      OpeningConfig &o = c.opening;
      o.mode = Str(op, sec, "mode", "", true);
      MFEM_VERIFY(o.mode == "shear_free" || o.mode == "contact",
                  "[" << sec << "].mode = \"" << o.mode << "\"; use \"shear_free\" "
                  "(version A) or \"contact\" (version B, fault opening plan rev 1), "
                  "or leave the section out");
      o.max_passes = Int(op, sec, "max_passes", o.max_passes);
      MFEM_VERIFY(o.max_passes >= 1, "[" << sec << "].max_passes = " << o.max_passes
                  << " must be >= 1");
      // contact-only knobs: version A keeps today's law untouched
      MFEM_VERIFY(o.Contact() || (!op.contains("sigma_tol_pa") &&
                                  !op.contains("floor_taper")),
                  "[" << sec << "] sigma_tol_pa and floor_taper belong to mode = "
                  "\"contact\" (version B); mode = \"" << o.mode
                  << "\" does not read them");
      o.sigma_tol = Real(op, sec, "sigma_tol_pa", o.sigma_tol);
      MFEM_VERIFY(std::isfinite(o.sigma_tol) && o.sigma_tol >= 0.0,
                  "[" << sec << "].sigma_tol_pa = " << o.sigma_tol
                  << " must be >= 0 (0 = the pure law, D-B7)");
      o.floor_taper = Bool(op, sec, "floor_taper", o.floor_taper);
   }

   if (cy.contains("qd"))
   {
      const toml::value &q = cy.at("qd");
      MFEM_VERIFY(!q.contains("penalty_factor"), "[cycle.qd].penalty_factor is now "
                  "[cycle].penalty_factor: one value for both regimes' stiffness");
      OnlyKeys(q, "cycle.qd", {"solver", "blr_tol", "petsc_options", "ts_atol", "ts_rtol",
                               "operators", "green", "exact_retry", "integrator",
                               "esdirk_type", "newton_tol", "newton_max_it",
                               "jacobian_reuse", "newton_local", "dense_lu",
                               "stage_guess", "pcg_rel_tol", "pcg_max_it",
                               "pcg_preconditioner", "pcg_amg_strength",
                               "pcg_smoother", "pcg_guess", "pcg_guess_vectors",
                               "pcg_tol_rule", "pcg_tol_min", "pcg_tol_max",
                               "pcg_tol_safety", "pcg_tol_traction_factor",
                               "pcg_tol_rate", "pcg_log_every"});
      c.qd.solver = Str(q, "cycle.qd", "solver", c.qd.solver);
      for (const char *k : {"pcg_rel_tol", "pcg_max_it", "pcg_preconditioner",
                            "pcg_amg_strength", "pcg_smoother", "pcg_guess",
                            "pcg_guess_vectors", "pcg_tol_rule", "pcg_tol_min",
                            "pcg_tol_max", "pcg_tol_safety",
                            "pcg_tol_traction_factor", "pcg_tol_rate", "pcg_log_every"})
      {
         MFEM_VERIFY(c.qd.solver == "pcg" || !q.contains(k), "[cycle.qd]." << k
                     << " needs [cycle.qd].solver = \"pcg\"");
      }
      c.qd.pcg_rel_tol = Real(q, "cycle.qd", "pcg_rel_tol", c.qd.pcg_rel_tol);
      c.qd.pcg_max_it = Int(q, "cycle.qd", "pcg_max_it", c.qd.pcg_max_it);
      c.qd.pcg_preconditioner = Str(q, "cycle.qd", "pcg_preconditioner",
                                    c.qd.pcg_preconditioner);
      MFEM_VERIFY(c.qd.pcg_preconditioner == "amg" || !q.contains("pcg_amg_strength"),
                  "[cycle.qd].pcg_amg_strength needs [cycle.qd].pcg_preconditioner "
                  "= \"amg\" (the aux_h1 coarse AMG uses hypre's systems defaults)");
      c.qd.pcg_amg_strength = Real(q, "cycle.qd", "pcg_amg_strength",
                                   c.qd.pcg_amg_strength);
      c.qd.pcg_smoother = Str(q, "cycle.qd", "pcg_smoother", c.qd.pcg_smoother);
      c.qd.pcg_guess = Str(q, "cycle.qd", "pcg_guess", c.qd.pcg_guess);
      MFEM_VERIFY(c.qd.pcg_guess == "projection" || !q.contains("pcg_guess_vectors"),
                  "[cycle.qd].pcg_guess_vectors needs [cycle.qd].pcg_guess = "
                  "\"projection\"");
      c.qd.pcg_guess_vectors = Int(q, "cycle.qd", "pcg_guess_vectors",
                                   c.qd.pcg_guess_vectors);
      c.qd.pcg_tol_rule = Str(q, "cycle.qd", "pcg_tol_rule", c.qd.pcg_tol_rule);
      for (const char *k : {"pcg_tol_min", "pcg_tol_max", "pcg_tol_safety",
                            "pcg_tol_traction_factor", "pcg_tol_rate"})
      {
         MFEM_VERIFY(c.qd.pcg_tol_rule == "step_error" || !q.contains(k),
                     "[cycle.qd]." << k << " needs [cycle.qd].pcg_tol_rule = "
                     "\"step_error\"");
      }
      c.qd.pcg_tol_min = Real(q, "cycle.qd", "pcg_tol_min", c.qd.pcg_tol_min);
      c.qd.pcg_tol_max = Real(q, "cycle.qd", "pcg_tol_max", c.qd.pcg_tol_max);
      c.qd.pcg_tol_safety = Real(q, "cycle.qd", "pcg_tol_safety", c.qd.pcg_tol_safety);
      c.qd.pcg_tol_traction_factor = Real(q, "cycle.qd", "pcg_tol_traction_factor",
                                          c.qd.pcg_tol_traction_factor);
      c.qd.pcg_tol_rate = Real(q, "cycle.qd", "pcg_tol_rate", c.qd.pcg_tol_rate);
      c.qd.pcg_log_every = Int(q, "cycle.qd", "pcg_log_every", c.qd.pcg_log_every);
      c.qd.blr_tol = Real(q, "cycle.qd", "blr_tol", c.qd.blr_tol);
      c.qd.petsc_options = Str(q, "cycle.qd", "petsc_options", c.qd.petsc_options);
      c.qd.ts_atol = Real(q, "cycle.qd", "ts_atol", c.qd.ts_atol);
      c.qd.ts_rtol = Real(q, "cycle.qd", "ts_rtol", c.qd.ts_rtol);
      c.qd.operators = Str(q, "cycle.qd", "operators", c.qd.operators);
      c.qd.exact_retry = Bool(q, "cycle.qd", "exact_retry", c.qd.exact_retry);
      c.qd.integrator = Str(q, "cycle.qd", "integrator", c.qd.integrator);
      MFEM_VERIFY(c.qd.integrator == "dp5" || c.qd.integrator == "esdirk",
                  "[cycle.qd].integrator = \"" << c.qd.integrator << "\"; use \"dp5\" "
                  "(the explicit RK of petsc_options) or \"esdirk\" (option I)");
      for (const char *k : {"esdirk_type", "newton_tol", "newton_max_it", "jacobian_reuse",
                            "newton_local", "dense_lu", "stage_guess"})
      {
         MFEM_VERIFY(c.qd.Esdirk() || !q.contains(k), "[cycle.qd]." << k << " needs "
                     "[cycle.qd].integrator = \"esdirk\"");
      }
      c.qd.esdirk_type = Str(q, "cycle.qd", "esdirk_type", c.qd.esdirk_type);
      c.qd.newton_tol = Real(q, "cycle.qd", "newton_tol", c.qd.newton_tol);
      c.qd.newton_max_it = Int(q, "cycle.qd", "newton_max_it", c.qd.newton_max_it);
      c.qd.jacobian_reuse = Str(q, "cycle.qd", "jacobian_reuse", c.qd.jacobian_reuse);
      c.qd.newton_local = Bool(q, "cycle.qd", "newton_local", c.qd.newton_local);
      c.qd.dense_lu = Str(q, "cycle.qd", "dense_lu", c.qd.dense_lu);
      c.qd.stage_guess = Str(q, "cycle.qd", "stage_guess", c.qd.stage_guess);
      if (q.contains("green"))
      {
         const std::string sec = "cycle.qd.green";
         const toml::value &g = q.at("green");
         OnlyKeys(g, sec, {"enabled", "compress", "cache", "hcache", "block", "tol",
                           "leaf", "eta", "compress_mem_gib", "check_every"});
         QDGreenDeck &gr = c.qd.green;
         gr.enabled = Bool(g, sec, "enabled", true);
         gr.compress = Real(g, sec, "compress", gr.compress);
         gr.cache = Str(g, sec, "cache", gr.cache);
         gr.hcache = Str(g, sec, "hcache", gr.hcache);
         gr.block = Int(g, sec, "block", gr.block);
         gr.tol = Real(g, sec, "tol", gr.tol);
         gr.leaf = Int(g, sec, "leaf", gr.leaf);
         gr.eta = Real(g, sec, "eta", gr.eta);
         gr.compress_mem_gib = Real(g, sec, "compress_mem_gib", gr.compress_mem_gib);
         gr.check_every = Int(g, sec, "check_every", gr.check_every);
         // seas_bp5_full's checks of the same values
         MFEM_VERIFY(gr.compress == 0.0 || (gr.compress > 0.0 && gr.compress < 1.0),
                     "[" << sec << "].compress must be 0 (dense G) or in (0, 1)");
         MFEM_VERIFY(gr.hcache.empty() || gr.compress > 0.0,
                     "[" << sec << "].hcache needs compress > 0");
         MFEM_VERIFY(gr.block >= 1 && gr.leaf >= 1 && gr.tol > 0.0 && gr.eta > 0.0 &&
                     gr.compress_mem_gib > 0.0 && gr.check_every >= 0,
                     "[" << sec << "] block, leaf, tol, eta and compress_mem_gib must be "
                     "> 0, check_every >= 0");
      }
   }
   MFEM_VERIFY(c.qd.solver == "mumps" || c.qd.solver == "mumps_blr"
               || c.qd.solver == "pcg",
               "[cycle.qd].solver must be \"mumps\", \"mumps_blr\" or \"pcg\"");
   if (c.qd.solver == "pcg")
   {
      MFEM_VERIFY(c.qd.pcg_rel_tol > 0.0 && c.qd.pcg_rel_tol < 1.0,
                  "[cycle.qd].pcg_rel_tol must lie in (0, 1), got " << c.qd.pcg_rel_tol);
      MFEM_VERIFY(c.qd.pcg_max_it >= 1,
                  "[cycle.qd].pcg_max_it must be >= 1, got " << c.qd.pcg_max_it);
      MFEM_VERIFY(c.qd.pcg_amg_strength > 0.0 && c.qd.pcg_amg_strength < 1.0,
                  "[cycle.qd].pcg_amg_strength must lie in (0, 1), got "
                  << c.qd.pcg_amg_strength);
      MFEM_VERIFY(c.qd.pcg_preconditioner == "amg"
                  || c.qd.pcg_preconditioner == "aux_h1",
                  "[cycle.qd].pcg_preconditioner must be \"amg\" or \"aux_h1\", got \""
                  << c.qd.pcg_preconditioner << "\"");
      MFEM_VERIFY(c.qd.pcg_smoother == "default" || c.qd.pcg_smoother == "l1_jacobi"
                  || c.qd.pcg_smoother == "chebyshev",
                  "[cycle.qd].pcg_smoother must be \"default\", \"l1_jacobi\" "
                  "or \"chebyshev\", got \"" << c.qd.pcg_smoother << "\"");
      MFEM_VERIFY(c.qd.pcg_guess == "zero" || c.qd.pcg_guess == "last"
                  || c.qd.pcg_guess == "projection",
                  "[cycle.qd].pcg_guess must be \"zero\", \"last\" or "
                  "\"projection\", got \"" << c.qd.pcg_guess << "\"");
      MFEM_VERIFY(c.qd.pcg_guess_vectors >= 1,
                  "[cycle.qd].pcg_guess_vectors must be >= 1, got "
                  << c.qd.pcg_guess_vectors);
      MFEM_VERIFY(c.qd.pcg_tol_rule == "fixed" || c.qd.pcg_tol_rule == "step_error",
                  "[cycle.qd].pcg_tol_rule must be \"fixed\" or \"step_error\", "
                  "got \"" << c.qd.pcg_tol_rule << "\"");
      MFEM_VERIFY(c.qd.pcg_tol_min > 0.0 && c.qd.pcg_tol_min <= c.qd.pcg_tol_max
                  && c.qd.pcg_tol_max < 1.0,
                  "[cycle.qd]: 0 < pcg_tol_min <= pcg_tol_max < 1 is needed, got "
                  << c.qd.pcg_tol_min << " and " << c.qd.pcg_tol_max);
      MFEM_VERIFY(c.qd.pcg_tol_safety > 0.0 && c.qd.pcg_tol_safety <= 1.0,
                  "[cycle.qd].pcg_tol_safety must lie in (0, 1], got "
                  << c.qd.pcg_tol_safety);
      MFEM_VERIFY(c.qd.pcg_tol_traction_factor > 0.0,
                  "[cycle.qd].pcg_tol_traction_factor must be > 0, got "
                  << c.qd.pcg_tol_traction_factor);
      MFEM_VERIFY(c.qd.pcg_tol_rate >= 0.0 && c.qd.pcg_tol_rate < 1.0,
                  "[cycle.qd].pcg_tol_rate must lie in [0, 1), got " << c.qd.pcg_tol_rate);
      MFEM_VERIFY(c.qd.pcg_log_every >= 0,
                  "[cycle.qd].pcg_log_every must be >= 0, got " << c.qd.pcg_log_every);
      MFEM_VERIFY(!c.qd.green.enabled, "[cycle.qd] solver = \"pcg\" with "
                  "[cycle.qd.green]: the Green's function is a direct-solver "
                  "build; use one or the other");
   }
   MFEM_VERIFY(c.qd.operators == "loops" || c.qd.operators == "matrix",
               "[cycle.qd].operators must be \"loops\" or \"matrix\"");
   MFEM_VERIFY(!c.qd.green.enabled || c.qd.operators == "matrix",
               "[cycle.qd.green] needs [cycle.qd].operators = \"matrix\" (the Green's "
               "function is built from the stage operators)");
   MFEM_VERIFY(!c.RelaxedOpening() || c.qd.Esdirk(), "[cycle.relaxation] opening = "
               "\"relaxed\" needs [cycle.qd] integrator = \"esdirk\" (the DP5 path's "
               "opening rule reads the elastic normal stress)");
   if (c.qd.Esdirk())
   {
      MFEM_VERIFY(c.qd.pcg_tol_rule == "fixed", "[cycle.qd].pcg_tol_rule = \"step_error\" "
                  "is not coded for integrator = \"esdirk\"");
      // option I, decisions P1, P2, P5, P6 (plan "Option I: implementation
      // and test plan"); a 3-D mesh is refused where the Green's function
      // is known (QDPhase::Setup)
      const std::string sec = "[cycle.qd].integrator = \"esdirk\"";
      MFEM_VERIFY(c.opening.Contact(), sec << " needs [cycle.opening] mode = "
                  "\"contact\" (the contact condition is part of each stage solve)");
      MFEM_VERIFY(c.qd.green.enabled && c.qd.green.compress == 0.0, sec << " needs the "
                  "dense [cycle.qd.green] (no compress): its Newton matrix is G plus a "
                  "diagonal, factored densely");
      MFEM_VERIFY(!c.Relaxation() || c.RelaxedOpening(), sec << " with "
                  "[cycle.relaxation]: option I runs without the sigma_n' relaxation "
                  "(decision P6) or with [cycle.relaxation] opening = \"relaxed\"");
      MFEM_VERIFY(c.qd.esdirk_type == "3" || c.qd.esdirk_type == "4" ||
                  c.qd.esdirk_type == "5", "[cycle.qd].esdirk_type = \"" << c.qd.esdirk_type
                  << "\"; use \"3\", \"4\" or \"5\" (PETSc arkimex types that are "
                  "stiffly accurate ESDIRKs when run fully implicit)");
      MFEM_VERIFY(c.qd.newton_tol > 0.0 && c.qd.newton_max_it >= 1,
                  "[cycle.qd] newton_tol must be > 0 and newton_max_it >= 1");
      MFEM_VERIFY(c.qd.jacobian_reuse == "step" || c.qd.jacobian_reuse == "stage" ||
                  c.qd.jacobian_reuse == "iteration", "[cycle.qd].jacobian_reuse = \""
                  << c.qd.jacobian_reuse << "\"; use \"step\", \"stage\" or "
                  "\"iteration\"");
      MFEM_VERIFY(c.qd.dense_lu == "serial" || c.qd.dense_lu == "shared",
                  "[cycle.qd].dense_lu = \"" << c.qd.dense_lu << "\"; use \"serial\" or "
                  "\"shared\"");
      MFEM_VERIFY(c.qd.stage_guess == "previous" || c.qd.stage_guess == "extrapolate",
                  "[cycle.qd].stage_guess = \"" << c.qd.stage_guess << "\"; use "
                  "\"previous\" or \"extrapolate\"");
   }

   if (cy.contains("switch"))
   {
      const std::string sec = "cycle.switch";
      const toml::value &w = cy.at("switch");
      OnlyKeys(w, sec, {"V_on", "V_off", "T_dwell", "T_min", "T_max", "max_dynamic_phases"});
      SwitchConfig &sw = c.switch_cfg;
      sw.V_on = Real(w, sec, "V_on", sw.V_on);
      sw.V_off = Real(w, sec, "V_off", sw.V_off);
      sw.T_dwell = Real(w, sec, "T_dwell", sw.T_dwell);
      sw.T_min = Real(w, sec, "T_min", sw.T_min);
      sw.T_max = Real(w, sec, "T_max", sw.T_max);
      sw.max_dynamic_phases = Int(w, sec, "max_dynamic_phases", sw.max_dynamic_phases);
   }
   {
      const SwitchConfig &sw = c.switch_cfg;
      MFEM_VERIFY(sw.V_off > 0.0 && sw.V_on > sw.V_off,
                  "[cycle.switch] needs 0 < V_off < V_on; got V_off = " << sw.V_off
                  << ", V_on = " << sw.V_on);
      MFEM_VERIFY(sw.T_dwell >= 0.0 && sw.T_min >= 0.0 && sw.T_max > sw.T_min,
                  "[cycle.switch] needs T_dwell >= 0, T_min >= 0, T_max > T_min");
      MFEM_VERIFY(sw.max_dynamic_phases >= 0,
                  "[cycle.switch].max_dynamic_phases must be >= 0 (0 = no limit)");
   }

   if (cy.contains("probe"))
   {
      const std::string sec = "cycle.probe";
      const toml::value &pr = cy.at("probe");
      OnlyKeys(pr, sec, {"V_off", "T_dwell"});
      c.probe.V_off = PositiveReals(pr, sec, "V_off");
      c.probe.T_dwell = PositiveReals(pr, sec, "T_dwell");
      MFEM_VERIFY(!c.Relaxation(), "[cycle.probe] with [cycle.relaxation]: the switch "
                  "probe's QD solves would move the relaxation clock (relaxation design "
                  "rev 0); run the probe without it");
      MFEM_VERIFY(!c.opening.On(), "[cycle.probe] with [cycle.opening]: the switch "
                  "probe's QD solves do not carry the open set; run the probe without it");
      MFEM_VERIFY(c.switching, "[cycle.probe] needs [cycle].switching = true");
   }

   MFEM_VERIFY(cy.contains("prestress"), "[cycle.prestress] is required");
   {
      const toml::value &p = cy.at("prestress");
      OnlyKeys(p, "cycle.prestress", {"V_background", "eta_V_init", "a"});
      c.prestress.V_background = Real(p, "cycle.prestress", "V_background", 0.0, true);
      MFEM_VERIFY(c.prestress.V_background > 0.0, "[cycle.prestress].V_background must be > 0");
      c.prestress.include_eta = Bool(p, "cycle.prestress", "eta_V_init", c.IsGold());
      MFEM_VERIFY(c.prestress.include_eta || !c.IsGold(),
                  "[cycle.prestress].eta_V_init = false with ic = \"gold\": the gold IC set "
                  "(Tandem convention) adds eta |V_init| to tau0");
      c.prestress.a = Str(p, "cycle.prestress", "a", c.prestress.a);
      MFEM_VERIFY(c.prestress.a == "local" || c.prestress.AMax(),
                  "[cycle.prestress].a must be \"local\" or \"amax\"; got \""
                  << c.prestress.a << "\"");
      MFEM_VERIFY(!c.tensor_prestress || !c.prestress.AMax(),
                  "[cycle.prestress].a = \"amax\" with [stress] kind = \"constant_tensor\": "
                  "a_max shapes the steady-state tau0, which the tensor replaces");
   }

   MFEM_VERIFY(cy.contains("fields"), "[cycle.fields] is required");
   {
      const toml::value &f = cy.at("fields");
      OnlyKeys(f, "cycle.fields", {"V_init_dip", "a", "Dc", "V_init"});
      c.fields.V_init_dip = Real(f, "cycle.fields", "V_init_dip", 0.0, true);
      c.fields.a_tip_zone = TipZone(f, "a");
      if (!c.fields.a_tip_zone.set) { c.fields.a = Field(c.deck_vectors, f, "a"); }
      c.fields.Dc = Field(c.deck_vectors, f, "Dc");
      c.fields.V_init = Field(c.deck_vectors, f, "V_init");
      MFEM_VERIFY((c.fields.a.set || c.fields.a_tip_zone.set) && c.fields.Dc.set &&
                  c.fields.V_init.set,
                  "[cycle.fields.a], [cycle.fields.Dc] and [cycle.fields.V_init] are required");
   }

   MFEM_VERIFY(cy.contains("output"), "[cycle.output] is required");
   {
      const std::string sec = "cycle.output";
      const toml::value &o = cy.at("output");
      OnlyKeys(o, sec, {"prefix", "fast_V", "dt_fast", "dt_slow", "event_V", "event_dwell",
                        "plane_origin", "plane_axis1", "plane_axis2", "station_sigma_n",
                        "handback_table", "station"});
      OutputConfig &oc = c.output;
      oc.prefix = Str(o, sec, "prefix", "", true);
      oc.fast_V = Real(o, sec, "fast_V", oc.fast_V);
      oc.dt_fast = Real(o, sec, "dt_fast", oc.dt_fast);
      oc.dt_slow = Real(o, sec, "dt_slow", oc.dt_slow);
      oc.event_V = Real(o, sec, "event_V", oc.event_V);
      oc.event_dwell = Real(o, sec, "event_dwell", oc.event_dwell);
      oc.plane_origin = Vec3(c.deck_vectors, o, sec, "plane_origin", oc.plane_origin);
      oc.plane_axis1 = Vec3(c.deck_vectors, o, sec, "plane_axis1", oc.plane_axis1);
      oc.plane_axis2 = Vec3(c.deck_vectors, o, sec, "plane_axis2", oc.plane_axis2);
      oc.station_sigma_n = Bool(o, sec, "station_sigma_n", oc.station_sigma_n);
      oc.handback_table = Bool(o, sec, "handback_table", oc.handback_table);
      MFEM_VERIFY(oc.dt_fast > 0.0 && oc.dt_slow > 0.0 && oc.fast_V > 0.0 &&
                  oc.event_V > 0.0 && oc.event_dwell >= 0.0,
                  "[cycle.output] fast_V, dt_fast, dt_slow, event_V must be > 0, "
                  "event_dwell >= 0");
      auto dot = [](const std::array<real_t, 3> &u, const std::array<real_t, 3> &v)
      { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; };
      MFEM_VERIFY(std::abs(dot(oc.plane_axis1, oc.plane_axis1) - 1.0) < 1e-12 &&
                  std::abs(dot(oc.plane_axis2, oc.plane_axis2) - 1.0) < 1e-12 &&
                  std::abs(dot(oc.plane_axis1, oc.plane_axis2)) < 1e-12,
                  "[cycle.output] plane_axis1 and plane_axis2 must be orthonormal");
      if (o.contains("station"))
      {
         MFEM_VERIFY(o.at("station").is_array(),
                     "[[cycle.output.station]] must be an array of tables");
         for (const toml::value &st : o.at("station").as_array())
         {
            OnlyKeys(st, "cycle.output.station", {"name", "x"});
            StationSpec sp;
            sp.name = Str(st, "cycle.output.station", "name", "", true);
            sp.x = Vec3(c.deck_vectors, st, "cycle.output.station", "x", sp.x, true);
            oc.stations.push_back(sp);
         }
      }
   }

   if (cy.contains("checkpoint"))
   {
      const toml::value &k = cy.at("checkpoint");
      OnlyKeys(k, "cycle.checkpoint", {"every_qd_steps"});
      c.checkpoint_every = Int(k, "cycle.checkpoint", "every_qd_steps", 0);
      MFEM_VERIFY(c.checkpoint_every >= 0, "[cycle.checkpoint].every_qd_steps must be >= 0");
   }

   if (cy.contains("snapshots"))
   {
      const toml::value &sn = cy.at("snapshots");
      OnlyKeys(sn, "cycle.snapshots", {"fault", "surface", "volume"});
      SnapshotConfig &sc = c.snapshots;
      if (sn.contains("fault"))
      {
         sc.fault = SnapshotKind(sn.at("fault"), "cycle.snapshots.fault", {});
      }
      if (sn.contains("surface"))
      {
         const std::string sec = "cycle.snapshots.surface";
         const toml::value &s2 = sn.at("surface");
         sc.surface = SnapshotKind(s2, sec, {"attrs", "plane_normal", "plane_offset",
                                             "plane_tol"});
         sc.surface_attrs = Ints(s2, sec, "attrs", sc.surface_attrs);
         sc.surface_normal = Vec3(c.deck_vectors, s2, sec, "plane_normal", sc.surface_normal);
         sc.surface_offset = Real(s2, sec, "plane_offset", sc.surface_offset);
         sc.surface_tol = Real(s2, sec, "plane_tol", sc.surface_tol);
         const std::array<real_t, 3> &n = sc.surface_normal;
         MFEM_VERIFY(std::abs(n[0] * n[0] + n[1] * n[1] + n[2] * n[2] - 1.0) < 1e-12,
                     "[" << sec << "].plane_normal must be a unit vector");
         MFEM_VERIFY(sc.surface_tol > 0.0, "[" << sec << "].plane_tol must be > 0");
      }
      if (sn.contains("volume"))
      {
         const std::string sec = "cycle.snapshots.volume";
         const toml::value &v = sn.at("volume");
         sc.volume = SnapshotKind(v, sec, {"box_min", "box_max"});
         MFEM_VERIFY(v.contains("box_min") == v.contains("box_max"),
                     "[" << sec << "] box_min and box_max go together");
         sc.volume_box = v.contains("box_min");
         if (sc.volume_box)
         {
            sc.volume_box_min = Vec3(c.deck_vectors, v, sec, "box_min", sc.volume_box_min, true);
            sc.volume_box_max = Vec3(c.deck_vectors, v, sec, "box_max", sc.volume_box_max, true);
            for (int d = 0; d < 3; d++)
            {
               MFEM_VERIFY(sc.volume_box_min[d] <= sc.volume_box_max[d],
                           "[" << sec << "] box_min must not exceed box_max (entry " << d
                           << ")");
            }
         }
      }
   }

   if (cy.contains("benchmark"))
   {
      const std::string sec = "cycle.benchmark";
      const toml::value &b = cy.at("benchmark");
      OnlyKeys(b, sec, {"enabled", "region_x2", "region_x3", "rupture_V", "profile_dt_slow",
                        "profile_dt_fast", "volume_axes", "volume_station", "profile",
                        "profile_sigma_n"});
      BenchmarkConfig &bc = c.bench;
      bc.enabled = Bool(b, sec, "enabled", true);
      auto range = [&](const std::string &key)
      {
         MFEM_VERIFY(b.contains(key), "[" << sec << "]." << key << " is required");
         const toml::value &v = b.at(key);
         MFEM_VERIFY(v.is_array() && v.as_array().size() == 2,
                     "[" << sec << "]." << key << " must be [min, max]");
         std::array<real_t, 2> r;
         for (int i = 0; i < 2; i++)
         {
            const toml::value &e = v.as_array()[i];
            MFEM_VERIFY(e.is_floating() || e.is_integer(),
                        "[" << sec << "]." << key << " must hold numbers");
            r[i] = e.is_floating() ? static_cast<real_t>(e.as_floating())
                                   : static_cast<real_t>(e.as_integer());
         }
         MFEM_VERIFY(r[0] < r[1], "[" << sec << "]." << key << " needs min < max");
         return r;
      };
      bc.region_x2 = range("region_x2");
      bc.region_x3 = range("region_x3");
      bc.rupture_V = Real(b, sec, "rupture_V", c.output.event_V);
      bc.profile_dt_slow = Real(b, sec, "profile_dt_slow", bc.profile_dt_slow);
      bc.profile_dt_fast = Real(b, sec, "profile_dt_fast", bc.profile_dt_fast);
      bc.profile_sigma_n = Bool(b, sec, "profile_sigma_n", bc.profile_sigma_n);
      MFEM_VERIFY(bc.rupture_V > 0.0 && bc.profile_dt_slow > 0.0 && bc.profile_dt_fast > 0.0,
                  "[" << sec << "] rupture_V, profile_dt_slow, profile_dt_fast must be > 0");
      if (b.contains("volume_station"))
      {
         MFEM_VERIFY(b.at("volume_station").is_array(),
                     "[[" << sec << ".volume_station]] must be an array of tables");
         for (const toml::value &st : b.at("volume_station").as_array())
         {
            const std::string ssec = sec + ".volume_station";
            OnlyKeys(st, ssec, {"name", "x", "toward"});
            StationSpec sp;
            sp.name = Str(st, ssec, "name", "", true);
            sp.x = Vec3(c.deck_vectors, st, ssec, "x", sp.x, true);
            sp.toward = Vec3(c.deck_vectors, st, ssec, "toward", sp.toward);
            if (st.contains("toward"))
            {
               const std::array<real_t, 3> &w = sp.toward;
               MFEM_VERIFY(w[0] * w[0] + w[1] * w[1] + w[2] * w[2] > 0.0,
                           "[[" << ssec << "]] " << sp.name << ": toward must not be zero");
            }
            bc.volume_stations.push_back(sp);
         }
      }
      if (!bc.volume_stations.empty())
      {
         MFEM_VERIFY(b.contains("volume_axes") && b.at("volume_axes").is_array() &&
                     (b.at("volume_axes").as_array().size() == 3 ||
                      b.at("volume_axes").as_array().size() == 2),
                     "[" << sec << "].volume_axes (3 unit vectors; 2 on a 2-D mesh) is "
                     "required with volume stations");
         const auto &ax = b.at("volume_axes").as_array();
         const int n = static_cast<int>(ax.size());
         bc.volume_dim = n;
         for (int i = 0; i < n; i++)
         {
            MFEM_VERIFY(ax[i].is_array() && static_cast<int>(ax[i].as_array().size()) == n,
                        "[" << sec << "].volume_axes[" << i << "] must be " << n << " numbers");
            for (int d = 0; d < n; d++)
            {
               const toml::value &e = ax[i].as_array()[d];
               MFEM_VERIFY(e.is_floating() || e.is_integer(),
                           "[" << sec << "].volume_axes must hold numbers");
               bc.volume_axes[i][d] = e.is_floating() ? static_cast<real_t>(e.as_floating())
                                                      : static_cast<real_t>(e.as_integer());
            }
         }
         // n n-vectors: three on a 3-D mesh (BP5), two on a 2-D mesh (BP3)
         c.deck_vectors.push_back({"[" + sec + "].volume_axes", n});
         for (int i = 0; i < n; i++)
         {
            for (int j = 0; j < n; j++)
            {
               const real_t d = bc.volume_axes[i][0] * bc.volume_axes[j][0] +
                                bc.volume_axes[i][1] * bc.volume_axes[j][1] +
                                bc.volume_axes[i][2] * bc.volume_axes[j][2];
               MFEM_VERIFY(std::abs(d - (i == j ? 1.0 : 0.0)) < 1e-12,
                           "[" << sec << "].volume_axes must be orthonormal");
            }
         }
      }
      else
      {
         MFEM_VERIFY(!b.contains("volume_axes"), "[" << sec << "].volume_axes without "
                     "any [[" << sec << ".volume_station]]");
      }
      if (b.contains("profile"))
      {
         MFEM_VERIFY(b.at("profile").is_array(),
                     "[[" << sec << ".profile]] must be an array of tables");
         for (const toml::value &pt : b.at("profile").as_array())
         {
            const std::string psec = sec + ".profile";
            OnlyKeys(pt, psec, {"name", "from", "to", "points", "coordinate"});
            ProfileSpec ps;
            ps.name = Str(pt, psec, "name", "", true);
            for (int k = 0; k < 2; k++)
            {
               const std::string key = k == 0 ? "from" : "to";
               MFEM_VERIFY(pt.contains(key) && pt.at(key).is_array() &&
                           pt.at(key).as_array().size() == 2,
                           "[" << psec << "]." << key << " must be [x2, x3]");
               std::array<real_t, 2> &dst = k == 0 ? ps.from : ps.to;
               for (int i = 0; i < 2; i++)
               {
                  const toml::value &e = pt.at(key).as_array()[i];
                  MFEM_VERIFY(e.is_floating() || e.is_integer(),
                              "[" << psec << "]." << key << " must hold numbers");
                  dst[i] = e.is_floating() ? static_cast<real_t>(e.as_floating())
                                           : static_cast<real_t>(e.as_integer());
               }
            }
            ps.points = Int(pt, psec, "points", 0);
            MFEM_VERIFY(ps.points >= 2, "[" << psec << "].points must be >= 2");
            const std::string coord = Str(pt, psec, "coordinate", "", true);
            MFEM_VERIFY(coord == "x2" || coord == "x3",
                        "[" << psec << "].coordinate must be \"x2\" or \"x3\"");
            ps.coordinate = coord == "x2" ? 0 : 1;
            for (const ProfileSpec &o : bc.profiles)
            {
               MFEM_VERIFY(o.name != ps.name, "[" << psec << "]: name '" << ps.name
                           << "' given twice");
            }
            bc.profiles.push_back(ps);
         }
      }
   }

   if (cy.contains("lts"))
   {
      const std::string sec = "cycle.lts";
      const toml::value &l = cy.at("lts");
      OnlyKeys(l, sec, {"mode", "cluster_cap", "fault_buffer", "fault_weight", "static_split",
                         "same_step"});
      LtsConfig &lc = c.lts;
      lc.mode = Str(l, sec, "mode", lc.mode);
      lc.cluster_cap = Int(l, sec, "cluster_cap", lc.cluster_cap);
      lc.fault_buffer = Int(l, sec, "fault_buffer", lc.fault_buffer);
      lc.fault_weight = Real(l, sec, "fault_weight", lc.fault_weight);
      lc.static_split = Bool(l, sec, "static_split", lc.static_split);
      lc.same_step = Bool(l, sec, "same_step", lc.same_step);
      MFEM_VERIFY(lc.mode == "off" || lc.mode == "rate2",
                  "[" << sec << "].mode must be \"off\" or \"rate2\"");
      MFEM_VERIFY(lc.cluster_cap >= 1 && lc.fault_buffer >= 0 && lc.fault_weight >= 0.0,
                  "[" << sec << "] needs cluster_cap >= 1, fault_buffer >= 0, "
                  "fault_weight >= 0");
   }

   if (cy.contains("absorbing"))
   {
      const std::string sec = "cycle.absorbing";
      const toml::value &ab = cy.at("absorbing");
      OnlyKeys(ab, sec, {"faces", "free_surface_min_up"});
      AbsorbingConfig &ac = c.absorbing;
      ac.faces = Str(ab, sec, "faces", ac.faces);
      ac.free_surface_min_up = Real(ab, sec, "free_surface_min_up", ac.free_surface_min_up);
      MFEM_VERIFY(ac.faces == "off" || ac.faces == "bottom" || ac.faces == "outer"
                  || ac.faces == "all", "[" << sec << "].faces must be \"off\", \"bottom\", "
                  "\"outer\" or \"all\"; got \"" << ac.faces << "\"");
      MFEM_VERIFY(ac.free_surface_min_up > -1.0 && ac.free_surface_min_up <= 1.0,
                  "[" << sec << "].free_surface_min_up must be in (-1, 1]");
      MFEM_VERIFY(ac.FreeSurface() || !ab.contains("free_surface_min_up"),
                  "[" << sec << "] faces = \"all\" keeps no free surface; remove "
                  "free_surface_min_up");
   }

   // ---- the dynamic regime's numerics (shared sections, Nitsche keys) ----
   {
      DynamicConfig &d = c.dyn;
      d.cfl = s.numerics.cfl;
      MFEM_VERIFY(d.cfl > 0.0 && d.cfl <= 1.0,
                  "[numerics].cfl (fraction of C(p)) must be in (0, 1]; got " << d.cfl);
      MFEM_VERIFY(s.mesh.order >= 1 && s.mesh.order <= 4,
                  "[mesh].order must be in 1..4 (the measured C(p) of the explicit step)");
      if (root.contains("numerics"))
      {
         const std::string sec = "numerics";
         const toml::value &n = root.at("numerics");
         MFEM_VERIFY(!n.contains("penalty_factor"), "[numerics].penalty_factor: the cycle "
                     "takes the penalty from [cycle].penalty_factor, one value for both regimes");
         OnlyKeys(n, sec, {"cfl", "kv_eta", "kv_scale", "kv_length", "kv_layer_width"});
         d.kv_eta = Real(n, sec, "kv_eta", d.kv_eta);
         d.kv_scale = Str(n, sec, "kv_scale", d.kv_scale);
         d.kv_length = Str(n, sec, "kv_length", d.kv_length);
         if (n.contains("kv_layer_width"))
         {
            d.kv_layer_width = Real(n, sec, "kv_layer_width", 0.0);
            MFEM_VERIFY(d.kv_layer_width > 0.0, "[numerics].kv_layer_width must be > 0 m");
         }
      }
      MFEM_VERIFY(d.kv_eta >= 0.0, "[numerics].kv_eta must be >= 0");
      MFEM_VERIFY(d.kv_scale == "node" || d.kv_scale == "dt",
                  "[numerics].kv_scale = \"" << d.kv_scale << "\"; use \"node\" or \"dt\"");
      MFEM_VERIFY(d.kv_length == "inscribed" || d.kv_length == "edge",
                  "[numerics].kv_length = \"" << d.kv_length
                  << "\"; use \"inscribed\" or \"edge\"");

      if (root.contains("friction") && root.at("friction").contains("prakash_clifton"))
      {
         const std::string sec = "friction.prakash_clifton";
         const toml::value &p = root.at("friction").at("prakash_clifton");
         OnlyKeys(p, sec, {"v_star", "length"});
         d.pc = true;
         MFEM_VERIFY(!c.Relaxation(), "[cycle.relaxation] with [" << sec << "]: the "
                     "relaxation is not combined with Prakash-Clifton (relaxation design "
                     "rev 0)");
         MFEM_VERIFY(!c.opening.On(), "[cycle.opening] with [" << sec << "]: fault "
                     "opening is not combined with Prakash-Clifton (its sigma* would "
                     "lag the open set)");
         d.pc_v_star = Real(p, sec, "v_star", 0.0, true);
         d.pc_length = Real(p, sec, "length", 0.0, true);
         MFEM_VERIFY(d.pc_v_star > 0.0 && d.pc_length > 0.0, "[" << sec << "] v_star = "
                     << d.pc_v_star << ", length = " << d.pc_length << "; both must be > 0");
      }

      d.ref_normal = s.fault_geometry.ref_normal;   // normalized by the shared loader
      d.up = s.fault_geometry.up;
      if (root.contains("fault_geometry"))
      {
         const std::string sec = "fault_geometry";
         const toml::value &g = root.at("fault_geometry");
         OnlyKeys(g, sec, {"ref_normal", "up", "kind", "orientation", "pin_by", "tangent",
                           "junction_policy", "pin_min_margin", "vertex_normals",
                           "vertex_normal_max_turn_deg"});
         const std::string orient = Str(g, sec, "orientation", "propagated");
         const std::string pin_by = Str(g, sec, "pin_by", "reference");
         const std::string tangent = Str(g, sec, "tangent", "pointwise");
         const std::string junction = Str(g, sec, "junction_policy", "refuse");
         MFEM_VERIFY(orient == "propagated" && pin_by == "reference" &&
                     tangent == "pointwise" && junction == "refuse",
                     "[fault_geometry] orientation, pin_by, tangent, junction_policy: only "
                     "\"propagated\", \"reference\", \"pointwise\", \"refuse\" are implemented");
         if (g.contains("pin_min_margin"))
         {
            d.pin_min_margin = Real(g, sec, "pin_min_margin", 0.0);
            MFEM_VERIFY(d.pin_min_margin > 0.0, "[fault_geometry].pin_min_margin must be > 0");
         }
         // vertex-normal plan rev1 (Chunhui Zhao, 2026-11-01); the QD and
         // dynamic operators read the vertex normals from phase P3
         const std::string vn = Str(g, sec, "vertex_normals", "face");
         MFEM_VERIFY(vn == "face" || vn == "averaged", "[fault_geometry] vertex_normals = \""
                     << vn << "\": \"face\" or \"averaged\"");
         d.averaged_vertex_normals = (vn == "averaged");
         d.vertex_normal_max_turn_deg = Real(g, sec, "vertex_normal_max_turn_deg",
                                             d.vertex_normal_max_turn_deg);
         MFEM_VERIFY(d.vertex_normal_max_turn_deg > 0.0,
                     "[fault_geometry].vertex_normal_max_turn_deg must be > 0");
#if defined(MFEM_USE_CUDA) || defined(MFEM_USE_HIP)
         MFEM_VERIFY(!d.averaged_vertex_normals, "[fault_geometry] vertex_normals = "
                     "\"averaged\": not in a GPU build (vertex-normal plan rev1, D3: 2-D CPU "
                     "only)");
#endif
      }
      d.sigma_min = s.stress.pore_pressure.min_sigma_n_pa;
      MFEM_VERIFY(c.sigma_n_floor == 0.0 || d.sigma_min == 0.0,
                  "[cycle].sigma_n_floor_pa with [pore_pressure].min_sigma_n_pa = "
                  << d.sigma_min << ": the floor replaces the dynamic regime's range check "
                  "on min_sigma_n_pa; set min_sigma_n_pa = 0");
   }
   // ---- [cycle.loading] (after [fault_geometry]: m defaults to ref_normal) ----
   if (cy.contains("loading"))
   {
      const std::string sec = "cycle.loading";
      const toml::value &l = cy.at("loading");
      OnlyKeys(l, sec, {"kind", "plane_point", "plane_normal", "slip_dir", "band",
                        "creep_attrs", "creep_min_alignment"});
      LoadingConfig &L = c.loading;
      L.kind = Str(l, sec, "kind", L.kind);
      MFEM_VERIFY(L.kind == "bp5" || L.kind == "plate",
                  "[" << sec << "].kind must be \"bp5\" or \"plate\"; got \"" << L.kind << "\"");
      if (L.kind == "bp5")
      {
         MFEM_VERIFY(!l.contains("plane_point") && !l.contains("plane_normal") &&
                     !l.contains("slip_dir") && !l.contains("band") &&
                     !l.contains("creep_attrs") && !l.contains("creep_min_alignment"),
                     "[" << sec << "] kind = \"bp5\" takes no other key (it is the fault "
                     "plane y = 0, slip along x, band 1 km); use kind = \"plate\"");
      }
      else
      {
         auto dot = [](const std::array<real_t, 3> &u, const std::array<real_t, 3> &v)
         { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; };
         L.plane_point = Vec3(c.deck_vectors, l, sec, "plane_point", L.plane_point, true);
         L.plane_normal = Vec3(c.deck_vectors, l, sec, "plane_normal", c.dyn.ref_normal);
         L.slip_dir = Vec3(c.deck_vectors, l, sec, "slip_dir", L.slip_dir, true);
         L.band = Real(l, sec, "band", 0.0, true);
         MFEM_VERIFY(std::abs(dot(L.plane_normal, L.plane_normal) - 1.0) < 1e-12 &&
                     std::abs(dot(L.slip_dir, L.slip_dir) - 1.0) < 1e-12,
                     "[" << sec << "] plane_normal and slip_dir must be unit vectors");
         MFEM_VERIFY(std::abs(dot(L.plane_normal, L.slip_dir)) < 1e-12,
                     "[" << sec << "] slip_dir must lie in the plane (slip_dir . "
                     "plane_normal = " << dot(L.plane_normal, L.slip_dir) << ")");
         MFEM_VERIFY(L.band >= 0.0, "[" << sec << "].band must be >= 0");
         const real_t mr = dot(L.plane_normal, c.dyn.ref_normal);
         MFEM_VERIFY(std::abs(mr) >= 1e-6, "[" << sec << "] plane_normal . "
                     "[fault_geometry].ref_normal = " << mr << ": the plane normal lies in "
                     "the fault plane, so the side of the prescribed jump is undefined");
         L.band_sign = (mr < 0.0) ? 1.0 : -1.0;
         // P1.6: creep faces off the plane, by attribute
         L.creep_attrs = Ints(l, sec, "creep_attrs", {});
         L.creep_min_alignment = Real(l, sec, "creep_min_alignment", L.creep_min_alignment);
         MFEM_VERIFY(L.CreepFaces() || !l.contains("creep_min_alignment"),
                     "[" << sec << "].creep_min_alignment needs creep_attrs");
         MFEM_VERIFY(L.creep_min_alignment > 0.0 && L.creep_min_alignment < 1.0,
                     "[" << sec << "].creep_min_alignment must be in (0, 1)");
         for (int a : L.creep_attrs)
         {
            MFEM_VERIFY(a >= 1 && a != c.fault_attr && a != 5 && a != 1,
                        "[" << sec << "].creep_attrs: " << a << " is the fault, wall (5) or "
                        "free-surface (1) attribute, or not a boundary attribute");
         }
      }
   }
   if (!c.loading.Plate())
   {
      // The BP5 function's band value +Vp t x is the jump of the side y > 0
      // over the side y < 0, which ComputeSkeletonDirichletSign gives only
      // with the oriented normal along (0, -1, 0).
      const std::array<real_t, 3> &r = c.dyn.ref_normal;
      MFEM_VERIFY(std::abs(r[0]) < 1e-12 && std::abs(r[1] + 1.0) < 1e-12 &&
                  std::abs(r[2]) < 1e-12,
                  "[cycle.loading] kind = \"bp5\" (the default) is the BP5 function of "
                  "the plane y = 0 and needs [fault_geometry].ref_normal = (0, -1, 0); got ("
                  << r[0] << ", " << r[1] << ", " << r[2] << "): use kind = \"plate\"");
   }

   // ---- [cycle.finite_width] (after [fault_geometry]: map view needs up) ----
   if (cy.contains("finite_width"))
   {
      const std::string sec = "cycle.finite_width";
      const toml::value &fw = cy.at("finite_width");
      OnlyKeys(fw, sec, {"W_m", "calibration", "c", "substrate", "damping_ratio"});
      FiniteWidthConfig &F = c.finite_width;
      F.W = Real(fw, sec, "W_m", 0.0, true);
      MFEM_VERIFY(std::isfinite(F.W) && F.W > 0.0, "[" << sec << "].W_m = " << F.W
                  << " must be > 0 m");
      // Buried faults only for now (Chunhui Zhao, 2026-10-30: "we will for 2d in
      // plane, only focus on buried fault for now")
      MFEM_VERIFY(!(fw.contains("calibration") && fw.contains("c")), "[" << sec << "] takes "
                  "calibration (a name) or c (a number), not both");
      const real_t lam = s.material_fallback.lambda, mu = s.material_fallback.mu;
      const real_t nu = lam / (2.0 * (lam + mu));
      if (fw.contains("c"))
      {
         F.c = Real(fw, sec, "c", 0.0, true);
         MFEM_VERIFY(std::isfinite(F.c) && F.c > 0.0, "[" << sec << "].c = " << F.c
                     << " must be > 0");
      }
      else
      {
         F.calibration = Str(fw, sec, "calibration", "wa2020");
         if (F.calibration == "wa2020") { F.c = (1.0 - nu) * M_PI / 2.0; }
         else if (F.calibration == "lehner") { F.c = 4.0 / M_PI; }
         else
         {
            MFEM_ABORT("[" << sec << "].calibration = \"" << F.calibration << "\"; use "
                       "\"wa2020\" (c = (1 - nu) pi / 2, buried) or \"lehner\" (c = 4 / pi, "
                       "buried), or give c");
         }
      }
      F.substrate = Str(fw, sec, "substrate", "", true);
      MFEM_VERIFY(F.substrate == "loading_plane" || F.substrate == "locked_reference",
                  "[" << sec << "].substrate = \"" << F.substrate << "\"; use "
                  "\"loading_plane\" or \"locked_reference\"");
      F.zeta = Real(fw, sec, "damping_ratio", 0.0);
      MFEM_VERIFY(std::isfinite(F.zeta) && F.zeta >= 0.0 && F.zeta <= 1.0, "[" << sec
                  << "].damping_ratio = " << F.zeta << " must be in [0, 1] (0 = off; 1 = "
                  "the cutoff oscillation critically damped)");
      const std::array<real_t, 3> &up = c.dyn.up;
      MFEM_VERIFY(std::abs(up[0]) < 1e-12 && std::abs(up[1]) < 1e-12 &&
                  std::abs(std::abs(up[2]) - 1.0) < 1e-12,
                  "[" << sec << "]: the 2.5D term is for map-view decks ([fault_geometry] up "
                  "= [0, 0, +-1] on a 2-D mesh); up = (" << up[0] << ", " << up[1] << ", "
                  << up[2] << ")");
   }

   // ---- [cycle.pml] (PML design plan rev2, P1) ----
   if (cy.contains("pml"))
   {
      const std::string sec = "cycle.pml";
      const toml::value &pt = cy.at("pml");
      OnlyKeys(pt, sec, {"on", "kind", "wall_attrs", "thickness_km", "power", "R0",
                         "f_alpha_hz", "c_ref", "wall_speed_factor", "partition_weight", "dt_rule"});
      PmlConfig &P = c.pml;
      P.on = Bool(pt, sec, "on", false);
      P.kind = Str(pt, sec, "kind", P.kind);
      MFEM_VERIFY(P.kind == "cfs" || P.kind == "sponge", "[" << sec << "].kind = \""
                  << P.kind << "\" must be \"cfs\" or \"sponge\"");
      P.wall_attrs = Ints(pt, sec, "wall_attrs", {});
      P.thickness = 1.0e3 * Real(pt, sec, "thickness_km", 0.0, P.on);
      P.power = Int(pt, sec, "power", P.power);
      P.R0 = Real(pt, sec, "R0", P.R0);
      P.f_alpha = Real(pt, sec, "f_alpha_hz", 0.0, P.on && P.kind == "cfs");
      P.partition_weight = Real(pt, sec, "partition_weight", 0.0);
      P.dt_rule = Str(pt, sec, "dt_rule", P.dt_rule);
      MFEM_VERIFY(P.dt_rule == "kappa_max" || P.dt_rule == "element", "[" << sec
                  << "].dt_rule must be \"kappa_max\" or \"element\"");
      MFEM_VERIFY(P.partition_weight >= 0.0 && P.partition_weight <= 100.0, "[" << sec
                  << "].partition_weight = " << P.partition_weight << " must be in [0, 100] "
                  "(0 = the default cut; the extra cost of a band element, in elements)");
      const real_t lam = s.material_fallback.lambda, mu = s.material_fallback.mu;
      const real_t rho = s.material_fallback.rho;
      P.c_ref = Real(pt, sec, "c_ref", std::sqrt((lam + 2.0 * mu) / rho));
      if (pt.contains("wall_speed_factor") && pt.at("wall_speed_factor").is_string())
      {
         MFEM_VERIFY(Str(pt, sec, "wall_speed_factor", "") == "auto", "[" << sec
                     << "].wall_speed_factor must be \"auto\" or a number >= 1");
         P.wall_speed_factor = 0.0;
      }
      else if (pt.contains("wall_speed_factor"))
      {
         P.wall_speed_factor = Real(pt, sec, "wall_speed_factor", 1.0);
         MFEM_VERIFY(P.wall_speed_factor >= 1.0, "[" << sec << "].wall_speed_factor = "
                     << P.wall_speed_factor << " must be >= 1 (or \"auto\")");
      }
      if (P.on)
      {
         MFEM_VERIFY(!P.wall_attrs.empty(), "[" << sec << "].wall_attrs is required");
         MFEM_VERIFY(P.thickness > 0.0 && std::isfinite(P.thickness), "[" << sec
                     << "].thickness_km must be > 0");
         MFEM_VERIFY(P.power >= 1, "[" << sec << "].power must be >= 1");
         MFEM_VERIFY(P.R0 > 0.0 && P.R0 < 1.0, "[" << sec << "].R0 must be in (0, 1)");
         MFEM_VERIFY(P.kind == "sponge" || (P.f_alpha > 0.0 && std::isfinite(P.f_alpha)),
                     "[" << sec << "].f_alpha_hz must be > 0 (CFS-PML, decision D1)");
         MFEM_VERIFY(P.kind == "cfs" || (!pt.contains("f_alpha_hz") &&
                     !pt.contains("wall_speed_factor")), "[" << sec << "] kind = "
                     "\"sponge\": f_alpha_hz and wall_speed_factor do not apply (no stretch)");
         if (P.kind == "sponge")
         {
            MFEM_VERIFY(c.switching, "[" << sec << "] kind = \"sponge\" acts in the "
                        "dynamic phase only; it needs [cycle].switching = true");
            P.wall_speed_factor = 1.0;
         }
         MFEM_VERIFY(P.c_ref > 0.0, "[" << sec << "].c_ref must be > 0 m/s");
         MFEM_VERIFY(!c.absorbing.On(), "[" << sec << "] with [cycle.absorbing] faces = \""
                     << c.absorbing.faces << "\": the PML keeps the walls Dirichlet; use "
                     "faces = \"off\"");
         // with [cycle.lts] (LTS with PML design rev1, piece P-b): the CFS
         // band in one cluster, each element at its own step
         MFEM_VERIFY(!c.lts.On() || (P.Cfs() && P.dt_rule == "element"), "[" << sec
                     << "] with [cycle.lts] needs kind = \"cfs\" and dt_rule = "
                     "\"element\" (the clusters use each element's own step)");
         // with [cycle.finite_width] (2.5D with the PML, piece F-a): the CFS
         // band stretches the 2.5D term.  With substrate = "loading_plane"
         // the walls follow the substrate, so the wall speed factor is 1
         // ("auto" gives 1); with "locked_reference" the walls load the
         // faults as in plane strain and the factor is free
         MFEM_VERIFY(!c.finite_width.On() || P.Cfs(), "[" << sec << "] with "
                     "[cycle.finite_width] needs kind = \"cfs\"");
         MFEM_VERIFY(!c.finite_width.On() || c.finite_width.substrate != "loading_plane" ||
                     P.AutoWallSpeed() || P.wall_speed_factor == 1.0,
                     "[" << sec << "].wall_speed_factor = " << P.wall_speed_factor
                     << " with [cycle.finite_width] substrate = \"loading_plane\": the "
                     "walls move with the substrate (use 1 or \"auto\")");
         MFEM_VERIFY(P.wall_speed_factor == 1.0 || c.loading.Plate(), "[" << sec
                     << "].wall_speed_factor needs [cycle.loading] kind = \"plate\"");
      }
   }

   // ---- [cycle.quench] (quench plan rev1, Q1) ----
   if (cy.contains("quench"))
   {
      const std::string sec = "cycle.quench";
      const toml::value &qt = cy.at("quench");
      OnlyKeys(qt, sec, {"on", "d_per_s", "V_q"});
      QuenchConfig &Q = c.quench;
      Q.on = Bool(qt, sec, "on", false);
      if (qt.contains("d_per_s") && qt.at("d_per_s").is_string())
      {
         MFEM_VERIFY(Str(qt, sec, "d_per_s", "") == "auto", "[" << sec
                     << "].d_per_s must be \"auto\" or a number > 0");
         Q.d = 0.0;
      }
      else if (qt.contains("d_per_s"))
      {
         Q.d = Real(qt, sec, "d_per_s", 0.0);
         MFEM_VERIFY(Q.d > 0.0 && std::isfinite(Q.d), "[" << sec << "].d_per_s = " << Q.d
                     << " must be > 0 (or \"auto\")");
      }
      Q.V_q = Real(qt, sec, "V_q", 0.0);
      if (Q.on)
      {
         MFEM_VERIFY(c.switching, "[" << sec << "] acts in the dynamic phase's dwell; it "
                     "needs [cycle].switching = true");
         if (Q.V_q == 0.0) { Q.V_q = c.switch_cfg.V_off; }
         MFEM_VERIFY(Q.V_q > 0.0 && std::isfinite(Q.V_q) && Q.V_q <= c.switch_cfg.V_on,
                     "[" << sec << "].V_q = " << Q.V_q << " m/s must be in (0, V_on = "
                     << c.switch_cfg.V_on << " m/s] (0 or absent = V_off)");
      }
   }

   if (c.opening.On())
   {
      // fault opening design rev 1.1, decision D6
      MFEM_VERIFY(c.qd.green.enabled, "[cycle.opening] needs [cycle.qd.green]: the QD "
                  "open-set solve works on the Green's function (decision D6); the "
                  "direct-solve path refuses the deck");
   }
   if (c.opening.Contact())
   {
      // fault opening plan rev 1 (version B), Section 5 and D-B6
      MFEM_VERIFY(c.qd.green.compress == 0.0, "[cycle.opening] mode = \"contact\" with "
                  "[cycle.qd.green].compress: the H-matrix path carries no opening "
                  "columns; use the dense G");
      MFEM_VERIFY(c.qd.green.check_every == 0, "[cycle.opening] mode = \"contact\" with "
                  "[cycle.qd.green].check_every: the solve-path check does not carry "
                  "the open set's gap; set check_every = 0");
      MFEM_VERIFY(!c.opening.floor_taper || c.sigma_n_floor > 0.0, "[cycle.opening] "
                  "floor_taper needs [cycle].sigma_n_floor_pa > 0 (the taper caps the "
                  "floor arm, plan eq. 6.2); give a floor or set floor_taper = false");
   }

   if (c.lts.On())
   {
      // [fault_geometry] vertex_normals = "averaged" runs under rate2 (LTS
      // with PML design rev1, piece P-d): the per-DOF frames are an input of
      // the fault closure, and every fault tet sits in the fault cluster
      // (make test-lts-avg-normals).
      // The Nitsche driver's --lts rate2 conditions (nitsche_lts_run.hpp)
      MFEM_VERIFY(c.dyn.cfl <= 0.6, "[cycle.lts] mode = \"rate2\" needs [numerics].cfl "
                  "<= 0.6 (the rate-2 clusters' stability margin); got " << c.dyn.cfl);
      MFEM_VERIFY(c.dyn.kv_scale == "node", "[cycle.lts] mode = \"rate2\" needs "
                  "[numerics].kv_scale = \"node\" (a dt-scaled KV would differ per cluster)");
      MFEM_VERIFY(!c.absorbing.On(), "[cycle.lts] mode = \"rate2\" and [cycle.absorbing] "
                  "faces = \"" << c.absorbing.faces << "\": the LTS run assembles its own "
                  "load (it would not see the frozen wall load, hook H3) and is not tested on "
                  "the dynamic regime's mesh copy; use global stepping");
   }
   return c;
#endif
}

} // namespace cycle
} // namespace seas
} // namespace mfem

#endif // MFEM_SEAS_CYCLE_CYCLE_CONFIG_HPP
