// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// tests/cycle/test_bp5_okada_static.cpp — the static Okada check of the BP5
// dip stress near the free surface (plan rev 2,
// /mnt/project-files/scec-database/bp5-dip-okada/bp5-dip-okada-plan-rev2.pdf).
//
// One static solve on a production BP5 deck's mesh, material, order and QD
// solver, with a known smooth strike-slip patch that breaks the surface,
// against Okada's (1992) half-space solution summed over the same patch.
//
// Slip (Okada's b, hanging wall minus foot wall; BP5's vertical fault y = 0,
// hanging wall y < 0 because Okada's foot-wall normal (0, sin, -cos) is +y):
//   b = (S(x, z), 0, 0),  S = S0 T(|x|; 24, 36 km) T(-z; 12, 18 km),
//   T(r; a, c) = 1 for r <= a, cos^2(pi/2 (r - a)/(c - a)) for a < r < c,
//   0 for r >= c (C^1).
// The operator's slip per fault DOF is side (b . t1, b . t2), side = sign(n .
// (0, 1, 0)) (as test_okada_dislocation on branch 2d-inplane: S = b when n
// points into the foot wall); check C0 below measures the resulting
// displacement jump instead of trusting this.
//
// Two operators on the same mesh (their difference is reported as the
// truncation):
//   P  the deck's operator, as cycle/qd_phase.hpp builds it (legacy ctor,
//      BCMode::FarField: Dirichlet {5} = walls and creep plane, natural {1},
//      fault 3, the deck's penalty_factor), at t = 0 (zero Dirichlet data).
//   K  the same with Okada's displacement as the Dirichlet data (the
//      BoundaryConfig ctor): no truncation error, so K against Okada is the
//      discretisation's error alone, and P - K is the truncation's.
//      (Plan rev 2 bounded the truncation by mu max|u_b| / d; K measures it.)
//      The Dirichlet data uses 1 km tiles: the nearest Dirichlet face (the
//      creep plane at |x| = 50 km or 40 km deep) is at least 14 km from the
//      patch, where the tile size changes Okada's field by O((h / r)^2).
// The traction is ComputeTractionDiagnostics' total (what the QD friction
// sees), its stress part {sigma} n and its penalty part, in (t1, t2) =
// (dip, strike) of GetFaultDOFBasis, compared with Okada's sigma n projected
// on the same (t1, t2), n from the same basis.
//
// Points (plane coordinates x along strike, depth d = -z): profiles at x =
// 0, 16, 30 km, d = 0 and 0.25 + 0.5 j km (j = 0..39); rows at d = 0, 0.25,
// 0.75, 1.25, 2.75, 5.25, 10.25 km, x = -40..40 km every 1 km except the
// profiles' x (669 distinct points).  Ours: the
// station interpolation of the SCEC station files (LocateOnFaces,
// StationOwners).  Okada's: the sum of DC3D over tiles of side h with
// centres x = k h, z = -(j + 1/2) h, each with the slip at its centre,
// evaluated 1 m off the plane on both sides and averaged.  h = 500/3 m and
// 500/9 m: every point is a tile centre on both grids (plan M1).
//
// Checks (the run stops with exit 3 when one fails, before any comparison):
//   C0  the displacement jump u(y < 0) - u(y > 0) of P at the nodes of the
//       local interior fault faces with 5 <= d <= 15 km and |x| <= 20 km:
//       mean of its x component / S = 1 +- 0.1, and |y, z components| <=
//       0.05 S0 (the slip convention, measured)
//   G   the reference: from h = 500/3 m to 500/9 m the dip and the strike
//       traction each change by less than 1 % of their largest value
// Reported (the plan's outcome thresholds are read off these, not tested):
//   e_near   RMS dip error at points with d <= 2.75 km / max |Okada dip|
//   e_deep   the same at 5.25 <= d <= 15 km
//   e_strike RMS strike error at 5.25 <= d <= 15 km / max |Okada strike|
//   for K and P, total and stress part; the truncation max|P - K| of each
//   component / max |Okada| of that component.
//
// Usage (from miniapps/seas):
//   mpirun -np N ./seas_test_bp5_okada_static --deck config/fd_cycle/<deck>.toml
//       [--order P] [--solver deck|mumps|mumps_blr|cg_amg] [--out PREFIX]
// --order 0 (default) keeps the deck's order; --solver deck keeps the
// deck's [cycle.qd] solver.  cg_amg is for hosts without MUMPS (smoke runs).
// Writes PREFIX_points.csv (rank 0).
//
// Scope (Chunhui Zhao, 2026-11-30).

#include "mfem.hpp"
#include "../../cycle/scaled_mesh.hpp"
#include "../../cycle/cycle_config.hpp"
#include "../../cycle/fd_cycle_output.hpp"
#include "../../config/bp5_params.hpp"
#include "../../constitutive/linear_elastic.hpp"
#include "../../domain/elasticity_operator.hpp"
#include "../../domain/boundary_config.hpp"
#include "../../domain/domain_config.hpp"
#include "okada92.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using namespace mfem;
using namespace mfem::seas;

namespace
{

using Op = ElasticityDomainOperator<ParMesh>;

// ------------------------------------------------------------ the patch
const real_t kS0 = 1.0;                       // [m]
const real_t kX1 = 24.0, kX2 = 36.0;          // along strike [km]
const real_t kD1 = 12.0, kD2 = 18.0;          // depth [km]
const real_t kDelta = 1e-3;                   // off-plane distance [km]

real_t Taper(real_t r, real_t a, real_t c)
{
   if (r <= a) { return 1.0; }
   if (r >= c) { return 0.0; }
   const real_t s = std::cos(0.5 * M_PI * (r - a) / (c - a));
   return s * s;
}

/// S at (x, depth) in km.
real_t SlipAt(real_t x, real_t d) { return kS0 * Taper(std::abs(x), kX1, kX2) * Taper(d, kD1, kD2); }

// ------------------------------------------------------------ Okada
struct Material { real_t lambda, mu, alpha; };

/// Displacement [m] and gradient [1/m] at (x, y, z) km of the tiled patch,
/// tile side h km, centres x = k h, z = -(j + 1/2) h.
void OkadaTiles(const Material &m, real_t h, real_t x, real_t y, real_t z,
                real_t u[3], real_t G[3][3])
{
   for (int i = 0; i < 3; i++) { u[i] = 0.0; for (int j = 0; j < 3; j++) { G[i][j] = 0.0; } }
   const int kmax = static_cast<int>(std::ceil(kX2 / h));
   const int jmax = static_cast<int>(std::ceil(kD2 / h));
   const real_t zo = std::min(z, 0.0);
   for (int k = -kmax; k <= kmax; k++)
   {
      const real_t xc = k * h;
      for (int j = 0; j <= jmax; j++)
      {
         const real_t dc = (j + 0.5) * h;
         const real_t s = SlipAt(xc, dc);
         if (s == 0.0) { continue; }
         const okada92::Result r = okada92::DC3D(m.alpha, x - xc, y, zo, dc, 90.0,
                                                 -0.5 * h, 0.5 * h, -0.5 * h, 0.5 * h,
                                                 s, 0.0, 0.0);
         for (int a = 0; a < 3; a++)
         {
            u[a] += r.u[a];
            for (int b = 0; b < 3; b++) { G[a][b] += r.du[b][a] * 1e-3; }   // per km -> per m
         }
      }
   }
}

void StressOf(const Material &m, const real_t G[3][3], real_t S[3][3])
{
   const real_t tr = G[0][0] + G[1][1] + G[2][2];
   for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) { S[i][j] = m.mu * (G[i][j] + G[j][i]) + (i == j ? m.lambda * tr : 0.0); }
}

/// Okada's stress at (x, 0, -d) km: the mean of y = +-kDelta.
void OkadaStressOnPlane(const Material &m, real_t h, real_t x, real_t d, real_t S[3][3])
{
   real_t u[3], G[3][3], Sp[3][3], Sm[3][3];
   OkadaTiles(m, h, x, kDelta, -d, u, G);
   StressOf(m, G, Sp);
   OkadaTiles(m, h, x, -kDelta, -d, u, G);
   StressOf(m, G, Sm);
   for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { S[i][j] = 0.5 * (Sp[i][j] + Sm[i][j]); }
}

// ------------------------------------------------------------ points
struct PlanePoint { real_t x, d; int set; };   // set 0: profile, 1: row

std::vector<PlanePoint> MakePoints()
{
   std::vector<PlanePoint> p;
   for (real_t x : {0.0, 16.0, 30.0})
   {
      p.push_back({x, 0.0, 0});
      for (int j = 0; j < 40; j++) { p.push_back({x, 0.25 + 0.5 * j, 0}); }
   }
   // Rows skip x = 0, 16, 30 km, which the profiles hold already (669
   // distinct points; the RMS counts each once).
   for (real_t d : {0.0, 0.25, 0.75, 1.25, 2.75, 5.25, 10.25})
      for (int k = -40; k <= 40; k++)
      {
         if (k == 0 || k == 16 || k == 30) { continue; }
         p.push_back({static_cast<real_t>(k), d, 1});
      }
   return p;
}

// ------------------------------------------------------------ helpers
real_t RSum(real_t v, MPI_Comm c) { MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_DOUBLE, MPI_SUM, c); return v; }
real_t RMax(real_t v, MPI_Comm c) { MPI_Allreduce(MPI_IN_PLACE, &v, 1, MPI_DOUBLE, MPI_MAX, c); return v; }

/// Owned copies of a local per-DOF field with `nc` components.
Vector Owned(const Op &op, const Vector &local, int nc)
{
   Vector o;
   op.RestrictToOwnedFault(local, o, nc);
   return o;
}

/// The operator's slip (local fault DOFs, (t1, t2) pairs) for b = (S, 0, 0).
Vector MakeSlip(const Op &op, const Vector &xyz, const DenseMatrix &basis)
{
   const int nd = op.GetNumFaultDOFs();
   Vector slip(2 * nd);
   for (int k = 0; k < nd; k++)
   {
      const real_t s = SlipAt(xyz(3 * k) * 1e-3, -xyz(3 * k + 2) * 1e-3);
      const real_t side = (basis(1, k) > 0.0) ? 1.0 : -1.0;   // n . (0, 1, 0)
      slip(2 * k) = side * s * basis(3, k);       // b . t1
      slip(2 * k + 1) = side * s * basis(6, k);   // b . t2
   }
   return slip;
}

/// One operator's traction pieces at the points: rows of 7 values per point
/// (total t1, t2; stress t1, t2; penalty t1, t2; normal), and the frame
/// (n, t1, t2) at each point.  Collective; every rank gets every point.
struct Eval
{
   std::vector<real_t> v;      // 7 per point
   std::vector<real_t> frame;  // 9 per point
   std::vector<int> exact;     // 1: face interpolation, 0: nearest DOF
};

Eval Evaluate(Op &op, ParGridFunction &u, const Vector &slip,
              const std::vector<PlanePoint> &pts, MPI_Comm comm)
{
   Vector trac, ts, tc, jres, sn, sns, snc;
   op.ComputeTractionDiagnostics(u, slip, trac, ts, tc, jres, &sn, &sns, &snc);
   Vector xyz;
   op.GetFaultDOFCoords3D(xyz);
   DenseMatrix B;
   op.GetFaultDOFBasis(B);
   const int nd = op.GetNumFaultDOFs();
   Vector Bv(9 * nd);
   for (int k = 0; k < nd; k++) for (int r = 0; r < 9; r++) { Bv(9 * k + r) = B(r, k); }

   const Vector o_tr = Owned(op, trac, 2), o_ts = Owned(op, ts, 2), o_tc = Owned(op, tc, 2);
   const Vector o_sn = Owned(op, sn, 1), o_xyz = Owned(op, xyz, 3), o_B = Owned(op, Bv, 9);
   const int N = o_sn.Size();
   Vector x2(N), x3(N);
   for (int i = 0; i < N; i++) { x2(i) = o_xyz(3 * i); x3(i) = -o_xyz(3 * i + 2); }
   std::vector<std::array<real_t, 2>> pp;
   for (const PlanePoint &p : pts) { pp.push_back({p.x * 1e3, p.d * 1e3}); }
   const std::vector<cycle::StationLocation> locs =
      cycle::LocateOnFaces(x2, x3, op.GetNbfPerFace(), pp);
   std::vector<real_t> gmin;
   const std::vector<int> owner = cycle::StationOwners(locs, comm, gmin);
   int rank = 0;
   MPI_Comm_rank(comm, &rank);

   const int np = static_cast<int>(pts.size());
   Eval e;
   e.v.assign(7 * np, 0.0);
   e.frame.assign(9 * np, 0.0);
   std::vector<int> ex(np, 0);
   for (int i = 0; i < np; i++)
   {
      if (owner[i] != rank) { continue; }
      const cycle::StationLocation &L = locs[i];
      auto E = [&](const Vector &f, int nc, int c)
      {
         if (!L.exact) { return f(nc * L.nearest + c); }
         real_t s = 0.0;
         for (int k = 0; k < L.weights.Size(); k++) { s += L.weights(k) * f(nc * (L.start + k) + c); }
         return s;
      };
      const real_t vals[7] = {E(o_tr, 2, 0), E(o_tr, 2, 1), E(o_ts, 2, 0), E(o_ts, 2, 1),
                              E(o_tc, 2, 0), E(o_tc, 2, 1), E(o_sn, 1, 0)};
      for (int c = 0; c < 7; c++) { e.v[7 * i + c] = vals[c]; }
      const int k0 = L.exact ? L.start : L.nearest;
      for (int r = 0; r < 9; r++) { e.frame[9 * i + r] = o_B(9 * k0 + r); }
      ex[i] = L.exact ? 1 : 0;
   }
   MPI_Allreduce(MPI_IN_PLACE, e.v.data(), 7 * np, MPI_DOUBLE, MPI_SUM, comm);
   MPI_Allreduce(MPI_IN_PLACE, e.frame.data(), 9 * np, MPI_DOUBLE, MPI_SUM, comm);
   e.exact.assign(np, 0);
   MPI_Allreduce(ex.data(), e.exact.data(), np, MPI_INT, MPI_SUM, comm);
   return e;
}

/// C0: the displacement jump u(y < 0) - u(y > 0) at the nodes of the local
/// interior fault faces in the deep middle of the patch.
bool CheckJump(Op &op, ParMesh &pm, ParGridFunction &u, const Vector &slip,
               MPI_Comm comm, int rank)
{
   // The operator's own view first: [u] - S in (t1, t2) at the same nodes
   // (diagnostic only; the check below is on the global displacement).
   {
      Vector tr, ts, tc, jres;
      op.ComputeTractionDiagnostics(u, slip, tr, ts, tc, jres);
      Vector xyz;
      op.GetFaultDOFCoords3D(xyz);
      real_t mj = 0.0, ms = 0.0;
      for (int k = 0; k < op.GetNumFaultDOFs(); k++)
      {
         const real_t x = xyz(3 * k) * 1e-3, d = -xyz(3 * k + 2) * 1e-3;
         if (d < 5.0 || d > 15.0 || std::abs(x) > 20.0) { continue; }
         mj = std::max({mj, std::abs(jres(2 * k)), std::abs(jres(2 * k + 1))});
         ms = std::max(ms, std::abs(slip(2 * k + 1)));
      }
      mj = RMax(mj, comm);
      ms = RMax(ms, comm);
      if (rank == 0)
      {
         std::cout << "C0 (diagnostic) operator's max |[u] - S| = " << mj
                   << " m, max |S_strike| = " << ms << " m (same nodes)\n";
      }
   }
   const IntegrationRule &nir = op.GetFaceQuadrature()->GetNodalRule();
   const Array<int> &faces = op.GetFaultInteriorFaces();
   real_t sum_ratio = 0.0, cnt = 0.0, max_off = 0.0;
   Vector u1(3), u2(3), X(3), c1(3), c2(3);
   for (int i = 0; i < faces.Size(); i++)
   {
      // The element centres first: GetElementCenter reuses the mesh's
      // element transformations, which the face transformation points to.
      int e1 = -1, e2 = -1;
      pm.GetFaceElements(faces[i], &e1, &e2);
      if (e1 < 0 || e2 < 0) { continue; }
      pm.GetElementCenter(e1, c1);
      pm.GetElementCenter(e2, c2);
      FaceElementTransformations *T = pm.GetInteriorFaceTransformations(faces[i]);
      if (!T || T->Elem1No != e1 || T->Elem2No != e2) { continue; }
      const bool e1_minus = c1(1) < c2(1);   // Elem1 on the y < 0 side
      for (int q = 0; q < nir.GetNPoints(); q++)
      {
         const IntegrationPoint &ip = nir.IntPoint(q);
         T->SetAllIntPoints(&ip);
         T->Transform(ip, X);
         const real_t x = X(0) * 1e-3, d = -X(2) * 1e-3;
         if (d < 5.0 || d > 15.0 || std::abs(x) > 20.0) { continue; }
         u.GetVectorValue(*T->Elem1, T->GetElement1IntPoint(), u1);
         u.GetVectorValue(*T->Elem2, T->GetElement2IntPoint(), u2);
         Vector J(3);
         for (int c = 0; c < 3; c++) { J(c) = e1_minus ? u1(c) - u2(c) : u2(c) - u1(c); }
         const real_t s = SlipAt(x, d);
         sum_ratio += J(0) / s;
         cnt += 1.0;
         max_off = std::max({max_off, std::abs(J(1)), std::abs(J(2))});
      }
   }
   const real_t n = RSum(cnt, comm);
   const real_t mean = n > 0 ? RSum(sum_ratio, comm) / n : 0.0;
   const real_t off = RMax(max_off, comm) / kS0;
   const bool ok = n > 0 && std::abs(mean - 1.0) <= 0.1 && off <= 0.05;
   if (rank == 0)
   {
      std::cout << "C0 jump u(y<0) - u(y>0) at " << n << " nodes (5-15 km deep, |x| <= 20 km): "
                << "mean x / S = " << mean << ", max |y, z| / S0 = " << off
                << (ok ? "  PASS" : "  FAIL (slip convention)") << "\n";
   }
   return ok;
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   MPI_Comm comm = MPI_COMM_WORLD;
   const int rank = Mpi::WorldRank(), nranks = Mpi::WorldSize();

   const char *deck = "config/fd_cycle/bp5_qd_p4_2500m_1800yr.toml";
   int order = 0;
   const char *solver = "deck";
   const char *out = "okada_static";
   OptionsParser args(argc, argv);
   args.AddOption(&deck, "-d", "--deck", "BP5 deck (mesh, material, order, QD solver).");
   args.AddOption(&order, "-o", "--order", "Order (0: the deck's).");
   args.AddOption(&solver, "-s", "--solver", "deck | mumps | mumps_blr | cg_amg.");
   args.AddOption(&out, "-out", "--out", "Output prefix.");
   args.Parse();
   if (!args.Good()) { if (rank == 0) { args.PrintUsage(std::cout); } return 1; }

   const cycle::CycleConfig cfg = cycle::CycleConfig::Load(deck);
   const int p = order > 0 ? order : cfg.shared.mesh.order;
   std::string sv = solver;
   if (sv == "deck") { sv = cfg.qd.solver; }
   SolverType st;
   if (sv == "mumps") { st = SolverType::MUMPS; }
   else if (sv == "mumps_blr") { st = SolverType::MUMPS_BLR; }
   else if (sv == "cg_amg") { st = SolverType::CG_AMG; }
   else { if (rank == 0) { std::cerr << "unknown solver " << sv << "\n"; } return 1; }

   const real_t lambda = cfg.shared.material_fallback.lambda;
   const real_t mu = cfg.shared.material_fallback.mu;
   const Material mat{lambda, mu, (lambda + mu) / (lambda + 2.0 * mu)};
   BP5Params seed;   // Wf, lf as QDPhase (cycle/qd_phase.hpp)

   std::unique_ptr<Mesh> smesh = cycle::LoadScaledMesh(cfg.shared.mesh.path, cfg.mesh_scale);
   ParMesh pm(comm, *smesh);
   smesh.reset();
   if (rank == 0)
   {
      std::cout << "deck " << deck << "\nmesh " << cfg.shared.mesh.path << ", p = " << p
                << ", solver " << sv << ", penalty_factor " << cfg.penalty_factor
                << ", ranks " << nranks << "\npatch S0 = " << kS0 << " m, |x| <= " << kX1
                << " (taper to " << kX2 << ") km, depth <= " << kD1 << " (taper to " << kD2
                << ") km\n";
   }

   // ---- P: the deck's operator (cycle/qd_phase.hpp's constructor) ----
   // In a scope of its own, so its factorisation is freed before K's.
   const std::vector<PlanePoint> pts = MakePoints();
   const int np = static_cast<int>(pts.size());
   Vector slip;
   Eval eP;
   {
      Op opP(pm, p, lambda, mu, cfg.plate_rate, seed.Wf, seed.lf, DGMethod::IP, st,
             BCMode::FarField, BasisType::GaussLobatto);
      if (st == SolverType::MUMPS_BLR) { opP.SetBLRTol(cfg.qd.blr_tol); }
      if (cfg.penalty_factor != 1.0) { opP.SetPenaltyFactor(cfg.penalty_factor); }

      Vector xyz;
      opP.GetFaultDOFCoords3D(xyz);
      DenseMatrix basis;
      opP.GetFaultDOFBasis(basis);
      slip = MakeSlip(opP, xyz, basis);

      ParGridFunction uP(&opP.GetFESpace());
      tic_toc.Clear(); tic_toc.Start();
      opP.Solve(0.0, slip, uP);
      if (rank == 0) { std::cout << "P solve " << tic_toc.RealTime() << " s\n"; }
      if (!CheckJump(opP, pm, uP, slip, comm, rank)) { return 3; }
      eP = Evaluate(opP, uP, slip, pts, comm);
   }

   // ---- K: Okada's displacement as Dirichlet data ----
   Eval eK;
   {
      BoundaryConfig bc;
      bc.fault_attr = 3;
      bc.dirichlet_attrs = {5};
      bc.natural_attrs = {1};
      bc.default_dirichlet_func = [mat](const Vector &x, real_t, Vector &u)
      {
         u.SetSize(3);
         real_t uu[3], G[3][3];
         OkadaTiles(mat, 1.0, x(0) * 1e-3, x(1) * 1e-3, x(2) * 1e-3, uu, G);
         for (int c = 0; c < 3; c++) { u(c) = uu[c]; }
      };
      DomainConfig dc;
      dc.penalty_factor = cfg.penalty_factor;
      dc.blr_tol = cfg.qd.blr_tol;
      LinearElastic model(lambda, mu);
      Op opK(pm, p, model, cfg.plate_rate, seed.Wf, seed.lf, bc, DGMethod::IP, st, dc);
      MFEM_VERIFY(2 * opK.GetNumFaultDOFs() == slip.Size(),
                  "K and P have different fault DOF counts");
      ParGridFunction uK(&opK.GetFESpace());
      tic_toc.Clear(); tic_toc.Start();
      opK.Solve(0.0, slip, uK);
      if (rank == 0) { std::cout << "K solve (incl. Okada Dirichlet data) " << tic_toc.RealTime() << " s\n"; }
      eK = Evaluate(opK, uK, slip, pts, comm);
   }

   // ---- Okada at the points: h = 500/3 and 500/9 m, points split over ranks ----
   tic_toc.Clear(); tic_toc.Start();
   std::vector<real_t> ok(4 * np, 0.0);   // fine t1, t2, normal; coarse ... (t1, t2) below
   std::vector<real_t> okc(2 * np, 0.0);
   for (int i = rank; i < np; i += nranks)
   {
      const real_t *F = &eP.frame[9 * i];
      for (int lvl = 0; lvl < 2; lvl++)
      {
         const real_t h = (lvl == 0 ? 500.0 / 9.0 : 500.0 / 3.0) * 1e-3;
         real_t S[3][3], t[3];
         OkadaStressOnPlane(mat, h, pts[i].x, pts[i].d, S);
         for (int r = 0; r < 3; r++) { t[r] = S[r][0] * F[0] + S[r][1] * F[1] + S[r][2] * F[2]; }
         const real_t t1 = t[0] * F[3] + t[1] * F[4] + t[2] * F[5];
         const real_t t2 = t[0] * F[6] + t[1] * F[7] + t[2] * F[8];
         if (lvl == 0)
         {
            ok[4 * i] = t1; ok[4 * i + 1] = t2;
            ok[4 * i + 2] = -(t[0] * F[0] + t[1] * F[1] + t[2] * F[2]);
            ok[4 * i + 3] = S[1][2];   // sigma_yz
         }
         else { okc[2 * i] = t1; okc[2 * i + 1] = t2; }
      }
   }
   MPI_Allreduce(MPI_IN_PLACE, ok.data(), 4 * np, MPI_DOUBLE, MPI_SUM, comm);
   MPI_Allreduce(MPI_IN_PLACE, okc.data(), 2 * np, MPI_DOUBLE, MPI_SUM, comm);
   if (rank == 0) { std::cout << "Okada sums " << tic_toc.RealTime() << " s\n"; }

   // ---- G: the reference's convergence ----
   real_t mx[2] = {0, 0}, dmx[2] = {0, 0};
   for (int i = 0; i < np; i++)
      for (int c = 0; c < 2; c++)
      {
         mx[c] = std::max(mx[c], std::abs(ok[4 * i + c]));
         dmx[c] = std::max(dmx[c], std::abs(ok[4 * i + c] - okc[2 * i + c]));
      }
   const bool g_ok = dmx[0] <= 0.01 * mx[0] && dmx[1] <= 0.01 * mx[1];
   if (rank == 0)
   {
      std::cout << std::scientific << std::setprecision(3)
                << "G  reference h 167 m -> 56 m: max change dip " << dmx[0] / mx[0]
                << ", strike " << dmx[1] / mx[1] << " of the largest (max |dip| " << mx[0] / 1e6
                << " MPa, max |strike| " << mx[1] / 1e6 << " MPa)" << (g_ok ? "  PASS" : "  FAIL")
                << "\n";
   }
   if (!g_ok) { return 3; }

   // ---- measures ----
   auto Measure = [&](const Eval &e, int c0, real_t dlo, real_t dhi, int comp)
   {
      real_t s = 0.0, n = 0.0;
      for (int i = 0; i < np; i++)
      {
         if (pts[i].d < dlo - 1e-9 || pts[i].d > dhi + 1e-9) { continue; }
         const real_t r = e.v[7 * i + c0 + comp] - ok[4 * i + comp];
         s += r * r;
         n += 1.0;
      }
      return n > 0 ? std::sqrt(s / n) / mx[comp] : 0.0;
   };
   real_t trunc[2] = {0, 0};
   for (int i = 0; i < np; i++)
      for (int c = 0; c < 2; c++) { trunc[c] = std::max(trunc[c], std::abs(eP.v[7 * i + c] - eK.v[7 * i + c])); }
   int nexact = 0;
   for (int i = 0; i < np; i++) { nexact += eP.exact[i] ? 1 : 0; }
   if (rank == 0)
   {
      std::cout << "points " << np << ", on a fault face " << nexact << ", nearest DOF "
                << np - nexact << "\n";
      for (int w = 0; w < 2; w++)
      {
         const Eval &e = w == 0 ? eK : eP;
         for (int part = 0; part < 2; part++)
         {
            const int c0 = part == 0 ? 0 : 2;
            std::cout << (w == 0 ? "K" : "P") << (part == 0 ? " total " : " stress") << "  e_near "
                      << Measure(e, c0, 0.0, 2.75, 0) << "  e_deep " << Measure(e, c0, 5.25, 15.0, 0)
                      << "  e_strike " << Measure(e, c0, 5.25, 15.0, 1) << "\n";
         }
      }
      std::cout << "truncation max |P - K|: dip " << trunc[0] / mx[0] << ", strike "
                << trunc[1] / mx[1] << " of the largest Okada value\n" << std::defaultfloat;

      std::ofstream f(std::string(out) + "_points.csv");
      f << "# test_bp5_okada_static: deck " << deck << ", p " << p << ", solver " << sv
        << ", ranks " << nranks << "; tractions in Pa in (t1, t2) = (dip, strike) of the "
        << "operator's frame; okada = h 500/9 m, okada_c = h 500/3 m\n";
      f << "set,x_km,depth_km,exact,n_x,n_y,n_z,t1_x,t1_y,t1_z,t2_x,t2_y,t2_z,"
        << "K_tot_dip,K_tot_strike,K_str_dip,K_str_strike,K_pen_dip,K_pen_strike,K_normal,"
        << "P_tot_dip,P_tot_strike,P_str_dip,P_str_strike,P_pen_dip,P_pen_strike,P_normal,"
        << "okada_dip,okada_strike,okada_normal,okada_sigma_yz,okada_c_dip,okada_c_strike\n";
      f << std::setprecision(10);
      for (int i = 0; i < np; i++)
      {
         f << (pts[i].set == 0 ? "profile" : "row") << "," << pts[i].x << "," << pts[i].d << ","
           << eP.exact[i];
         for (int r = 0; r < 9; r++) { f << "," << eP.frame[9 * i + r]; }
         for (int c = 0; c < 7; c++) { f << "," << eK.v[7 * i + c]; }
         for (int c = 0; c < 7; c++) { f << "," << eP.v[7 * i + c]; }
         for (int c = 0; c < 4; c++) { f << "," << ok[4 * i + c]; }
         f << "," << okc[2 * i] << "," << okc[2 * i + 1] << "\n";
      }
      std::cout << "wrote " << out << "_points.csv\n";
   }
   return 0;
}
