// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// test_bound_constrained_qp.cpp — BoundConstrainedQP (solver/bound_constrained_qp.hpp), np = 1,
// on A = K + M of P1 on [0, 1] (SPD), closed-form checks:
//   - KKT of a bound-constrained solve: lo <= x <= hi, r_i >= 0 where x_i = lo_i,
//     r_i <= 0 where x_i = hi_i, |r| below tolerance on the free nodes;
//   - the near-converged stall of Vista 1173071 / 1176232 (cube eta 0.60,
//     step 29783): with |E| ~ 1e10 the decrease of a Newton step from
//     |r| ~ 1e-7 is ~1e-15, below the round-off of E(x_s) - E(x), and the
//     former line search halved s to 2^-29 without progress.  The increment
//     form of the energy change must take the full step and converge.

#include "mfem.hpp"
#include "../test_framework.hpp"
#include "../../solver/bound_constrained_qp.hpp"

#include <cmath>
#include <limits>

using namespace mfem;
using namespace mfem::pff;

struct Problem
{
   std::unique_ptr<ParMesh> mesh;
   std::unique_ptr<H1_FECollection> fec;
   std::unique_ptr<ParFiniteElementSpace> fes;
   std::unique_ptr<HypreParMatrix> A;
};

static Problem Build(int ne, bool diffusion = true)
{
   Problem p;
   Mesh serial = Mesh::MakeCartesian1D(ne, 1.0);
   p.mesh.reset(new ParMesh(MPI_COMM_WORLD, serial));
   p.fec.reset(new H1_FECollection(1, 1));
   p.fes.reset(new ParFiniteElementSpace(p.mesh.get(), p.fec.get()));
   ParBilinearForm a(p.fes.get());
   if (diffusion) { a.AddDomainIntegrator(new DiffusionIntegrator); }
   a.AddDomainIntegrator(new MassIntegrator);
   a.Assemble();
   a.Finalize();
   p.A.reset(a.ParallelAssemble());
   return p;
}

static void TestBounds()
{
   std::cout << "\n[bound-constrained solve, KKT]\n";
   Problem p = Build(200);
   const int n = p.fes->GetTrueVSize();
   // b = A z with z = sin(2 pi x) * 0.8 + 0.3: the unconstrained minimiser leaves
   // [0, 0.5] in both directions, so both bounds become active.
   ParGridFunction zg(p.fes.get());
   FunctionCoefficient zc([](const Vector &x) { return 0.8 * std::sin(2 * M_PI * x(0)) + 0.3; });
   zg.ProjectCoefficient(zc);
   Vector z(n), b(n), lo(n), hi(n), x(n), r(n);
   zg.GetTrueDofs(z);
   p.A->Mult(z, b);
   lo = 0.0;
   hi = 0.5;
   x = 0.0;
   BoundConstrainedQP qp;
   qp.abs_tol = 1e-12;
   BoundConstrainedQP::Stats st;
   const bool ok = qp.Solve(*p.A, b, lo, hi, x, st);
   TEST_ASSERT(ok, "converges");
   p.A->Mult(x, r);
   r -= b;
   int at_lo = 0, at_hi = 0, bad = 0;
   real_t free_r = 0.0;
   for (int i = 0; i < n; i++)
   {
      if (x(i) < lo(i) || x(i) > hi(i)) { bad++; }
      if (x(i) <= lo(i)) { at_lo++; if (r(i) < -1e-12) { bad++; } }
      else if (x(i) >= hi(i)) { at_hi++; if (r(i) > 1e-12) { bad++; } }
      else { free_r = std::max(free_r, std::abs(r(i))); }
   }
   TEST_ASSERT(at_lo > 0 && at_hi > 0, "both bounds active");
   TEST_ASSERT(bad == 0, "bounds and KKT sign conditions hold");
   TEST_ASSERT(free_r <= 1e-11, "residual vanishes on the free nodes");
}

static void TestNearConvergedStall()
{
   std::cout << "\n[near-converged step with |E| >> dE (Vista 1176232 stall)]\n";
   // Mass-dominated A (like the damage matrix at small l^2 diffusion), d-like
   // values of O(1), n = 1e6: E ~ 0.3 carries a round-off of ~1e-13 |E| from
   // the n-term sums, above the search's 1e-14 |E| slack, while a Newton
   // step from |r| ~ 1e-12 lowers E by ~|r|^2 / A_ii ~ 1e-18.
   Problem p = Build(1000000, false);
   const int n = p.fes->GetTrueVSize();
   Vector z(n), b(n), lo(n), hi(n), x(n);
   for (int i = 0; i < n; i++) { z(i) = 0.5 + 0.4 * std::sin(1e-4 * i); }
   p.A->Mult(z, b);
   lo = -1.0;
   hi = 2.0;
   for (int i = 0; i < n; i++) { x(i) = z(i) + 1e-9 * std::cos(0.37 * i); }
   BoundConstrainedQP qp;
   qp.rel_tol = 1e-6;
   qp.abs_tol = 1e-30;   // only the relative test can stop it
   BoundConstrainedQP::Stats st;
   const bool ok = qp.Solve(*p.A, b, lo, hi, x, st);
   TEST_ASSERT(ok, "converges (the former energy-difference search stalls here)");
   TEST_ASSERT(st.iterations <= 3, "within 3 iterates (one Newton step on a fixed active set)");
   TEST_ASSERT(!st.history.empty() && st.history[0].step == 1.0, "full step taken");
   real_t err = 0.0;
   for (int i = 0; i < n; i++) { err = std::max(err, std::abs(x(i) - z(i))); }
   TEST_ASSERT(err <= 1e-13, "reaches the minimiser");
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   TestBounds();
   TestNearConvergedStall();
   return TestSummary("test_bound_constrained_qp");
}
