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
//     form of the energy change must take the full step and converge;
//   - SolveDevice (phase G2) on the same problems: on cpu it is compared with
//     Solve (iterates, active counts, set changes, solution to 1e-12); with a
//     device backend (argv[1], e.g. debug or cuda) only SolveDevice runs and
//     the checks above apply to its result.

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

// SolveDevice (phase G2) from the same start: same iterate count, active
// counts and set changes per iterate, solution to 1e-12 of max |x|.
static void CompareDevice(const HypreParMatrix &A, const Vector &b, const Vector &lo,
                          const Vector &hi, const Vector &x0, const Vector &x,
                          const BoundConstrainedQP &qp, const BoundConstrainedQP::Stats &st)
{
   Vector xd(x0.Size());
   xd.UseDevice(true);
   xd = x0;
   BoundConstrainedQP::Stats sd;
   const bool ok = qp.SolveDevice(A, b, lo, hi, xd, sd);
   TEST_ASSERT(ok, "SolveDevice converges");
   TEST_ASSERT(sd.iterations == st.iterations, "SolveDevice: same iterate count as Solve");
   bool same_sets = sd.history.size() == st.history.size();
   for (size_t k = 0; same_sets && k < st.history.size(); k++)
   {
      same_sets = sd.history[k].active == st.history[k].active &&
                  sd.history[k].set_changes == st.history[k].set_changes;
   }
   TEST_ASSERT(same_sets, "SolveDevice: same active counts and set changes per iterate");
   xd.HostRead();
   Vector d(xd);
   d -= x;
   std::cout << "  |x_device - x_host|_inf / |x|_inf = " << d.Normlinf() / x.Normlinf() << "\n";
   TEST_ASSERT(d.Normlinf() <= 1e-12 * x.Normlinf(), "SolveDevice: solution = Solve to 1e-12");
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
   const Vector x0(x);
   BoundConstrainedQP qp;
   qp.abs_tol = 1e-12;
   BoundConstrainedQP::Stats st;
   // On a device backend only SolveDevice runs (Solve's host loops assume
   // host-valid vectors and fault under the debug device):
   // the KKT checks below then apply to the SolveDevice result.
   const bool on_device = Device::Allows(Backend::DEVICE_MASK);
   const bool ok = on_device ? qp.SolveDevice(*p.A, b, lo, hi, x, st)
                             : qp.Solve(*p.A, b, lo, hi, x, st);
   TEST_ASSERT(ok, on_device ? "SolveDevice converges" : "converges");
   if (!on_device) { CompareDevice(*p.A, b, lo, hi, x0, x, qp, st); }
   p.A->Mult(x, r);
   r -= b;
   x.HostRead();
   r.HostRead();
   lo.HostRead();
   hi.HostRead();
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
   const Vector x0(x);
   BoundConstrainedQP::Stats st;
   const bool on_device = Device::Allows(Backend::DEVICE_MASK);
   const bool ok = on_device ? qp.SolveDevice(*p.A, b, lo, hi, x, st)
                             : qp.Solve(*p.A, b, lo, hi, x, st);
   TEST_ASSERT(ok, "converges (the former energy-difference search stalls here)");
   if (!on_device) { CompareDevice(*p.A, b, lo, hi, x0, x, qp, st); }
   x.HostRead();
   TEST_ASSERT(st.iterations <= 3, "within 3 iterates (one Newton step on a fixed active set)");
   TEST_ASSERT(!st.history.empty() && st.history[0].step == 1.0, "full step taken");
   real_t err = 0.0;
   for (int i = 0; i < n; i++) { err = std::max(err, std::abs(x(i) - z(i))); }
   TEST_ASSERT(err <= 1e-13, "reaches the minimiser");
}

static void TestRepeatedDeviceSolves()
{
   std::cout << "\n[SolveDevice twice with different active sets (persistent work arrays)]\n";
   // The second call must not reuse the first call's active list (review
   // B2: a persistent Array filled on the host with a stale device copy).
   Problem p = Build(200);
   const int n = p.fes->GetTrueVSize();
   ParGridFunction zg(p.fes.get());
   FunctionCoefficient zc([](const Vector &x) { return 0.8 * std::sin(2 * M_PI * x(0)) + 0.3; });
   zg.ProjectCoefficient(zc);
   Vector z(n), b(n), lo(n), hi(n), x(n), r(n);
   zg.GetTrueDofs(z);
   p.A->Mult(z, b);
   lo = 0.0;
   BoundConstrainedQP qp;
   qp.abs_tol = 1e-12;
   BoundConstrainedQP::Stats st;
   int prev_active = -1;
   // Iterates and active counts of Solve on cpu (= SolveDevice on cpu and on
   // the debug device, 2026-12-02): a stale active list would change them.
   const int expect_its[2] = {41, 30}, expect_active[2] = {58, 99};
   int k = 0;
   for (real_t h : {0.5, 0.2})
   {
      hi = h;
      x = 0.0;
      TEST_ASSERT(qp.SolveDevice(*p.A, b, lo, hi, x, st), "SolveDevice converges (same object)");
      std::cout << "  hi = " << h << ": " << st.iterations << " iterates, " << st.active << " active\n";
      TEST_ASSERT(st.iterations == expect_its[k] && st.active == expect_active[k],
                  "iterates and active count as Solve on cpu");
      k++;
      TEST_ASSERT(st.active != prev_active, "the two problems have different active sets");
      prev_active = st.active;
      p.A->Mult(x, r);
      r -= b;
      x.HostRead(); r.HostRead(); lo.HostRead(); hi.HostRead();
      int bad = 0;
      real_t free_r = 0.0;
      for (int i = 0; i < n; i++)
      {
         if (x(i) < lo(i) || x(i) > hi(i)) { bad++; }
         if (x(i) <= lo(i)) { if (r(i) < -1e-12) { bad++; } }
         else if (x(i) >= hi(i)) { if (r(i) > 1e-12) { bad++; } }
         else { free_r = std::max(free_r, std::abs(r(i))); }
      }
      TEST_ASSERT(bad == 0 && free_r <= 1e-11, "KKT conditions hold for this call");
   }
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   Device device(argc > 1 ? argv[1] : "cpu");
   TestBounds();
   TestNearConvergedStall();
   TestRepeatedDeviceSolves();
   return TestSummary("test_bound_constrained_qp");
}
