// test_qd_guess.cpp — UCERF 3-D plan rev5, Q1.2: the initial guess of the
// QD stage solve's PCG ([cycle.qd] pcg_guess = "zero" | "last" |
// "projection", solver/qd_linear_solver.hpp).
//
//   mpirun -np N ./seas_test_qd_guess [--deck FILE] [--prec amg|aux_h1]
//          [--tol T] [--steps S] [--nseq K] [--vectors "4 8 16"]
//          [--run-tol R] [--no-rerun] [--verbose]
//   default deck: tests/ucerf3d/configs/T-bend_qd_patch.toml (T-bend, loading
//   option A, a 6 x 6 km patch at 1e-3 m/s); 8 steps, 50 right-hand sides,
//   aux_h1, tol 1e-10, M = 8
//
// U-Q3: a real QD run supplies the right-hand sides.  The cycle's QD phase
//   (CycleConfig::Load, QDPhase, Setup, InitTS, Run: the driver's own path)
//   runs S accepted steps of the deck with solver = "pcg" and pcg_guess =
//   "zero", and the solver records the right-hand side of each of its first
//   K solves (default 50) in the order the run made them.  The sequence is
//   then solved again by new solvers on the same K, one per guess:
//     zero (the reference), last, and projection with each M of --vectors.
//   Pass, for every guess and every right-hand side:
//     a  the solve converged (a solve that does not aborts)
//     b  displacement within 100 x tol of the zero-guess answer (relative,
//        max norm; the bound of U-Q1)
//     c  true residual |b - K x| / |b| within 10 x that of the zero guess
//        (floor: tol)
//     d  projection: the last right-hand side solved once more is met by
//        the guess alone (its solution is in the span of the basis): the
//        guess leaves <= 100 x tol of |b|
//   Reported, not required: iterations and seconds of each solve and their
//   sums for each guess.
// U-Q3r: the same QD run again with pcg_guess = "last" and "projection"
//   through the deck keys: same number of accepted steps and rejections,
//   slip, state and slip rate within --run-tol of the zero-guess run
//   (relative, max norm), total PCG iterations reported.
//
// U-Q3t (--tol-study, Q1.3): the tolerance rule [cycle.qd] pcg_tol_rule =
//   "step_error" against fixed tolerances.  The QD run (projection guess)
//   with pcg_rel_tol = 1e-12 (the reference), 1e-10, 1e-8 and 1e-6 fixed,
//   then with the rule (first step at 1e-10), each to the same time
//   --t-final (default 1.5 s).  Reported for each: steps,
//   rejections, PCG iterations, the tolerances the rule chose, and the
//   fault state and slip rate against the reference.  Pass: the rule's run
//   (with and without the slip-rate limit pcg_tol_rate) has the
//   reference's steps and rejections, its fault state within pcg_tol_safety
//   x ts_atol and its slip rate within pcg_tol_rate.  With --tol-study U-Q3 and U-Q3r are skipped.
//
// Exit code 0 when every check passes.

#include "mfem.hpp"
#include "../../cycle/scaled_mesh.hpp"
#include "../../cycle/cycle_config.hpp"
#include "../../cycle/fault_fields.hpp"
#include "../../cycle/prestress.hpp"
#include "../../cycle/qd_phase.hpp"
#include "../../solver/qd_linear_solver.hpp"
#include "../../common/mpi_context.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace mfem;
using namespace mfem::seas;

namespace
{
MPI_Comm comm = MPI_COMM_WORLD;
int myrank = 0, n_fail = 0;

void Check(const char *name, bool ok, const std::string &detail)
{
   if (myrank == 0)
   {
      std::cout << "  " << (ok ? "PASSED" : "FAILED") << ": " << name << " (" << detail << ")"
                << std::endl;
   }
   if (!ok) { n_fail++; }
}

std::string Sci(double v)
{
   char buf[32];
   std::snprintf(buf, sizeof buf, "%.2e", v);
   return buf;
}

real_t GlobalMaxAbs(const Vector &v)
{
   v.HostRead();
   real_t m = v.Size() ? v.Normlinf() : 0.0, g = 0.0;
   MPI_Allreduce(&m, &g, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX, comm);
   return g;
}

real_t RelInf(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   const real_t nb = GlobalMaxAbs(b);
   return nb > 0.0 ? GlobalMaxAbs(d) / nb : GlobalMaxAbs(d);
}

struct RunOut
{
   Vector state, V;
   int steps = 0, rejections = 0;
   long long iterations = 0, solves = 0;
   real_t t = 0.0, tol_lo = 0.0, tol_hi = 0.0;
   double seconds = 0.0;
};

/// The QD phase of `cfg` for `steps` accepted steps.  `rec`: the solver
/// records its first `nseq` right-hand sides there, and `after` runs with
/// the phase still alive.
RunOut RunQD(ParMesh &pmesh, MPIContext &mpi, const cycle::CycleConfig &cfg, int steps,
             std::vector<Vector> *rec, int nseq,
             const std::function<void(cycle::QDPhase &)> &after, real_t t_final = 1.0e30)
{
   RunOut r;
   cycle::QDPhase qd(pmesh, mpi, cfg);
   const spatial::SpatialFrictionConfig &s = cfg.shared;
   const MaterialField material = MaterialField::MakeConstant(
      s.material_fallback.lambda, s.material_fallback.mu, s.material_fallback.rho);
   const spatial::PorePressureSpec no_pp;
   const cycle::FaultParams par = cycle::BuildFaultParams(
      qd.Table(), *s.rate_state, cfg.fields, material, pmesh, no_pp);
   cycle::PrestressConfig pc = cfg.prestress;
   pc.a_max = cycle::GlobalMaxA(par, mpi.GetComm());
   const cycle::Prestress pre = cycle::BuildPrestress(par, pc);
   qd.Setup(par, pre);
   qd.InitTS(cfg.dt_init);
   const QDPCGSolver *pcg = qd.Domain().GetQDPCGSolver();
   MFEM_VERIFY(pcg, "the QD phase has no PCG solver");
   if (rec) { pcg->RecordRightHandSides(rec, nseq); }
   const long long it0 = pcg->TotalIterations(), ns0 = pcg->NumSolves();
   real_t t = 0.0, dt = cfg.dt_init;
   MPI_Barrier(comm);
   const double w0 = MPI_Wtime();
   r.tol_lo = r.tol_hi = pcg->RelTol();
   qd.Run(t, dt, t_final, steps, [&](int, real_t)
   {
      r.tol_lo = std::min(r.tol_lo, static_cast<real_t>(pcg->RelTol()));
      r.tol_hi = std::max(r.tol_hi, static_cast<real_t>(pcg->RelTol()));
      return true;
   });
   r.seconds = MPI_Wtime() - w0;
   pcg->RecordRightHandSides(nullptr, 0);
   r.state = qd.State();
   r.V = qd.SlipRate();
   r.steps = qd.StepNumber();
   r.rejections = qd.Rejections();
   r.iterations = pcg->TotalIterations() - it0;
   r.solves = pcg->NumSolves() - ns0;
   r.t = t;
   if (after) { after(qd); }
   return r;
}
}  // namespace

int main(int argc, char *argv[])
{
   MPIContext mpi(&argc, &argv);
   Hypre::Init();
   myrank = Mpi::WorldRank();
   const char *deck = "tests/ucerf3d/configs/T-bend_qd_patch.toml";
   const char *prec = "aux_h1", *vectors = "8";
   real_t tol = 1e-10, run_tol = 1e-6, t_final = 1.5;
   int steps = 8, nseq = 50;
   bool rerun = true, verbose = false, tol_study = false;
   OptionsParser args(argc, argv);
   args.AddOption(&deck, "-d", "--deck", "The cycle deck of the QD run.");
   args.AddOption(&prec, "-p", "--prec", "amg or aux_h1.");
   args.AddOption(&tol, "-t", "--tol", "pcg_rel_tol.");
   args.AddOption(&steps, "-s", "--steps", "Accepted QD steps of the run.");
   args.AddOption(&nseq, "-n", "--nseq", "Right-hand sides recorded and replayed.");
   args.AddOption(&vectors, "-v", "--vectors", "Basis sizes M of the projection guess.");
   args.AddOption(&run_tol, "-rt", "--run-tol", "U-Q3r: bound on the runs' fault fields.");
   args.AddOption(&rerun, "-rr", "--rerun", "-nrr", "--no-rerun", "Run U-Q3r.");
   args.AddOption(&tol_study, "-ts", "--tol-study", "-nts", "--no-tol-study",
                  "U-Q3t: the tolerance rule against fixed tolerances (Q1.3).");
   args.AddOption(&t_final, "-tf", "--t-final",
                  "U-Q3t: every run ends at this time (s), so the states compare at one time.");
   args.AddOption(&verbose, "-vb", "--verbose", "-nvb", "--no-verbose",
                  "Print each solve as it ends.");
   args.Parse();
   if (!args.Good()) { if (myrank == 0) { args.PrintUsage(std::cout); } return 1; }
#ifndef MFEM_USE_PETSC
   if (myrank == 0) { std::cerr << "test_qd_guess needs PETSc.\n"; }
   return 2;
#else
   cycle::CycleConfig cfg = cycle::CycleConfig::Load(deck);
   cfg.qd.solver = "pcg";
   cfg.qd.pcg_rel_tol = tol;
   cfg.qd.pcg_preconditioner = prec;
   cfg.qd.pcg_guess = "zero";
   cfg.qd.pcg_log_every = verbose ? 1 : 0;
   MFEMInitializePetsc(&argc, &argv, cfg.qd.petsc_options.c_str(), NULL);
   {
      std::unique_ptr<Mesh> smesh = cycle::LoadScaledMesh(cfg.shared.mesh.path, cfg.mesh_scale);
      ParMesh pmesh(comm, *smesh);
      smesh.reset();
      if (myrank == 0)
      {
         std::cout << "test_qd_guess (UCERF 3-D plan rev5, Q1.2, U-Q3) on " << mpi.Size()
                   << " rank(s): " << deck << ", p = " << cfg.shared.mesh.order
                   << ", PCG " << prec << ", tol " << tol << ", " << steps
                   << " QD steps, " << nseq << " right-hand sides" << std::endl;
      }

      if (tol_study)
      {
         if (myrank == 0)
         {
            std::cout << "\n=== U-Q3t: the tolerance rule against fixed tolerances (projection "
                      << "guess, ts_atol " << cfg.qd.ts_atol << ") ===" << std::endl;
         }
         cycle::CycleConfig c = cfg;
         c.qd.pcg_guess = "projection";
         struct Case { const char *name; real_t tol; bool rule; };
         const Case cases[] = {{"fixed 1e-12", 1e-12, false}, {"fixed 1e-10", 1e-10, false},
                               {"fixed 1e-8", 1e-8, false}, {"fixed 1e-6", 1e-6, false},
                               {"rule, no rate limit", 1e-10, true},
                               {"step_error", 1e-10, true}};
         RunOut ref;
         for (const Case &k : cases)
         {
            c.qd.pcg_rel_tol = k.tol;
            c.qd.pcg_tol_rule = k.rule ? "step_error" : "fixed";
            const bool no_rate = (std::string(k.name) != "step_error");
            c.qd.pcg_tol_rate = no_rate ? 0.0 : cfg.qd.pcg_tol_rate;
            const RunOut r = RunQD(pmesh, mpi, c, 1000000, nullptr, 0, nullptr, t_final);
            if (&k == &cases[0]) { ref = r; }
            MFEM_VERIFY(r.t == t_final, "U-Q3t: the run ended at t = " << r.t << " s, not at "
                        << t_final << " s");
            const real_t es = RelInf(r.state, ref.state), ev = RelInf(r.V, ref.V);
            if (myrank == 0)
            {
               std::printf("  %-20s steps %d, rejections %d, t = %.9e s, %lld solves, %lld "
                           "iterations (%.1f per solve), %.1f s, tol %.1e to %.1e | state "
                           "%.2e, slip rate %.2e against the reference\n", k.name, r.steps,
                           r.rejections, double(r.t), r.solves, r.iterations,
                           double(r.iterations) / double(r.solves), r.seconds,
                           double(r.tol_lo), double(r.tol_hi), double(es), double(ev));
               std::fflush(stdout);
            }
            if (!k.rule || no_rate) { continue; }
            Check("rule: steps and rejections of the reference",
                  r.steps == ref.steps && r.rejections == ref.rejections,
                  std::to_string(r.steps) + " steps, " + std::to_string(r.rejections)
                  + " rejections");
            const real_t sb = cfg.qd.pcg_tol_safety * cfg.qd.ts_atol;
            Check("rule: fault state (slip, psi)", es <= sb,
                  "max rel diff " + Sci(es) + ", bound pcg_tol_safety x ts_atol = " + Sci(sb));
            Check("rule: slip rate", ev <= cfg.qd.pcg_tol_rate,
                  "max rel diff " + Sci(ev) + ", bound pcg_tol_rate = "
                  + Sci(cfg.qd.pcg_tol_rate));
            Check("rule: the tolerance moved", r.tol_hi > r.tol_lo,
                  Sci(r.tol_lo) + " to " + Sci(r.tol_hi));
         }
      }
      else
      {
      // ---- the QD run with the zero guess; its first nseq right-hand sides
      std::vector<Vector> b;
      struct Row { std::string name; long long its = 0; double sec = 0.0; int max_it = 0; };
      std::vector<Row> rows;
      const RunOut zero = RunQD(pmesh, mpi, cfg, steps, &b, nseq, [&](cycle::QDPhase &qd)
      {
         // ---- U-Q3: replay on the same K, one new solver per guess
         HypreParMatrix &K = qd.Domain().ParStiffness();
         auto *dg = dynamic_cast<ParFiniteElementSpace *>(&qd.Domain().GetFESpace());
         const int n = static_cast<int>(b.size());
         if (myrank == 0)
         {
            std::cout << "\n=== U-Q3: " << n << " right-hand sides of the run, "
                      << K.GetGlobalNumRows() << " DOFs ===" << std::endl;
         }
         Check("the run made the sequence", n == nseq,
               std::to_string(n) + " of " + std::to_string(nseq) + " recorded");
         std::vector<std::pair<std::string, int>> cases = {{"zero", 0}, {"last", 0}};
         {
            std::istringstream vs(vectors);
            int M;
            while (vs >> M) { cases.push_back({"projection", M}); }
         }
         std::vector<Vector> x0(n);
         std::vector<real_t> res0(n);
         std::vector<std::vector<int>> its(cases.size(), std::vector<int>(n));
         for (size_t c = 0; c < cases.size(); c++)
         {
            QDPCGConfig pc = qd.Domain().GetQDPCGConfig();
            pc.guess = cases[c].first;
            if (cases[c].second) { pc.guess_vectors = cases[c].second; }
            QDLinearSolverSetup setup;
            auto solver = MakeQDLinearSolver(QDLinearSolverKind::PCG, K, 0, 1e-12, &setup,
                                             &pc, dg);
            const auto *pcg = dynamic_cast<const QDPCGSolver *>(solver.get());
            if (myrank == 0) { std::cout << QDLinearSolverSummary(setup) << std::endl; }
            Row row;
            row.name = cases[c].first
                       + (cases[c].second ? " M=" + std::to_string(cases[c].second) : "");
            real_t worst_x = 0.0, worst_r = 0.0;
            Vector x, r;
            for (int k = 0; k < n; k++)
            {
               x.SetSize(b[k].Size());
               r.SetSize(b[k].Size());
               x = 0.0;
               MPI_Barrier(comm);
               const double w0 = MPI_Wtime();
               solver->Mult(b[k], x);   // aborts when it does not converge
               const double sec = MPI_Wtime() - w0;
               row.sec += sec;
               its[c][k] = pcg->LastIterations();
               if (verbose && myrank == 0)
               {
                  std::printf("    %s solve %d: %d iterations, %.2f s, guess left %.2e\n",
                              cases[c].first.c_str(), k + 1, its[c][k], sec,
                              pcg->LastGuessRelNorm());
                  std::fflush(stdout);
               }
               row.its += its[c][k];
               row.max_it = std::max(row.max_it, its[c][k]);
               K.Mult(x, r);
               r -= b[k];
               const real_t nb = std::sqrt(InnerProduct(comm, b[k], b[k]));
               const real_t rr = nb > 0.0 ? std::sqrt(InnerProduct(comm, r, r)) / nb : 0.0;
               if (c == 0)
               {
                  x0[k] = x;
                  res0[k] = rr;
               }
               else
               {
                  worst_x = std::max(worst_x, RelInf(x, x0[k]));
                  worst_r = std::max(worst_r, rr / std::max(res0[k], tol));
               }
            }
            rows.push_back(row);
            if (c == 0) { continue; }
            const std::string g = "guess " + row.name;
            Check((g + ": displacement against the zero guess").c_str(), worst_x <= 100.0 * tol,
                  "max rel diff " + Sci(worst_x) + ", bound " + Sci(100.0 * tol));
            Check((g + ": true residual against the zero guess").c_str(), worst_r <= 10.0,
                  "largest ratio " + Sci(worst_r) + ", bound 10");
            if (cases[c].first == "projection")
            {
               // d: a right-hand side inside the span needs no iteration
               const int nb = pcg->GuessBasisSize();
               // the last solve's x = x0 + e, and e (or x at a restart) is in the basis
               x = 0.0;
               solver->Mult(b[n - 1], x);
               Check((g + ": the last right-hand side again").c_str(),
                     pcg->LastGuessRelNorm() <= 100.0 * tol,
                     "the guess leaves " + Sci(pcg->LastGuessRelNorm()) + " of |b|, "
                     + std::to_string(pcg->LastIterations()) + " iterations, basis "
                     + std::to_string(nb) + " of " + std::to_string(pc.guess_vectors));
            }
         }
         if (myrank == 0)
         {
            std::cout << "\n  iterations of each solve (k: ";
            for (size_t c = 0; c < cases.size(); c++) { std::cout << rows[c].name << (c + 1 < cases.size() ? " | " : ")\n"); }
            for (int k = 0; k < n; k++)
            {
               std::printf("  %3d:", k + 1);
               for (size_t c = 0; c < cases.size(); c++) { std::printf(" %4d", its[c][k]); }
               std::printf("\n");
            }
            std::printf("\n  %-18s %10s %8s %8s %10s %10s\n", "guess", "iterations", "mean", "max",
                        "seconds", "s / solve");
            for (const Row &w : rows)
            {
               std::printf("  %-18s %10lld %8.2f %8d %10.2f %10.3f\n", w.name.c_str(), w.its,
                           double(w.its) / n, w.max_it, w.sec, w.sec / n);
            }
            std::cout << std::flush;
         }
      });

      // ---- U-Q3r: the run again through the deck keys
      if (rerun)
      {
         if (myrank == 0)
         {
            std::cout << "\n=== U-Q3r: the QD run with each guess (deck keys) ===" << std::endl;
            std::printf("  %-12s steps %d, rejections %d, t = %.6e s, %lld solves, %lld "
                        "iterations, %.2f s\n", "zero:", zero.steps, zero.rejections,
                        double(zero.t), zero.solves, zero.iterations, zero.seconds);
         }
         for (const char *g : {"last", "projection"})
         {
            cycle::CycleConfig c2 = cfg;
            c2.qd.pcg_guess = g;
            const RunOut r = RunQD(pmesh, mpi, c2, steps, nullptr, 0, nullptr);
            if (myrank == 0)
            {
               std::printf("  %-12s steps %d, rejections %d, t = %.6e s, %lld solves, %lld "
                           "iterations, %.2f s\n", (std::string(g) + ":").c_str(), r.steps,
                           r.rejections, double(r.t), r.solves, r.iterations, r.seconds);
            }
            const std::string n = std::string("run with guess ") + g;
            Check((n + ": steps and rejections").c_str(),
                  r.steps == zero.steps && r.rejections == zero.rejections,
                  std::to_string(r.steps) + " steps, " + std::to_string(r.rejections)
                  + " rejections");
            const real_t es = RelInf(r.state, zero.state), ev = RelInf(r.V, zero.V);
            const real_t et = std::abs(r.t - zero.t) / zero.t;
            Check((n + ": fault state (slip, psi)").c_str(), es <= run_tol,
                  "max rel diff " + Sci(es) + ", bound " + Sci(run_tol));
            Check((n + ": slip rate").c_str(), ev <= run_tol,
                  "max rel diff " + Sci(ev) + ", bound " + Sci(run_tol));
            Check((n + ": time reached").c_str(), et <= run_tol,
                  "rel diff " + Sci(et) + ", bound " + Sci(run_tol));
         }
      }
      }   // !tol_study
   }
   MFEMFinalizePetsc();
   if (myrank == 0)
   {
      std::cout << "\ntest_qd_guess: " << (n_fail ? "FAILED" : "all checks passed") << " ("
                << n_fail << " failed)" << std::endl;
   }
   return n_fail ? 1 : 0;
#endif
}
