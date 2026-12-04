// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// test_device_damage.cpp — DeviceDamageOperator (domain/device_damage_operator.hpp,
// phase G2) against QsDamageOperator (the C2 host path), any np, any device
// (argv[1], default cpu):
//   - Residual(x, D), b(D), A(D) x and diag(A) equal the host path to 1e-14
//     (relative inf norm; A by A x on 3 random x and the diagonal);
//   - two assemblies with different D (the stored CSR positions stay valid
//     after hypre's diagonal-first reorder through the alias, G2_PLAN 9.1);
//   - EliminateBC(DIAG_ONE) on a copy of the device A equals
//     EliminateRowsCols on a copy of the host A (risk R7: the device-built
//     pattern must allow the column elimination);
// on P1 triangles, Q1 quadrilaterals, P1 tetrahedra and a nonconforming Q1
// mesh (hanging nodes, as qs_driver's qs_mesh.hpp), AT1 and AT2.
// Diagnostics added after the GH200 failure of job 1189118 (see Diagnose and
// HypreFreeReference): each A x against its operator's R(x) - R(0), the local
// matrix by device SpMV and a host loop, and at np 1 a hypre-free host
// reference for K and A. Assert counts: 120 at np 1, 88 at np > 1.
// argv[2] = "hypre-host" sets hypre's memory location and execution policy to
// the host after the Device is configured (a diagnostic: MFEM kernels on the
// GPU, hypre on the CPU).

#include "mfem.hpp"
#include "../test_framework.hpp"
#include "../../domain/qs_damage_operator.hpp"
#include "../../domain/device_damage_operator.hpp"

#include <map>

using namespace mfem;
using namespace mfem::pff;

static real_t RelDiff(const Vector &a, const Vector &b)
{
   Vector d(a);
   d -= b;
   real_t l[2] = {d.Normlinf(), b.Normlinf()}, g[2];
   MPI_Allreduce(l, g, 2, MPITypeMap<real_t>::mpi_type, MPI_MAX, MPI_COMM_WORLD);
   return g[1] > 0.0 ? g[0] / g[1] : g[0];
}

// Diagnostics for the GH200 failure of job 1189118 (device A differs from the
// host A by O(1) under -d cuda, b and the residual agree). p = 2, so the
// residual is affine in x and A x = R(x) - R(0) exactly: each matrix is
// checked against its own operator's residual. Both residuals use that
// operator's kappa K (a hypre ParallelAssemble), so these checks do not
// separate a wrong K from a wrong mass part; HypreFreeReference does (np 1).
// Printed per case and assembly:
//   host A vs R:    host A x       against host R(x) - R(0)
//   dev A vs R:     dev A x        against dev R(x) - R(0)
//   Mloc dev SpMV:  P^T Mloc P x   (SparseMatrix::Mult, device)  against dev R(x) - R(0)
//   Mloc host loop: the same product by a host loop over HostRead I, J, data
// so a wrong side (host reference or device A) and a wrong step (local values,
// hypre's alias/reorder, RAP) can be told apart.
static void Diagnose(const std::string &pt, ParFiniteElementSpace &S,
                     const QsDamageOperator &host, const ParGridFunction &D,
                     const DeviceDamageOperator &dev, int seed)
{
   const int n = S.GetTrueVSize();
   Vector x(n), z(n), Rx(n), R0(n), ref_h(n), ref_d(n), y(n);
   for (Vector *v : {&x, &z, &Rx, &R0, &ref_h, &ref_d, &y}) { v->UseDevice(true); }
   x.Randomize(seed);
   z = 0.0;
   // errors relative to max(|R(x)|, |R(0)|): R(x) - R(0) cancels (review minor)
   auto Scale = [](const Vector &a, const Vector &b)
   {
      real_t l = std::max(a.Normlinf(), b.Normlinf()), g;
      MPI_Allreduce(&l, &g, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX, MPI_COMM_WORLD);
      return g;
   };
   auto Err = [&](const Vector &a, const Vector &b, real_t sc)
   {
      Vector d(a);
      d -= b;
      real_t l = d.Normlinf(), g;
      MPI_Allreduce(&l, &g, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX, MPI_COMM_WORLD);
      return sc > 0.0 ? g / sc : g;
   };
   host.Residual(x, D, Rx);
   host.Residual(z, D, R0);
   const real_t sh = Scale(Rx, R0);
   ref_h = Rx; ref_h -= R0;
   dev.Residual(x, D, Rx);
   dev.Residual(z, D, R0);
   const real_t sd = Scale(Rx, R0);
   ref_d = Rx; ref_d -= R0;
   host.A().Mult(x, y);
   const real_t eh = Err(y, ref_h, sh);
   dev.A().Mult(x, y);
   const real_t ed = Err(y, ref_d, sd);
   TEST_ASSERT(eh <= 1e-13, pt + "host A x = host R(x) - R(0) to 1e-13 of max|R|");
   TEST_ASSERT(ed <= 1e-13, pt + "device A x = device R(x) - R(0) to 1e-13 of max|R|");
   // the local matrix, P^T Mloc P x
   const SparseMatrix &M = dev.LocalMatrix();
   const Operator *P = S.GetProlongationMatrix();
   const int nl = M.Height();
   Vector xl(nl), yl(nl);
   xl.UseDevice(true); yl.UseDevice(true);
   P->Mult(x, xl);
   M.Mult(xl, yl);
   P->MultTranspose(yl, y);
   const real_t em = Err(y, ref_d, sd);
   {
      const int *I = M.HostReadI(), *J = M.HostReadJ();
      const real_t *a = M.HostReadData();
      const real_t *xh = xl.HostRead();
      real_t *yh = yl.HostWrite();
      for (int i = 0; i < nl; i++)
      {
         real_t s = 0.0;
         for (int k = I[i]; k < I[i + 1]; k++) { s += a[k] * xh[J[k]]; }
         yh[i] = s;
      }
   }
   P->MultTranspose(yl, y);
   const real_t eml = Err(y, ref_d, sd);
   if (Mpi::Root())
   {
      std::cout << "    " << pt << "diag: host A vs R " << eh << ", dev A vs R " << ed
                << ", Mloc dev SpMV " << em << ", Mloc host loop " << eml << "\n";
   }
}

// Review B1 (hypre-free reference, np 1 only): both operators build kappa K
// through ParallelAssemble (a hypre RAP, on the GPU under -d cuda) and use it
// in R, so R(x) - R(0) does not tell a wrong K from a wrong mass part. Here
// Aref = P^T (K_l + M_l) P and Kref = P^T K_l P are formed on the host from the
// legacy local SparseMatrix (mfem::RAP, mfem::Add; P is the identity when
// conforming, else the diag block of Dof_TrueDof_Matrix read on the host), and
// compared entry by entry with the diag blocks of host A, device A, host K and
// device K (all read on the host; no offd at np 1). Also printed: nnz, rows
// whose first entry is not the diagonal, and the first differing entries.
static void EntryCompare(const std::string &what, const SparseMatrix &ref,
                         const SparseMatrix &d, real_t &worst)
{
   const int *Ir = ref.HostReadI(), *Jr = ref.HostReadJ();
   const real_t *ar = ref.HostReadData();
   const int *Id = d.HostReadI(), *Jd = d.HostReadJ();
   const real_t *ad = d.HostReadData();
   const int nr = ref.Height();
   real_t amax = 0.0;
   for (int k = 0; k < Ir[nr]; k++) { amax = std::max(amax, std::abs(ar[k])); }
   int not_diag_first = 0, shown = 0, missing = 0, extra = 0;
   real_t e = 0.0;
   for (int i = 0; i < nr; i++)
   {
      if (Id[i] < Id[i + 1] && Jd[Id[i]] != i) { not_diag_first++; }
      std::map<int, real_t> row;
      for (int k = Ir[i]; k < Ir[i + 1]; k++) { row[Jr[k]] += ar[k]; }
      std::map<int, real_t> hrow;
      for (int k = Id[i]; k < Id[i + 1]; k++) { hrow[Jd[k]] += ad[k]; }
      for (auto &kv : hrow)
      {
         if (!row.count(kv.first))
         {
            if (kv.second != 0.0) { extra++; }
            row[kv.first] = 0.0;
         }
      }
      for (auto &kv : row)
      {
         auto it = hrow.find(kv.first);
         if (it == hrow.end() && kv.second != 0.0) { missing++; }
         const real_t hv = it == hrow.end() ? 0.0 : it->second;
         const real_t de = std::abs(hv - kv.second) / amax;
         e = std::max(e, de);
         if (de > 1e-12 && shown < 10)
         {
            shown++;
            std::cout << "      " << what << " (" << i << ", " << kv.first << "): ref "
                      << kv.second << ", got " << hv << "\n";
         }
      }
   }
   std::cout << "      " << what << ": nnz ref " << Ir[nr] << ", got " << Id[nr]
             << ", ref entries absent " << missing << ", extra nonzero entries " << extra
             << ", rows not diagonal-first "
             << not_diag_first << ", max entry diff / max|ref| " << e << "\n";
   worst = std::max(worst, e);
}

static void EntryCompare(const std::string &what, const SparseMatrix &ref,
                         const HypreParMatrix &H, real_t &worst)
{
   SparseMatrix d;
   const_cast<HypreParMatrix &>(H).GetDiag(d);
   EntryCompare(what, ref, d, worst);
}

// max |H x - ref x| / max |ref x|, ref x by a host loop (np 1)
static real_t MatvecVsRef(const SparseMatrix &ref, const HypreParMatrix &H, int seed)
{
   const int n = ref.Height();
   Vector x(n), y(n);
   x.UseDevice(true); y.UseDevice(true);
   x.Randomize(seed);
   H.Mult(x, y);
   const int *I = ref.HostReadI(), *J = ref.HostReadJ();
   const real_t *a = ref.HostReadData();
   const real_t *xh = x.HostRead(), *yh = y.HostRead();
   real_t dm = 0.0, rm = 0.0;
   for (int i = 0; i < n; i++)
   {
      real_t s = 0.0;
      for (int k = I[i]; k < I[i + 1]; k++) { s += a[k] * xh[J[k]]; }
      dm = std::max(dm, std::abs(yh[i] - s));
      rm = std::max(rm, std::abs(s));
   }
   return rm > 0.0 ? dm / rm : dm;
}

static void HypreFreeReference(const std::string &pt, ParFiniteElementSpace &S,
                               const PhaseFieldModel &pf, const IntegrationRule &ir,
                               const ParGridFunction &D, const QsDamageOperator &host,
                               const DeviceDamageOperator &dev)
{
   if (Mpi::WorldSize() != 1) { return; }
   ConstantCoefficient kappa(pf.DiffusionCoefficient());
   DrivingCoefficient react(pf, D, DrivingCoefficient::Kind::SourceDerivative0);
   ParBilinearForm k(&S), m(&S);
   auto *di = new DiffusionIntegrator(kappa);
   di->SetIntRule(&ir);
   k.AddDomainIntegrator(di);
   auto *mi = new MassIntegrator(react);
   mi->SetIntRule(&ir);
   m.AddDomainIntegrator(mi);
   k.Assemble(); k.Finalize();
   m.Assemble(); m.Finalize();
   std::unique_ptr<SparseMatrix> KM(Add(k.SpMat(), m.SpMat()));
   std::unique_ptr<SparseMatrix> Aref, Kref;
   if (S.Conforming())
   {
      Aref.reset(new SparseMatrix(*KM));
      Kref.reset(new SparseMatrix(k.SpMat()));
   }
   else
   {
      SparseMatrix P;
      S.Dof_TrueDof_Matrix()->GetDiag(P);
      Aref.reset(RAP(P, *KM, P));
      Kref.reset(RAP(P, k.SpMat(), P));
   }
   real_t wa = 0.0, wk = 0.0;
   std::cout << "    " << pt << "hypre-free reference (np 1):\n";
   EntryCompare("host K", *Kref, host.DiffusionMatrix(), wk);
   EntryCompare("dev K", *Kref, dev.DiffusionMatrix(), wk);
   EntryCompare("host A", *Aref, host.A(), wa);
   EntryCompare("dev A", *Aref, dev.A(), wa);
   EntryCompare("dev local matrix vs K_l + M_l", *KM, dev.LocalMatrix(), wa);
   const real_t mk = std::max(MatvecVsRef(*Kref, host.DiffusionMatrix(), 81),
                              MatvecVsRef(*Kref, dev.DiffusionMatrix(), 81));
   const real_t ma = std::max(MatvecVsRef(*Aref, host.A(), 82),
                              MatvecVsRef(*Aref, dev.A(), 82));
   std::cout << "      matvec vs reference: K x (host, dev) " << mk << ", A x (host, dev) "
             << ma << "\n";
   wk = std::max(wk, mk);
   wa = std::max(wa, ma);
   TEST_ASSERT(wk <= 1e-13, pt + "host and device K = hypre-free reference to 1e-13 (np 1)");
   TEST_ASSERT(wa <= 1e-13, pt + "host and device A = hypre-free reference to 1e-13 (np 1)");
}

static void Case(const std::string &name, Mesh &serial, bool nc)
{
   if (nc)
   {
      serial.EnsureNCMesh();
      Array<int> refs;
      for (int e = 0; e < serial.GetNE(); e += 3) { refs.Append(e); }
      serial.GeneralRefinement(refs);
   }
   ParMesh mesh(MPI_COMM_WORLD, serial);
   const int dim = mesh.Dimension();
   H1_FECollection h1(1, dim);
   L2_FECollection l2(0, dim);
   ParFiniteElementSpace S(&mesh, &h1), L(&mesh, &l2);
   const IntegrationRule &ir = IntRules.Get(mesh.GetTypicalElementGeometry(), 2);
   const int n = S.GetTrueVSize();
   PhaseFieldModel pf;
   pf.Gc = 2720.57;
   pf.l = 6e-4;
   pf.deg.p = 2.0;
   pf.deg.eta = 1e-6;
   for (CrackModel m : {CrackModel::AT1, CrackModel::AT2})
   {
      pf.crack.model = m;
      const std::string tag = name + (m == CrackModel::AT1 ? " AT1: " : " AT2: ");
      QsDamageOperator host(S, pf, &ir);
      DeviceDamageOperator dev(S, pf, ir);
      ParGridFunction D(&L);
      Vector x(n), y0(n), y1(n), r0(n), r1(n), g0, g1;
      x.UseDevice(true); y0.UseDevice(true); y1.UseDevice(true); r0.UseDevice(true); r1.UseDevice(true);
      for (int pass = 0; pass < 2; pass++)
      {
         const real_t f = pass == 0 ? 1.0 : 3.0;
         FunctionCoefficient Df([f](const Vector &p)
         { return 1e6 * f * (0.5 + 80.0 * p(0) + 30.0 * p(1) * p(1) * 1e2); });
         D.ProjectCoefficient(Df);
         host.Assemble(D);
         dev.Assemble(D);
         const std::string pt = tag + (pass == 0 ? "assembly 1, " : "assembly 2, ");
         Diagnose(pt, S, host, D, dev, 71 + pass);
         HypreFreeReference(pt, S, pf, ir, D, host, dev);
         real_t worst = 0.0;
         for (int s = 1; s <= 3; s++)
         {
            x.Randomize(s + 10 * pass);
            host.A().Mult(x, y0);
            dev.A().Mult(x, y1);
            worst = std::max(worst, RelDiff(y1, y0));
         }
         host.A().GetDiag(g0);
         dev.A().GetDiag(g1);
         worst = std::max(worst, RelDiff(g1, g0));
         TEST_ASSERT(worst <= 1e-14, pt + "A x and diag(A) = host path to 1e-14");
         std::cout << "    " << pt << "A: " << worst << "\n";
         const real_t db = RelDiff(dev.b(), host.b());
         TEST_ASSERT(db <= 1e-14, pt + "b = host path to 1e-14");
         std::cout << "    " << pt << "b: " << db << "\n";
         x.Randomize(31 + pass);
         x *= 0.9;
         host.Residual(x, D, r0);
         dev.Residual(x, D, r1);
         const real_t dr = RelDiff(r1, r0);
         TEST_ASSERT(dr <= 1e-14, pt + "Residual = host path to 1e-14");
         std::cout << "    " << pt << "Residual: " << dr << "\n";
      }
      // R7: column elimination on the device-built pattern
      Array<int> list;
      {
         Vector xr(n);
         xr.Randomize(5);
         xr.HostRead();
         for (int i = 0; i < n; i++) { if (xr(i) < 0.3) { list.Append(i); } }
      }
      HypreParMatrix E1(host.A()), E2(dev.A());
      std::unique_ptr<HypreParMatrix> Ae(E1.EliminateRowsCols(list));
      E2.EliminateBC(list, Operator::DIAG_ONE);
      real_t worst = 0.0;
      for (int s = 1; s <= 3; s++)
      {
         x.Randomize(40 + s);
         E1.Mult(x, y0);
         E2.Mult(x, y1);
         worst = std::max(worst, RelDiff(y1, y0));
      }
      E1.GetDiag(g0);
      E2.GetDiag(g1);
      worst = std::max(worst, RelDiff(g1, g0));
      TEST_ASSERT(worst <= 1e-14, tag + "EliminateBC(device A) = EliminateRowsCols(host A) to 1e-14");
      std::cout << "    " << tag << "eliminated: " << worst << "\n";
   }
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   Device device(argc > 1 ? argv[1] : "cpu");
   if (argc > 2 && std::string(argv[2]) == "hypre-host")
   {
#if MFEM_HYPRE_VERSION >= 22100
      HYPRE_SetMemoryLocation(HYPRE_MEMORY_HOST);
      HYPRE_SetExecutionPolicy(HYPRE_EXEC_HOST);
      if (Mpi::Root()) { std::cout << "hypre-host: hypre memory and execution set to the host\n"; }
#else
      MFEM_ABORT("hypre-host needs hypre >= 2.21");
#endif
   }
   if (Mpi::Root())
   {
      device.Print();
      // G2 risk R8: with the CUDA hypre build, -d cpu must run hypre on the
      // host (and so the CPU BoomerAMG options), -d cuda on the GPU.
      std::cout << "hypre on the GPU: " << (HypreUsingGPU() ? "yes" : "no")
                << ", hypre " << HYPRE_RELEASE_VERSION << "\n";
   }
   {
      Mesh m = Mesh::MakeCartesian2D(16, 12, Element::TRIANGLE, true, 1e-2, 1e-2);
      Case("P1 tri", m, false);
   }
   {
      Mesh m = Mesh::MakeCartesian2D(16, 12, Element::QUADRILATERAL, true, 1e-2, 1e-2);
      Case("Q1 quad", m, false);
   }
   {
      Mesh m = Mesh::MakeCartesian3D(6, 5, 4, Element::TETRAHEDRON, 1e-2, 1e-2, 1e-2);
      Case("P1 tet", m, false);
   }
   {
      Mesh m = Mesh::MakeCartesian2D(12, 8, Element::QUADRILATERAL, true, 1e-2, 1e-2);
      Case("Q1 quad NC", m, true);
   }
   return TestSummary("test_device_damage");
}
