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

#include "mfem.hpp"
#include "../test_framework.hpp"
#include "../../domain/qs_damage_operator.hpp"
#include "../../domain/device_damage_operator.hpp"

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
   if (Mpi::Root())
   {
      device.Print();
      // G2 risk R8: with the CUDA hypre build, -d cpu must run hypre on the
      // host (and so the CPU BoomerAMG options), -d cuda on the GPU.
      std::cout << "hypre on the GPU: " << (HypreUsingGPU() ? "yes" : "no") << "\n";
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
