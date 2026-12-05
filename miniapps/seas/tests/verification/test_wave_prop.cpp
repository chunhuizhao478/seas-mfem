// Copyright (c) 2010-2025, Lawrence Livermore National Security, LLC.
//
// test_wave_prop.cpp — gates of the fault-free wave driver (wave plan rev7,
// phases W1 and W2).  A helper with five modes; tests/verification/run_wave_prop_gates.sh
// runs them with seas_wave_prop_driver.
//
//   --write-mesh PATH [--n N] [--half-width L]
//       a box [-L, L] x [-L, L] x [-L, 0] of 2N x 2N x N hexahedra, 24
//       tetrahedra each, as an MFEM mesh file.  Boundary attribute 1 on the
//       top face z = 0 (free surface), 5 on the other five faces (absorbing):
//       the tags of the SeisSol mesh of the same problem.  One rank.
//
//   --reference --config DECK --steps N --dump PATH [--matrix-free 0|1]
//               [--mesh PATH] [--order P]
//       the hand loop of test_nitsche_p3 (TestVerletPin: NewmarkSolver::Step
//       with beta = 0, gamma = 1/2, operation for operation) on an operator
//       this program builds itself.  It does not use the driver's deck
//       loader (wave/wave_deck.hpp): it reads the few numbers it needs
//       straight from the deck, and holds its own copy of the constants C(p).
//       Writes each rank's U and Udot to PATH.r<rank>, as the driver's
//       --dump-final.  Host only.  It follows the deck's kv_eta (default
//       scaling) and its layered material ([[material_profile.layer]]).
//       Without [initial_condition] it starts from rest.  [[source.point]]
//       tables are read here key by key and given to the operator.
//
//   --source-checks --mesh PATH --order P [--dump-load PATH]
//       gates U1 to U3 of the point-source load (domain/point_source_load.hpp;
//       theory docs/features/cvmsi-wave/theory/point-source.md, T5 and T6).
//       Four sources with a general symmetric tensor: at the centroid of an
//       element, of an inner face, at the midpoint of an inner edge and at an
//       inner vertex, each picked from the mesh's own tables.
//         U3  the number of elements holding each source equals the count
//             from the mesh's tables (element, face, edge, vertex lists);
//         U1  |sum_a b_a| <= 1e-12 |M| / h (h: the shortest edge);
//         U2  |sum_a b_a (x_a - x_s)^T - M| <= 1e-12 |M|;
//         and the Brune function against its plain formula in long double.
//       --dump-load PATH writes this rank's non-zero entries of the four load
//       vectors to PATH.r<rank>: source, element (its number in the mesh
//       file), component, node of the element, value.
//
//   --compare-load A NA B NB [--tol X]
//       the entries of A.r0 .. A.r<NA-1> against those of B.r0 .. B.r<NB-1>
//       (two runs of --dump-load on NA and NB ranks), matched by (source,
//       element, component, node): the same set, values equal to X relative
//       to the largest entry of the source (default 1e-13).  One rank.
//
//   --compare A B [--tol X]
//       A.r<rank> against B.r<rank> on every rank.  X = 0 (default): every
//       byte equal.  X > 0: ||A - B|| <= X ||A|| for U and for Udot (l2 over
//       all ranks).  Exit code 0 = pass.

#include "mfem.hpp"
#include "../../domain/nitsche_wave_operator.hpp"
#include "../../solver/nitsche_cfl.hpp"
#include "../../dynamic/heterogeneous_material.hpp"
#include "../../wave/wave_initial_field.hpp"
#include "../../domain/point_source_load.hpp"

#include <toml.hpp>

#include <cmath>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <tuple>
#include <string>
#include <vector>

using namespace mfem;
using namespace mfem::seas;

namespace
{

// this test's own copy (see the header)
const real_t kC[7] = {0.0, 0.113, 0.212, 0.282, 0.332, 0.367, 0.396};

std::string ArgStr(int argc, char *argv[], const char *flag, const std::string &def)
{
   for (int i = 1; i + 1 < argc; i++) { if (std::string(argv[i]) == flag) { return argv[i + 1]; } }
   return def;
}
bool HasFlag(int argc, char *argv[], const char *flag)
{
   for (int i = 1; i < argc; i++) { if (std::string(argv[i]) == flag) { return true; } }
   return false;
}
real_t Num(const toml::value &v)
{
   return v.is_floating() ? static_cast<real_t>(v.as_floating())
                          : static_cast<real_t>(v.as_integer());
}

void WriteDump(const std::string &path, int rank, const Vector &U, const Vector &V)
{
   const std::string fn = path + ".r" + std::to_string(rank);
   std::ofstream f(fn, std::ios::binary);
   MFEM_VERIFY(f.good(), "cannot open " << fn);
   const long long n = U.Size();
   f.write(reinterpret_cast<const char *>(&n), sizeof(n));
   f.write(reinterpret_cast<const char *>(U.HostRead()), sizeof(real_t) * n);
   f.write(reinterpret_cast<const char *>(V.HostRead()), sizeof(real_t) * n);
   MFEM_VERIFY(f.good(), "write to " << fn << " failed");
}

void ReadDump(const std::string &path, int rank, Vector &U, Vector &V)
{
   const std::string fn = path + ".r" + std::to_string(rank);
   std::ifstream f(fn, std::ios::binary);
   MFEM_VERIFY(f.good(), "cannot open " << fn);
   long long n = -1;
   f.read(reinterpret_cast<char *>(&n), sizeof(n));
   MFEM_VERIFY(f.good() && n >= 0, fn << ": bad header");
   U.SetSize(static_cast<int>(n));
   V.SetSize(static_cast<int>(n));
   f.read(reinterpret_cast<char *>(U.GetData()), sizeof(real_t) * n);
   f.read(reinterpret_cast<char *>(V.GetData()), sizeof(real_t) * n);
   MFEM_VERIFY(f.good(), fn << ": short file");
   f.peek();
   MFEM_VERIFY(f.eof(), fn << ": longer than its header says");
}

int WriteMesh(int argc, char *argv[])
{
   MFEM_VERIFY(Mpi::WorldSize() == 1, "--write-mesh runs on one rank");
   const std::string path = ArgStr(argc, argv, "--write-mesh", "");
   const int n = std::atoi(ArgStr(argc, argv, "--n", "2").c_str());
   const real_t L = std::atof(ArgStr(argc, argv, "--half-width", "30000").c_str());
   MFEM_VERIFY(n >= 1 && L > 0.0, "--n N needs N >= 1 and --half-width L needs L > 0");
   Mesh mesh = Mesh::MakeCartesian3DWith24TetsPerHex(2 * n, 2 * n, n, 2 * L, 2 * L, L);
   for (int v = 0; v < mesh.GetNV(); v++)
   {
      real_t *c = mesh.GetVertex(v);
      c[0] -= L; c[1] -= L; c[2] -= L;
   }
   long ntop = 0;
   for (int b = 0; b < mesh.GetNBE(); b++)
   {
      Array<int> bv;
      mesh.GetBdrElementVertices(b, bv);
      bool top = true;
      for (int i = 0; i < bv.Size(); i++) { top = top && std::abs(mesh.GetVertex(bv[i])[2]) < 1e-9 * L; }
      mesh.SetBdrAttribute(b, top ? 1 : 5);
      ntop += top;
   }
   mesh.SetAttributes();
   // 2N x 2N squares on the top face, 4 triangles each
   MFEM_VERIFY(ntop == 16L * n * n, "top faces: " << ntop << ", expected " << 16L * n * n);
   std::ofstream f(path);
   MFEM_VERIFY(f.good(), "cannot open " << path);
   f.precision(17);
   mesh.Print(f);
   std::cout << "wrote " << path << ": " << mesh.GetNE() << " tets, " << ntop
             << " free-surface faces (attr 1), " << mesh.GetNBE() - ntop
             << " absorbing faces (attr 5)\n";
   return 0;
}

int Reference(int argc, char *argv[])
{
   const int rank = Mpi::WorldRank();
   const std::string deck = ArgStr(argc, argv, "--config", "");
   const std::string dump = ArgStr(argc, argv, "--dump", "");
   const long steps = std::atol(ArgStr(argc, argv, "--steps", "0").c_str());
   const int matrix_free = std::atoi(ArgStr(argc, argv, "--matrix-free", "1").c_str());
   MFEM_VERIFY(!deck.empty() && !dump.empty() && steps > 0,
               "--reference needs --config DECK --steps N --dump PATH");
   const toml::value root = toml::parse(deck);
   const std::string mesh_path = ArgStr(argc, argv, "--mesh", root.at("mesh").at("path").as_string());
   const int p = std::atoi(ArgStr(argc, argv, "--order", std::to_string(
                                     root.at("mesh").at("order").as_integer())).c_str());
   MFEM_VERIFY(p >= 1 && p <= 6, "order " << p << ": expected 1 to 6");
   const toml::value &m = root.at("material_constant_fallback");
   const toml::value &num = root.at("numerics");
   MFEM_VERIFY(!num.contains("penalty_factor"), "--reference: default penalty only");
   const real_t kv_eta = num.contains("kv_eta") ? Num(num.at("kv_eta")) : 0.0;
   // the material: constant, or the layers of [[material_profile.layer]]
   // read here key by key (not through the driver's deck loader)
   std::unique_ptr<DepthProfile1DMaterial> layered;
   MaterialField material = MaterialField::MakeConstant(Num(m.at("lambda")), Num(m.at("mu")),
                                                        Num(m.at("rho")));
   if (root.contains("material"))
   {
      MFEM_VERIFY(std::string(root.at("material").at("kind").as_string()) == "depth_profile_1d",
                  "--reference: constant or depth_profile_1d material only");
      std::vector<DepthProfileLayer> layers;
      for (const auto &l : root.at("material_profile").at("layer").as_array())
      {
         DepthProfileLayer L;
         L.depth_top_m = Num(l.at("depth_top_m"));
         L.depth_bot_m = Num(l.at("depth_bot_m"));
         L.vp_ms = Num(l.at("vp_ms"));
         L.vs_ms = Num(l.at("vs_ms"));
         L.rho_kgm3 = Num(l.at("rho_kgm3"));
         L.interp = l.at("interp").as_string();
         layers.push_back(L);
      }
      const std::string axis = root.at("material").at("depth_axis").as_string();
      layered = MakeDepthProfile1DMaterial(layers, axis[0]);
      material = layered->field;
   }
   const real_t cfl = Num(root.at("numerics").at("cfl"));
   const real_t dt_max = Num(root.at("time").at("dt_max"));
   const bool has_ic = root.contains("initial_condition");
   real_t amp[3] = {0.0, 0.0, 0.0};
   if (has_ic)
   {
      for (int c = 0; c < 3; c++) { amp[c] = Num(root.at("initial_condition").at("amplitude_m").at(c)); }
   }
   // the sources, read here key by key (not through wave/wave_deck.hpp)
   std::vector<PointSourceSpec> specs;
   if (root.contains("source"))
   {
      for (const auto &sp : root.at("source").at("point").as_array())
      {
         PointSourceSpec s;
         for (int c = 0; c < 3; c++) { s.x[c] = Num(sp.at("x").at(c)); }
         for (int c = 0; c < 6; c++) { s.m[c] = Num(sp.at("moment_tensor").at(c)); }
         s.t0 = Num(sp.at("t0"));
         s.fc = Num(sp.at("f_c"));
         MFEM_VERIFY(std::string(sp.at("stf").as_string()) == "brune", "--reference: brune only");
         specs.push_back(s);
      }
   }

   Mesh smesh(mesh_path.c_str(), 1, 1);
   ParMesh pmesh(MPI_COMM_WORLD, smesh);
   BoundaryConfig bc;
   for (const auto &a : root.at("boundary").at("natural_attrs").as_array())
   { bc.natural_attrs.insert(static_cast<int>(a.as_integer())); }
   for (const auto &a : root.at("boundary").at("absorbing_attrs").as_array())
   { bc.absorbing_attrs.insert(static_cast<int>(a.as_integer())); }
   bc.fault_attr = 99;   // on no face of the box mesh
   NitscheWaveOperator op(pmesh, p, material, bc);
   const real_t dt = std::min(ComputeMaxDt(op.Sample(), pmesh, p, cfl * kC[p]), dt_max);
   op.SetTimeStep(dt);
   if (kv_eta > 0.0)
   {
      op.SetKelvinVoigt(kv_eta, NitscheWaveOperator::KVScale::Node, -1.0,
                        NitscheWaveOperator::KVLength::Inscribed);
   }
   op.SetMatrixFree(matrix_free != 0);
   const int n = op.Height();
   std::unique_ptr<PointSourceLoad> sources;
   if (!specs.empty())
   {
      sources = std::make_unique<PointSourceLoad>(op.Elasticity().GetFESpace(), specs);
      op.SetPointSources(sources.get());
   }
   Vector x, v(n), a(n);
   if (has_ic) { ProjectBoxSine(op.Elasticity().GetFESpace(), amp, x); }
   else { x.SetSize(n); x = 0.0; }
   v = 0.0;

   // NewmarkSolver::Step (linalg/ode.cpp), beta = 0, gamma = 1/2, operation
   // for operation, as TestVerletPin of test_nitsche_p3
   const real_t beta = 0.0, gamma = 0.5;
   const real_t fac0 = 0.5 - beta, fac2 = 1.0 - gamma, fac3 = beta, fac4 = gamma;
   real_t t = 0.0;
   op.SetTime(t);
   op.Mult(x, v, a);
   for (long s = 0; s < steps; s++)
   {
      op.SetTime(t + dt);
      x.Add(dt, v);
      x.Add(fac0 * dt * dt, a);
      v.Add(fac2 * dt, a);
      op.SetTime(t + dt);
      op.ImplicitSolve(fac3 * dt * dt, fac4 * dt, x, v, a);
      x.Add(fac3 * dt * dt, a);
      v.Add(fac4 * dt, a);
      t += dt;
   }
   WriteDump(dump, rank, x, v);
   const real_t nu = std::sqrt(InnerProduct(MPI_COMM_WORLD, x, x));
   const real_t nv = std::sqrt(InnerProduct(MPI_COMM_WORLD, v, v));
   if (rank == 0)
   {
      std::cout << std::setprecision(17) << "reference: p " << p << ", " << Mpi::WorldSize()
                << " rank(s), matrix-free " << matrix_free << ", kv_eta " << kv_eta
                << ", material " << (layered ? "layered" : "constant") << ", sources "
                << specs.size() << ", dt " << dt << " s, " << steps
                << " steps, t " << t << " |U| " << nu << " |Ud| " << nv << "\n";
   }
   return 0;
}

int Compare(int argc, char *argv[])
{
   const int rank = Mpi::WorldRank();
   std::string A, B;
   for (int i = 1; i + 2 < argc; i++)
   {
      if (std::string(argv[i]) == "--compare") { A = argv[i + 1]; B = argv[i + 2]; }
   }
   MFEM_VERIFY(!A.empty() && !B.empty(), "--compare A B");
   const real_t tol = std::atof(ArgStr(argc, argv, "--tol", "0").c_str());
   Vector Ua, Va, Ub, Vb;
   ReadDump(A, rank, Ua, Va);
   ReadDump(B, rank, Ub, Vb);
   long long cnt[3] = {Ua.Size() == Ub.Size() ? 0 : 1, 0, Ua.Size()};
   real_t sq[4] = {0.0, 0.0, 0.0, 0.0};   // |dU|^2, |U|^2, |dV|^2, |V|^2
   if (cnt[0] == 0)
   {
      for (int i = 0; i < Ua.Size(); i++)
      {
         cnt[1] += std::memcmp(&Ua(i), &Ub(i), sizeof(real_t)) != 0;
         cnt[1] += std::memcmp(&Va(i), &Vb(i), sizeof(real_t)) != 0;
         sq[0] += (Ua(i) - Ub(i)) * (Ua(i) - Ub(i));
         sq[1] += Ua(i) * Ua(i);
         sq[2] += (Va(i) - Vb(i)) * (Va(i) - Vb(i));
         sq[3] += Va(i) * Va(i);
      }
   }
   MPI_Allreduce(MPI_IN_PLACE, cnt, 3, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
   MPI_Allreduce(MPI_IN_PLACE, sq, 4, MPITypeMap<real_t>::mpi_type, MPI_SUM, MPI_COMM_WORLD);
   bool pass = cnt[0] == 0 && cnt[2] > 0 && sq[1] > 0.0 && sq[3] > 0.0;
   const real_t ru = std::sqrt(sq[0] / sq[1]), rv = std::sqrt(sq[2] / sq[3]);
   if (tol == 0.0) { pass = pass && cnt[1] == 0; }
   else { pass = pass && ru <= tol && rv <= tol; }
   if (rank == 0)
   {
      std::cout << std::setprecision(6) << "compare " << A << " " << B << " on "
                << Mpi::WorldSize() << " rank(s): " << cnt[2] << " dofs, |U| " << std::sqrt(sq[1])
                << " |Ud| " << std::sqrt(sq[3]) << ", differing values " << cnt[1]
                << " of " << 2 * cnt[2] << ", relative difference U " << ru << " Ud " << rv
                << (tol == 0.0 ? " (needs: every byte equal, nonzero fields)"
                               : " (needs: both <= " + ArgStr(argc, argv, "--tol", "") + ")")
                << ": " << (pass ? "PASS" : "FAIL") << "\n";
   }
   return pass ? 0 : 1;
}

// ---------------------------------------------------------------- sources
// Four test points from the tables of the serial mesh, with the number of
// elements that touch each (the independent count of gate U3).
struct TestPoint { const char *what; real_t x[3]; int count; };

std::vector<TestPoint> PickTestPoints(Mesh &mesh)
{
   std::vector<TestPoint> pts;
   const int ne = mesh.GetNE();
   auto add = [&](const char *what, const Array<int> &verts, int count)
   {
      TestPoint tp;
      tp.what = what;
      tp.count = count;
      for (int d = 0; d < 3; d++)
      {
         tp.x[d] = 0.0;
         for (int i = 0; i < verts.Size(); i++) { tp.x[d] += mesh.GetVertex(verts[i])[d]; }
         tp.x[d] /= verts.Size();
      }
      pts.push_back(tp);
   };
   // vertices on the boundary
   std::set<int> bdr_vert;
   for (int b = 0; b < mesh.GetNBE(); b++)
   {
      Array<int> bv;
      mesh.GetBdrElementVertices(b, bv);
      for (int i = 0; i < bv.Size(); i++) { bdr_vert.insert(bv[i]); }
   }
   // elements per vertex, from the element lists
   std::vector<std::set<int>> v2e(mesh.GetNV());
   for (int e = 0; e < ne; e++)
   {
      Array<int> ev;
      mesh.GetElementVertices(e, ev);
      for (int i = 0; i < 4; i++) { v2e[ev[i]].insert(e); }
   }
   auto elements_with = [&](const Array<int> &verts)
   {
      int n = 0;
      for (int e : v2e[verts[0]])
      {
         bool all = true;
         for (int i = 1; i < verts.Size(); i++) { all = all && v2e[verts[i]].count(e) > 0; }
         n += all;
      }
      return n;
   };
   // 1. the centroid of an element in the middle of the list
   {
      Array<int> ev;
      mesh.GetElementVertices(ne / 2, ev);
      add("element centroid", ev, 1);
   }
   // 2. the centroid of an inner face
   for (int f = mesh.GetNumFaces() / 2; f < mesh.GetNumFaces(); f++)
   {
      if (!mesh.FaceIsInterior(f)) { continue; }
      Array<int> fv;
      mesh.GetFaceVertices(f, fv);
      add("inner face centroid", fv, elements_with(fv));
      MFEM_VERIFY(pts.back().count == 2, "an inner face touches 2 elements");
      break;
   }
   // 3. the midpoint of an edge with both ends off the boundary
   for (int ed = mesh.GetNEdges() / 2; ed < mesh.GetNEdges(); ed++)
   {
      Array<int> edv;
      mesh.GetEdgeVertices(ed, edv);
      if (bdr_vert.count(edv[0]) || bdr_vert.count(edv[1])) { continue; }
      add("inner edge midpoint", edv, elements_with(edv));
      break;
   }
   // 4. a vertex off the boundary with the most elements
   {
      int best = -1;
      for (int v = 0; v < mesh.GetNV(); v++)
      {
         if (bdr_vert.count(v)) { continue; }
         if (best < 0 || v2e[v].size() > v2e[best].size()) { best = v; }
      }
      MFEM_VERIFY(best >= 0, "the mesh has no inner vertex");
      Array<int> one(1);
      one[0] = best;
      add("inner vertex", one, static_cast<int>(v2e[best].size()));
   }
   MFEM_VERIFY(pts.size() == 4, "the mesh has no inner edge");
   return pts;
}

int SourceChecks(int argc, char *argv[])
{
   const int rank = Mpi::WorldRank();
   const std::string mesh_path = ArgStr(argc, argv, "--mesh", "");
   const int p = std::atoi(ArgStr(argc, argv, "--order", "0").c_str());
   const std::string dump = ArgStr(argc, argv, "--dump-load", "");
   MFEM_VERIFY(!mesh_path.empty() && p >= 1 && p <= 6, "--source-checks needs --mesh PATH --order P");
   Mesh smesh(mesh_path.c_str(), 1, 1);
   std::vector<TestPoint> pts = PickTestPoints(smesh);
   real_t hmin = 1e300;
   for (int ed = 0; ed < smesh.GetNEdges(); ed++)
   {
      Array<int> edv;
      smesh.GetEdgeVertices(ed, edv);
      const real_t *a = smesh.GetVertex(edv[0]), *b = smesh.GetVertex(edv[1]);
      hmin = std::min(hmin, std::sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1])
                                      + (a[2] - b[2]) * (a[2] - b[2])));
   }
   // the cut is made here so that each local element is known by its number
   // in the mesh file (local elements keep the file's order)
   int *part = smesh.GeneratePartitioning(Mpi::WorldSize());
   ParMesh pmesh(MPI_COMM_WORLD, smesh, part);
   std::vector<int> file_elem;
   for (int e = 0; e < smesh.GetNE(); e++) { if (part[e] == rank) { file_elem.push_back(e); } }
   delete [] part;
   MFEM_VERIFY(static_cast<int>(file_elem.size()) == pmesh.GetNE(), "local element count");
   for (int e = 0; e < pmesh.GetNE(); e++)
   {
      Vector c0(3), c1(3);
      pmesh.GetElementCenter(e, c0);
      smesh.GetElementCenter(file_elem[e], c1);
      c0 -= c1;
      MFEM_VERIFY(c0.Normlinf() == 0.0, "local element " << e << " is not element "
                  << file_elem[e] << " of the mesh file");
   }
   BoundaryConfig bc;
   for (int i = 0; i < pmesh.bdr_attributes.Size(); i++)
   {
      if (pmesh.bdr_attributes[i] == 1) { bc.natural_attrs.insert(1); }
      else { bc.absorbing_attrs.insert(pmesh.bdr_attributes[i]); }
   }
   bc.fault_attr = 99;
   MaterialField material = MaterialField::MakeConstant(32.03812032e9, 32.03812032e9, 2670.0);
   NitscheWaveOperator op(pmesh, p, material, bc);
   ParFiniteElementSpace &fes = op.Elasticity().GetFESpace();

   // a general symmetric tensor (not a double couple: the trace is not zero),
   // a different one per source
   std::vector<PointSourceSpec> specs;
   for (size_t k = 0; k < pts.size(); k++)
   {
      PointSourceSpec s;
      for (int d = 0; d < 3; d++) { s.x[d] = pts[k].x[d]; }
      const real_t base[6] = {1.3e16, -0.7e16, 0.4e16, 2.1e16, -1.6e16, 0.9e16};
      for (int c = 0; c < 6; c++) { s.m[c] = base[(c + k) % 6] * (1.0 + 0.25 * k); }
      s.t0 = 0.0;
      s.fc = 1.0;
      specs.push_back(s);
   }
   PointSourceLoad load(fes, specs);

   // node coordinates in the layout of the space
   ParGridFunction X(&fes);
   VectorFunctionCoefficient xcoef(3, [](const Vector &x, Vector &y) { y = x; });
   X.ProjectCoefficient(xcoef);

   int fail = 0;
   auto check = [&](bool ok, const std::string &what)
   {
      if (rank == 0) { std::cout << (ok ? "PASS " : "FAIL ") << what << "\n"; }
      fail += !ok;
   };
   const int nd = fes.GetNDofs();
   Vector b;
   std::ofstream fd;
   if (!dump.empty())
   {
      fd.open(dump + ".r" + std::to_string(rank));
      MFEM_VERIFY(fd.good(), "--dump-load: cannot open " << dump << ".r" << rank);
      fd << std::setprecision(17);
   }
   for (int k = 0; k < load.NumSources(); k++)
   {
      real_t M[3][3];
      PointSourceLoad::Tensor(specs[k].m, M);
      real_t normM = 0.0;
      for (int i = 0; i < 3; i++) { for (int j = 0; j < 3; j++) { normM += M[i][j] * M[i][j]; } }
      normM = std::sqrt(normM);
      load.SourceVector(k, b);
      real_t sums[12];   // net force (3), first moment (9)
      for (real_t &s : sums) { s = 0.0; }
      for (int a = 0; a < nd; a++)
      {
         for (int i = 0; i < 3; i++)
         {
            const real_t bi = b(fes.DofToVDof(a, i));
            sums[i] += bi;
            for (int kk = 0; kk < 3; kk++)
            {
               sums[3 + 3 * i + kk] += bi * (X(fes.DofToVDof(a, kk)) - specs[k].x[kk]);
            }
         }
      }
      MPI_Allreduce(MPI_IN_PLACE, sums, 12, MPITypeMap<real_t>::mpi_type, MPI_SUM, MPI_COMM_WORLD);
      const real_t net = std::sqrt(sums[0] * sums[0] + sums[1] * sums[1] + sums[2] * sums[2]);
      real_t dm = 0.0;
      for (int i = 0; i < 3; i++)
      {
         for (int j = 0; j < 3; j++)
         {
            const real_t d = sums[3 + 3 * i + j] - M[i][j];
            dm += d * d;
         }
      }
      dm = std::sqrt(dm);
      std::ostringstream w3, w1, w2;
      w3 << "U3 p" << p << " " << pts[k].what << ": held by " << load.NumCopies(k)
         << " element(s), the mesh tables say " << pts[k].count;
      check(load.NumCopies(k) == pts[k].count, w3.str());
      w1 << std::setprecision(3) << "U1 p" << p << " " << pts[k].what << ": |sum b| = " << net
         << " N, |M|/h = " << normM / hmin << " N, ratio " << net / (normM / hmin)
         << " (needs <= 1e-12)";
      check(net <= 1e-12 * normM / hmin, w1.str());
      w2 << std::setprecision(3) << "U2 p" << p << " " << pts[k].what
         << ": |sum b (x - x_s)^T - M| / |M| = " << dm / normM << " (needs <= 1e-12)";
      check(dm <= 1e-12 * normM, w2.str());
      if (fd.is_open())
      {
         Array<int> vdofs;
         for (int e = 0; e < pmesh.GetNE(); e++)
         {
            fes.GetElementVDofs(e, vdofs);
            const int nde = vdofs.Size() / 3;
            for (int i = 0; i < 3; i++)
            {
               for (int a = 0; a < nde; a++)
               {
                  const real_t v = b(vdofs[i * nde + a]);
                  if (v != 0.0)
                  {
                     fd << k << " " << file_elem[e] << " " << i << " " << a
                        << " " << v << "\n";
                  }
               }
            }
         }
      }
   }
   // the Brune function: against its plain formula in long double (which
   // keeps 19 digits, so about 1e-19 / s of relative error), and for very
   // small w against the first three terms of its series
   {
      real_t worst = 0.0, worst_small = 0.0;
      for (real_t fc : {0.1, 0.724, 3.0})
      {
         for (real_t tau : {1e-3, 0.01, 0.05, 0.3, 1.0, 4.0, 40.0})
         {
            const long double w = 2.0L * 3.14159265358979323846264338327950288L * fc * tau;
            const long double ref = 1.0L - (1.0L + w) * std::exp(-w);
            worst = std::max(worst, static_cast<real_t>(
                                std::abs((PointSourceLoad::Brune(tau, fc) - ref) / ref)));
         }
         for (real_t tau : {1e-9, 1e-7, 1e-5})
         {
            const real_t w = 2.0 * M_PI * fc * tau;
            const real_t ref = 0.5 * w * w * (1.0 - 2.0 * w / 3.0 + 0.25 * w * w);
            worst_small = std::max(worst_small, std::abs(PointSourceLoad::Brune(tau, fc) / ref - 1.0));
         }
      }
      std::ostringstream wb;
      wb << std::setprecision(3) << "Brune function: largest relative difference from the plain "
         "formula in long double " << worst << " (w from 6e-4 to 750; needs <= 1e-12), from the "
         "series' first terms at w below 2e-4 " << worst_small << " (needs <= 1e-11); zero at tau <= 0";
      check(worst <= 1e-12 && worst_small <= 1e-11 && PointSourceLoad::Brune(0.0, 1.0) == 0.0
            && PointSourceLoad::Brune(-1.0, 1.0) == 0.0, wb.str());
   }
   return fail ? 1 : 0;
}

int CompareLoad(int argc, char *argv[])
{
   MFEM_VERIFY(Mpi::WorldSize() == 1, "--compare-load runs on one rank");
   std::string A, B;
   int na = 0, nb = 0;
   for (int i = 1; i + 4 < argc; i++)
   {
      if (std::string(argv[i]) == "--compare-load")
      {
         A = argv[i + 1]; na = std::atoi(argv[i + 2]); B = argv[i + 3]; nb = std::atoi(argv[i + 4]);
      }
   }
   MFEM_VERIFY(na >= 1 && nb >= 1, "--compare-load A NA B NB");
   const real_t tol = std::atof(ArgStr(argc, argv, "--tol", "1e-13").c_str());
   using Key = std::tuple<int, long long, int, int>;
   auto read = [](const std::string &path, int n)
   {
      std::map<Key, real_t> m;
      for (int r = 0; r < n; r++)
      {
         std::ifstream f(path + ".r" + std::to_string(r));
         MFEM_VERIFY(f.good(), "cannot open " << path << ".r" << r);
         int k, c, a;
         long long e;
         real_t v;
         while (f >> k >> e >> c >> a >> v)
         {
            MFEM_VERIFY(m.emplace(Key(k, e, c, a), v).second, path << ": an entry is there twice");
         }
      }
      return m;
   };
   const std::map<Key, real_t> ma = read(A, na), mb = read(B, nb);
   std::map<int, real_t> vmax;
   for (const auto &kv : ma) { vmax[std::get<0>(kv.first)] = std::max(vmax[std::get<0>(kv.first)], std::abs(kv.second)); }
   long missing = 0;
   real_t worst = 0.0;
   for (const auto &kv : ma)
   {
      const auto it = mb.find(kv.first);
      if (it == mb.end()) { missing++; continue; }
      worst = std::max(worst, std::abs(kv.second - it->second) / vmax[std::get<0>(kv.first)]);
   }
   for (const auto &kv : mb) { missing += ma.count(kv.first) == 0; }
   const bool ok = missing == 0 && worst <= tol && !ma.empty();
   std::cout << std::setprecision(3) << "compare-load " << A << " (" << na << " rank(s)) " << B
             << " (" << nb << " rank(s)): " << ma.size() << " and " << mb.size() << " entries, "
             << missing << " without a partner, largest relative difference " << worst
             << " (needs <= " << tol << "): " << (ok ? "PASS" : "FAIL") << "\n";
   return ok ? 0 : 1;
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   if (HasFlag(argc, argv, "--write-mesh")) { return WriteMesh(argc, argv); }
   if (HasFlag(argc, argv, "--reference")) { return Reference(argc, argv); }
   if (HasFlag(argc, argv, "--compare")) { return Compare(argc, argv); }
   if (HasFlag(argc, argv, "--source-checks")) { return SourceChecks(argc, argv); }
   if (HasFlag(argc, argv, "--compare-load")) { return CompareLoad(argc, argv); }
   if (Mpi::WorldRank() == 0)
   {
      std::cerr << "usage: seas_test_wave_prop --write-mesh PATH [--n N] [--half-width L] |"
                   " --reference --config DECK --steps N --dump PATH [--matrix-free 0|1] |"
                   " --compare A B [--tol X] | --source-checks --mesh PATH --order P"
                   " [--dump-load PATH] | --compare-load A NA B NB [--tol X]\n";
   }
   return 2;
}
