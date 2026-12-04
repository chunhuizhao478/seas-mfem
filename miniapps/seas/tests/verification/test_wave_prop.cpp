// Copyright (c) 2010-2025, Lawrence Livermore National Security, LLC.
//
// test_wave_prop.cpp — gates of the fault-free wave driver (wave plan rev7,
// phase W1).  A helper with three modes; tests/verification/run_wave_prop_gates.sh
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

#include <toml.hpp>

#include <cmath>
#include <cstring>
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
   real_t amp[3];
   for (int c = 0; c < 3; c++) { amp[c] = Num(root.at("initial_condition").at("amplitude_m").at(c)); }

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
   Vector x, v(n), a(n);
   ProjectBoxSine(op.Elasticity().GetFESpace(), amp, x);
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
                << ", material " << (layered ? "layered" : "constant") << ", dt " << dt << " s, " << steps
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

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   if (HasFlag(argc, argv, "--write-mesh")) { return WriteMesh(argc, argv); }
   if (HasFlag(argc, argv, "--reference")) { return Reference(argc, argv); }
   if (HasFlag(argc, argv, "--compare")) { return Compare(argc, argv); }
   if (Mpi::WorldRank() == 0)
   {
      std::cerr << "usage: seas_test_wave_prop --write-mesh PATH [--n N] [--half-width L] |"
                   " --reference --config DECK --steps N --dump PATH [--matrix-free 0|1] |"
                   " --compare A B [--tol X]\n";
   }
   return 2;
}
