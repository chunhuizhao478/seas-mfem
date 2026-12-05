// Copyright (c) 2010-2025, Lawrence Livermore National Security, LLC.
//
// wave_prop_driver.cpp — seas_wave_prop_driver: elastic wave propagation with
// no fault (wave plan rev7, section 5.4; phase W1), with point moment-tensor
// sources (sections 5.2 and 5.3; phase W2).
//
// A thin main program.  It reads a wave deck (wave/wave_deck.hpp: a deck of
// the Nitsche rupture driver without the fault's tables), builds the same
// NitscheWaveOperator as seas_nitsche_dyn_driver with fault = nullptr, and
// advances it with MFEM's CentralDifferenceSolver.  It holds none of the
// friction, prestress, nucleation or fault-output code, and the rupture
// driver is not edited.
//
//   deck   = LoadWaveDeck(--config)                  wave/wave_deck.hpp
//   mesh   = Mesh(path); ParMesh(MPI_COMM_WORLD, mesh)   (MFEM's own cut)
//   mat    = BuildNitscheDeckMaterial(deck.cfg)      dynamic/nitsche_deck_fields.hpp
//   op     = NitscheWaveOperator(mesh, p, mat, bc)   domain/nitsche_wave_operator.hpp
//   dt     = min(ComputeMaxDt(op.Sample(), mesh, p, cfl C(p)), dt_max)
//   src    = PointSourceLoad(space, [[source.point]])   domain/point_source_load.hpp
//   op.SetPointSources(&src)                         (no table: no source, no call)
//   U, Ud  = 0, or [initial_condition] (wave/wave_initial_field.hpp)
//   loop   : CentralDifferenceSolver::Step
//
// Material (W1): [material] kind = "constant" (default) or
// "depth_profile_1d".  The 3-D table ("sidecar_hdf5") comes with phase W6.
// Boundary: every boundary attribute of the mesh is in [boundary]
// natural_attrs (free surface) or absorbing_attrs (Clayton-Engquist).
//
// --matrix-free 1 (default) is the matrix-free product measured in phase K4
// (orders 1 to 6); with --device cuda or debug the whole step runs on the
// device.  --matrix-free 0 is the assembled product (orders 1 to 4, host).
//
// The log names the commit of the run: --commit SHA, or the environment
// variable SEAS_COMMIT (job scripts set it to `git rev-parse HEAD` after their
// clean-tree guard).  The driver does not guess it: without one the log says
// "commit: not given".
//
// Output (W1): the log.  --dump-final PATH writes each rank's final U and
// Udot to PATH.r<rank> (int64 n, n doubles U, n doubles Udot) for the gates.

#include "mfem.hpp"
#include "../domain/nitsche_wave_operator.hpp"
#include "../solver/nitsche_cfl.hpp"
#include "../dynamic/nitsche_deck_fields.hpp"
#include "../common/seas_device.hpp"
#include "../wave/wave_deck.hpp"
#include "../wave/wave_initial_field.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace mfem;
using namespace mfem::seas;

namespace
{

int g_rank = 0;

std::string ArgStr(int argc, char *argv[], const char *flag, const std::string &def)
{
   for (int i = 1; i + 1 < argc; i++) { if (std::string(argv[i]) == flag) { return argv[i + 1]; } }
   return def;
}
int ArgInt(int argc, char *argv[], const char *flag, int def)
{
   const std::string v = ArgStr(argc, argv, flag, "");
   return v.empty() ? def : std::atoi(v.c_str());
}
real_t ArgReal(int argc, char *argv[], const char *flag, real_t def)
{
   const std::string v = ArgStr(argc, argv, flag, "");
   return v.empty() ? def : std::atof(v.c_str());
}
real_t TomlReal(const toml::value &t, const char *key, real_t def)
{
   if (!t.contains(key)) { return def; }
   const auto &v = t.at(key);
   if (v.is_floating()) { return static_cast<real_t>(v.as_floating()); }
   if (v.is_integer()) { return static_cast<real_t>(v.as_integer()); }
   MFEM_ABORT("deck key '" << key << "' must be a number");
   return def;
}
std::string TomlStr(const toml::value &t, const char *key, const std::string &def)
{
   return t.contains(key) ? std::string(t.at(key).as_string()) : def;
}

real_t GlobalNorm(const Vector &v)
{
   return std::sqrt(InnerProduct(MPI_COMM_WORLD, v, v));
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   g_rank = Mpi::WorldRank();
   const int nranks = Mpi::WorldSize();
   // the MFEM device, before any mesh, space or vector (as the rupture driver)
   const std::string device_str = ArgStr(argc, argv, "--device", "cpu");
   const int device_id_override = ArgInt(argc, argv, "--device-id", -1);
   MFEM_VERIFY(device_id_override >= -1, "--device-id N needs N >= 0");
   Device device(device_str, SelectDeviceId(device_str, device_id_override, MPI_COMM_WORLD));
#if defined(HYPRE_USING_GPU) && (MFEM_HYPRE_VERSION >= 23100)
   HYPRE_SetMemoryLocation(HYPRE_MEMORY_HOST);
   HYPRE_SetExecutionPolicy(HYPRE_EXEC_HOST);
#endif
   MFEM_VERIFY(!HypreUsingGPU(), "hypre stays on the host, which this GPU hypre cannot "
               "(it needs hypre >= 2.31)");
   if (g_rank == 0) { device.Print(); }

   const std::string cfg_path = ArgStr(argc, argv, "--config", "");
   if (cfg_path.empty())
   {
      if (g_rank == 0)
      {
         std::cerr << "usage: seas_wave_prop_driver --config deck.toml [--mesh m] [--order p]"
                      " [--tfinal s] [--max-steps n] [--log-every n]"
                      " [--device cpu|cuda|debug] [--device-id n] [--matrix-free 0|1]"
                      " [--mf-layout auto|element|team1|team2|team4|team8]"
                      " [--mf-shared-optin 0|1] [--dump-final path] [--commit sha]\n";
      }
      return 1;
   }

   // ------------------------------------------------------------ deck
   const WaveDeck deck = LoadWaveDeck(cfg_path);
   const spatial::SpatialFrictionConfig &cfg = deck.cfg;
   const toml::value &root = deck.root;
   const toml::value &t_num = root.at("numerics");

   const std::string mesh_path = ArgStr(argc, argv, "--mesh", cfg.mesh.path);
   const int p = ArgInt(argc, argv, "--order", cfg.mesh.order);
   const real_t tfinal = ArgReal(argc, argv, "--tfinal", cfg.time.tfinal);
   const int max_steps = ArgInt(argc, argv, "--max-steps", 0);
   const int log_every = ArgInt(argc, argv, "--log-every", 100);
   const std::string dump_final = ArgStr(argc, argv, "--dump-final", "");
   const int matrix_free = ArgInt(argc, argv, "--matrix-free", 1);
   const std::string mf_layout_s = ArgStr(argc, argv, "--mf-layout", "auto");
   const int mf_shared_optin = ArgInt(argc, argv, "--mf-shared-optin", 0);
   MFEM_VERIFY(p >= 1 && p <= kWaveMaxOrder, "order " << p << ": expected 1 to "
               << kWaveMaxOrder);
   MFEM_VERIFY(tfinal > 0.0, "--tfinal must be > 0");
   MFEM_VERIFY(max_steps >= 0, "--max-steps N needs N >= 0");
   MFEM_VERIFY(log_every >= 1, "--log-every N needs N >= 1");
   MFEM_VERIFY(matrix_free == 0 || matrix_free == 1, "--matrix-free " << matrix_free
               << ": expected 0 or 1");
   MFEM_VERIFY(mf_shared_optin == 0 || mf_shared_optin == 1, "--mf-shared-optin "
               << mf_shared_optin << ": expected 0 or 1");
   MFEM_VERIFY(!mf_shared_optin || matrix_free == 1, "--mf-shared-optin 1 needs --matrix-free 1");
   MFEM_VERIFY(matrix_free == 1 || p <= kWaveMaxAssembledOrder, "--matrix-free 0 (assembled "
               "matrices) stops at order " << kWaveMaxAssembledOrder << "; order " << p
               << " needs --matrix-free 1");
   MFEM_VERIFY(matrix_free == 1 || !Device::IsEnabled(), "--matrix-free 0 runs on the host: "
               "use --device cpu");
   NitscheSipgOperator::Layout mf_layout = NitscheSipgOperator::kAuto;
   int mf_batch = 2;
   if (mf_layout_s == "element") { mf_layout = NitscheSipgOperator::kElement; }
   else if (mf_layout_s == "team1" || mf_layout_s == "team2" || mf_layout_s == "team4"
            || mf_layout_s == "team8")
   {
      mf_layout = NitscheSipgOperator::kTeam;
      mf_batch = mf_layout_s[4] - '0';
   }
   else
   {
      MFEM_VERIFY(mf_layout_s == "auto", "--mf-layout " << mf_layout_s
                  << ": expected auto, element, team1, team2, team4 or team8");
   }
   const real_t cfl = cfg.numerics.cfl;
   MFEM_VERIFY(cfl > 0.0 && cfl <= 1.0, "[numerics] cfl (fraction of C(p)) must be in (0,1]");
   const real_t penalty_factor = TomlReal(t_num, "penalty_factor", 1.0);
   MFEM_VERIFY(cfg.time.t_initial == 0.0, "the wave driver starts at t = 0");

   if (g_rank == 0)
   {
      const char *env_commit = std::getenv("SEAS_COMMIT");
      const std::string commit = ArgStr(argc, argv, "--commit", env_commit ? env_commit : "");
      std::cout << "=== seas_wave_prop_driver (wave plan rev7, W1) on " << nranks
                << " rank(s) ===\n  commit: " << (commit.empty() ? "not given (--commit or "
                                                    "SEAS_COMMIT)" : commit)
                << "\n  deck " << cfg_path << "\n  " << cfg.description << "\n";
   }

   // ------------------------------------------------------------ material
   MFEM_VERIFY(cfg.material.kind == spatial::MaterialKind::Constant
               || cfg.material.kind == spatial::MaterialKind::DepthProfile1D,
               "[material] kind: the wave driver takes \"constant\" and \"depth_profile_1d\" "
               "(W1); \"sidecar_hdf5\" comes with phase W6, and \"halfspace_across_fault\" "
               "needs a fault");
   if (root.contains("material"))
   {
      WaveRefuseUnknownKeys(root.at("material"), "[material]", {"kind", "depth_axis"});
   }
   if (cfg.material.kind == spatial::MaterialKind::DepthProfile1D)
   {
      // as the rupture driver: every key typed, none unknown
      MFEM_VERIFY(root.at("material").contains("depth_axis"), "[material] depth_axis is "
                  "required with kind depth_profile_1d (no default)");
      MFEM_VERIFY(root.contains("material_profile"), "[material] kind depth_profile_1d needs "
                  "[[material_profile.layer]]");
      const toml::value &mp = root.at("material_profile");
      WaveRefuseUnknownKeys(mp, "[material_profile]", {"layer"});
      const toml::value &layers = mp.at("layer");
      const std::vector<std::string> keys = {"depth_top_m", "depth_bot_m", "vp_ms", "vs_ms",
                                             "rho_kgm3", "interp"};
      for (size_t i = 0; i < layers.size(); i++)
      {
         const std::string where = "[[material_profile.layer]] entry " + std::to_string(i + 1);
         WaveRefuseUnknownKeys(layers.at(i), where, keys);
         for (const std::string &k : keys)
         {
            MFEM_VERIFY(layers.at(i).contains(k), where << " needs " << k << " (no defaults)");
         }
      }
   }
   else
   {
      MFEM_VERIFY(!root.contains("material_profile"), "[material_profile] belongs to "
                  "[material] kind = \"depth_profile_1d\"");
   }
   // deck_material owns the coefficients `material` points to
   NitscheDeckMaterial deck_material = BuildNitscheDeckMaterial(cfg);
   MaterialField material = deck_material.field;

   // ------------------------------------------------------------ mesh
   long long ne_global = 0;
   std::unique_ptr<ParMesh> pmesh_owner;
   BoundaryConfig bc;
   {
      Mesh smesh(mesh_path.c_str(), 1, 1);
      MFEM_VERIFY(smesh.Dimension() == 3, "mesh must be 3-D");
      for (int e = 0; e < smesh.GetNE(); e++)
      {
         MFEM_VERIFY(smesh.GetElementBaseGeometry(e) == Geometry::TETRAHEDRON,
                     "wave driver: tetrahedral meshes only; element " << e << " is "
                     << Geometry::Name[smesh.GetElementBaseGeometry(e)]);
      }
      ne_global = smesh.GetNE();
      // boundary: every attribute of the mesh is a free surface or an
      // absorbing wall, and none is the placeholder fault attribute
      for (int a : cfg.boundary.natural_attrs) { bc.natural_attrs.insert(a); }
      for (int a : cfg.boundary.absorbing_attrs) { bc.absorbing_attrs.insert(a); }
      bc.fault_attr = deck.placeholder_fault_attr;   // on no face (checked next)
      for (int i = 0; i < smesh.bdr_attributes.Size(); i++)
      {
         const int a = smesh.bdr_attributes[i];
         MFEM_VERIFY(bc.natural_attrs.count(a) || bc.absorbing_attrs.count(a),
                     "mesh " << mesh_path << ": boundary attribute " << a << " is in neither "
                     "[boundary] natural_attrs nor absorbing_attrs (a mesh with a fault "
                     "attribute belongs to seas_nitsche_dyn_driver)");
      }
      pmesh_owner = std::make_unique<ParMesh>(MPI_COMM_WORLD, smesh);
   }
   ParMesh &pmesh = *pmesh_owner;

   // the material jumps must be mesh surfaces (sampled once per element)
   {
      const real_t tol = 1e-6;   // m
      std::vector<long long> across = CountElementsAcrossJumps(pmesh, deck_material.jumps, tol);
      MPI_Allreduce(MPI_IN_PLACE, across.data(), static_cast<int>(across.size()), MPI_LONG_LONG,
                    MPI_SUM, MPI_COMM_WORLD);
      if (g_rank == 0) { std::cout << deck_material.log << std::flush; }
      const MaterialJumps &J = deck_material.jumps;
      for (size_t k = 0; k < J.depths.size(); k++)
      {
         MFEM_VERIFY(across[1 + k] == 0, "[material] depth_profile_1d: " << across[1 + k]
                     << " elements have vertices above and below the jump at depth "
                     << J.depths[k] << " m; the material is sampled once per element, so the "
                     "depth must be a mesh surface (mesh " << mesh_path << ")");
      }
   }

   // ------------------------------------------------------------ operator
   DomainConfig dcfg;
   dcfg.penalty_factor = penalty_factor;
   NitscheWaveOperator op(pmesh, p, material, bc, dcfg, nullptr);
   MFEM_VERIFY(!op.HasFault(), "wave driver: the operator found fault faces");
   const real_t dt_cfl = ComputeMaxDt(op.Sample(), pmesh, p, cfl * kWaveCeig[p]);
   const real_t dt = std::min(dt_cfl, cfg.time.dt_max);
   op.SetTimeStep(dt);

   // Kelvin-Voigt damping: [numerics] kv_eta (default 0 = off) with the
   // rupture driver's default scaling (beta_e = kv_eta (1/3) (h_e/p) / c_s,e,
   // h_e = 6 V / A), over every element (no fault layer here).  The other
   // scalings of the rupture driver (kv_scale, kv_length) are not wave-deck
   // keys: no gate of this driver runs them.
   {
      const real_t eta_bar = TomlReal(t_num, "kv_eta", 0.0);
      MFEM_VERIFY(eta_bar >= 0.0, "[numerics] kv_eta must be >= 0");
      if (eta_bar > 0.0)
      {
         op.SetKelvinVoigt(eta_bar, NitscheWaveOperator::KVScale::Node, -1.0,
                           NitscheWaveOperator::KVLength::Inscribed);
         if (g_rank == 0)
         {
            std::cout << "  Kelvin-Voigt: eta_bar = " << eta_bar << ", beta "
                      << op.KelvinVoigtBetaMin() << " .. " << op.KelvinVoigtBetaMax()
                      << " s (dt = " << dt << " s), whole domain\n";
         }
      }
   }
   op.SetMatrixFreeSharedOptIn(mf_shared_optin != 0);
   op.SetMatrixFree(matrix_free != 0, mf_layout, mf_batch);

   // ------------------------------------------------------------ sources
   // [[source.point]]: none = no source, and the operator is left as it is
   const std::vector<PointSourceSpec> source_specs = WaveDeckPointSources(root);
   std::unique_ptr<PointSourceLoad> sources;
   if (!source_specs.empty())
   {
      sources = std::make_unique<PointSourceLoad>(op.Elasticity().GetFESpace(), source_specs);
      op.SetPointSources(sources.get());
      if (g_rank == 0)
      {
         for (int k = 0; k < sources->NumSources(); k++)
         {
            const PointSourceSpec &s = sources->Source(k);
            std::cout << std::setprecision(12) << "  point source " << k + 1 << ": x = ("
                      << s.x[0] << ", " << s.x[1] << ", " << s.x[2] << ") m, M (xx yy zz xy xz yz) = ("
                      << s.m[0] << ", " << s.m[1] << ", " << s.m[2] << ", " << s.m[3] << ", "
                      << s.m[4] << ", " << s.m[5] << ") N m, t0 = " << s.t0 << " s, brune f_c = "
                      << s.fc << " Hz (omega_c dt = " << 2.0 * M_PI * s.fc * dt << "), held by "
                      << sources->NumCopies(k) << " element(s)\n";
         }
      }
   }
   else if (g_rank == 0) { std::cout << "  no [[source.point]] table: no source\n"; }

   long nsteps = std::lround(std::ceil(tfinal / dt - 1e-9));
   if (max_steps > 0) { nsteps = std::min<long>(nsteps, max_steps); }
   const int n = op.Height();
   long long ndof = n;
   MPI_Allreduce(MPI_IN_PLACE, &ndof, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
   if (g_rank == 0)
   {
      std::cout << std::setprecision(12) << "  mesh " << mesh_path << ": " << ne_global
                << " tets; p = " << p << "; " << ndof << " dofs; free-surface attrs";
      for (int a : bc.natural_attrs) { std::cout << " " << a; }
      std::cout << "; absorbing attrs";
      for (int a : bc.absorbing_attrs) { std::cout << " " << a; }
      std::cout << "\n  product: " << (matrix_free ? "matrix-free (NitscheSipgOperator), layout "
                                        + mf_layout_s : std::string("assembled matrices"))
                << "; penalty_factor " << penalty_factor << "\n"
                << "  dt = " << dt << " s (cfl " << cfl << " x C(p) " << kWaveCeig[p] << " -> "
                << dt_cfl << "; dt_max " << cfg.time.dt_max << "), " << nsteps
                << " steps to t = " << nsteps * dt << " s (tfinal " << tfinal << ")\n";
   }

   // ------------------------------------------------------------ start
   Vector U(n), Ud(n);
   U.UseDevice(true);
   Ud.UseDevice(true);
   U = 0.0;
   Ud = 0.0;
   if (root.contains("initial_condition"))
   {
      const toml::value &ic = root.at("initial_condition");
      WaveRefuseUnknownKeys(ic, "[initial_condition]", {"kind", "amplitude_m"});
      const std::string kind = TomlStr(ic, "kind", "");
      MFEM_VERIFY(kind == "box_sine", "[initial_condition] kind = \"" << kind
                  << "\": only \"box_sine\" is implemented");
      MFEM_VERIFY(ic.contains("amplitude_m") && ic.at("amplitude_m").is_array()
                  && ic.at("amplitude_m").size() == 3,
                  "[initial_condition] needs amplitude_m = [ax, ay, az]");
      real_t amp[3];
      for (int c = 0; c < 3; c++)
      {
         const auto &v = ic.at("amplitude_m").at(c);
         MFEM_VERIFY(v.is_floating() || v.is_integer(), "[initial_condition] amplitude_m "
                     "entries must be numbers");
         amp[c] = v.is_floating() ? static_cast<real_t>(v.as_floating())
                                  : static_cast<real_t>(v.as_integer());
      }
      Vector U0;
      ProjectBoxSine(op.Elasticity().GetFESpace(), amp, U0);
      U = U0;
      if (g_rank == 0)
      {
         std::cout << "  initial displacement: box_sine, amplitude (" << amp[0] << ", "
                   << amp[1] << ", " << amp[2] << ") m; initial velocity 0\n";
      }
   }
   else if (g_rank == 0)
   {
      std::cout << "  initial displacement and velocity: 0 (no [initial_condition])\n";
   }
   real_t t = 0.0;
   op.SetTime(t);
   {
      const real_t nu = GlobalNorm(U), nv = GlobalNorm(Ud);   // collective
      if (g_rank == 0)
      {
         std::cout << std::setprecision(17) << "  step 0 t 0 |U| " << nu << " |Ud| " << nv
                   << "\n" << std::flush;
      }
   }

   // ------------------------------------------------------------ loop
   CentralDifferenceSolver ode;
   ode.Init(op);
   double step_sec = 0.0, step1_sec = 0.0;
   for (long s = 1; s <= nsteps; s++)
   {
      real_t h = dt;
      const auto ts0 = std::chrono::steady_clock::now();
      ode.Step(U, Ud, t, h);
      const double ds = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts0).count();
      if (s == 1) { step1_sec = ds; }
      else { step_sec += ds; }
      if (s % log_every == 0 || s == nsteps)
      {
         const real_t nu = GlobalNorm(U), nv = GlobalNorm(Ud);
         MFEM_VERIFY(std::isfinite(nu) && std::isfinite(nv), "step " << s << ": the state is "
                     "not finite (|U| " << nu << ", |Ud| " << nv << ")");
         if (g_rank == 0)
         {
            std::cout << std::setprecision(17) << "  step " << s << " t " << t << " |U| " << nu
                      << " |Ud| " << nv << "\n" << std::flush;
         }
      }
   }
   if (matrix_free && Device::IsEnabled())
   {
      MFEM_VERIFY(nsteps == 0 || op.DeviceStepActive(), "the device step did not run");
   }
   {
      double mx[2] = {step1_sec, step_sec};
      MPI_Allreduce(MPI_IN_PLACE, mx, 2, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      if (g_rank == 0)
      {
         std::cout << std::setprecision(6) << "  step 1 (with set-up): " << mx[0] << " s; steps 2 to "
                   << nsteps << ": " << mx[1] << " s";
         if (nsteps > 1) { std::cout << " (" << 1e3 * mx[1] / (nsteps - 1) << " ms per step)"; }
         std::cout << " (max over ranks)\n"
                   << "  device step: " << (op.DeviceStepActive() ? "yes" : "no") << "\n";
      }
   }

   if (!dump_final.empty())
   {
      const real_t *u = U.HostRead();
      const real_t *v = Ud.HostRead();
      const std::string fn = dump_final + ".r" + std::to_string(g_rank);
      std::ofstream f(fn, std::ios::binary);
      MFEM_VERIFY(f.good(), "--dump-final: cannot open " << fn);
      const long long nn = n;
      f.write(reinterpret_cast<const char *>(&nn), sizeof(nn));
      f.write(reinterpret_cast<const char *>(u), sizeof(real_t) * n);
      f.write(reinterpret_cast<const char *>(v), sizeof(real_t) * n);
      MFEM_VERIFY(f.good(), "--dump-final: write to " << fn << " failed");
   }
   if (g_rank == 0) { std::cout << "=== seas_wave_prop_driver done ===\n"; }
   return 0;
}
