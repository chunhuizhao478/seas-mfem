// Copyright (c) 2010-2025, Lawrence Livermore National Security, LLC.
//
// wave_deck.hpp — the deck of the fault-free wave driver (wave plan rev7,
// section 5.4, phase W1).
//
// A wave deck is a deck of the Nitsche rupture driver without the tables of
// the fault.  LoadWaveDeck reads it in three steps:
//
//   1. parse the file; refuse every top-level table outside kWaveTables and
//      the fault's keys ([meta] law, [boundary] fault_attr), each with a
//      message that names it;
//   2. the shared deck loader (spatial/code/spatial_friction.cpp, used by the
//      rupture drivers and not edited here) insists on the fault's tables, so
//      a copy of the deck gets placeholders for them (kPlaceholder* below)
//      and goes through the loader as text.  The placeholders describe a
//      fault that the mesh does not have; nothing reads them afterwards;
//   3. the text handed to the loader is parsed once more and compared with
//      the completed deck, value for value (numbers bit for bit), so the
//      loader sees exactly what the file says.
//
// [[source.point]] (phase W2) is the wave deck's own table, read by
// WaveDeckPointSources below; like [initial_condition] it is taken out of the
// copy that goes to the shared loader.
//
// The result is the loader's SpatialFrictionConfig (mesh, material, numerics,
// time, output, boundary lists) and the deck's own toml tree for the keys the
// driver reads itself.

#ifndef MFEM_SEAS_WAVE_DECK_HPP
#define MFEM_SEAS_WAVE_DECK_HPP

#include "mfem.hpp"
#include "../spatial/code/spatial_friction.hpp"
#include "../domain/point_source_load.hpp"

#include <toml.hpp>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>

namespace mfem
{
namespace seas
{

/// The stable constants C(p) of the step rule dt = cfl C(p) min h_e/(p^2
/// c_p,e), p = 1..6: the values of the rupture driver (kCeig in
/// drivers/nitsche_dyn_driver.cpp, measured in P3 and in wave phase K2) and
/// of the order benchmark (kCtable in tests/verification/test_nitsche_p3.cpp).
/// seas_test_wave_prop holds its own copy for the hand-loop reference, so a
/// value changed here fails gate D-1.
constexpr int kWaveMaxOrder = 6;
const real_t kWaveCeig[kWaveMaxOrder + 1] = {0.0, 0.113, 0.212, 0.282, 0.332, 0.367, 0.396};
/// The assembled product stops at this order (as the rupture driver).
constexpr int kWaveMaxAssembledOrder = 4;

struct WaveDeck
{
   spatial::SpatialFrictionConfig cfg;   ///< the shared loader's view
   toml::value root;                     ///< the deck as written
   int placeholder_fault_attr = -1;      ///< an attribute no boundary list holds
};

/// The top-level tables a wave deck may hold.
inline const std::vector<std::string> &WaveDeckTables()
{
   static const std::vector<std::string> t = {
      "meta", "problem", "mesh", "material_constant_fallback", "material",
      "material_profile", "boundary", "numerics", "time", "output",
      "initial_condition", "source"};
   return t;
}

/// Refuse a key of table `t` (named `where`) outside `known`.
inline void WaveRefuseUnknownKeys(const toml::value &t, const std::string &where,
                                  const std::vector<std::string> &known)
{
   MFEM_VERIFY(t.is_table(), where << " must be a table");
   for (const auto &kv : t.as_table())
   {
      if (std::find(known.begin(), known.end(), kv.first) != known.end()) { continue; }
      std::string list;
      for (const std::string &k : known) { list += (list.empty() ? "" : ", ") + k; }
      MFEM_ABORT(where << ": unknown key '" << kv.first << "' (known: " << list << ")");
   }
}

inline WaveDeck LoadWaveDeck(const std::string &path)
{
   WaveDeck d;
   try { d.root = toml::parse(path); }
   catch (const std::exception &e)
   {
      MFEM_ABORT("wave deck '" << path << "': " << e.what());
   }
   const toml::value &root = d.root;

   // ---- 1. what a wave deck may not hold
   const char *fault_tables[] = {"friction", "stress", "nucleation", "fault_geometry",
                                 "hypocenter", "pore_pressure", "stress_region",
                                 "prestress_depth_table", "fault_tip_lock", "rheology"};
   for (const char *ft : fault_tables)
   {
      MFEM_VERIFY(!root.contains(ft), "wave deck '" << path << "': [" << ft << "] belongs to a "
                  "run with a fault; seas_wave_prop_driver has none (use "
                  "seas_nitsche_dyn_driver for a rupture)");
   }
   MFEM_VERIFY(!root.contains("velocity"), "wave deck '" << path << "': [velocity] is the "
               "velocity-stress drivers' material table; this driver reads "
               "[material_constant_fallback] and [material]");
   WaveRefuseUnknownKeys(root, "wave deck '" + path + "'", WaveDeckTables());
   for (const char *need : {"meta", "mesh", "material_constant_fallback", "boundary",
                            "numerics", "time", "output"})
   {
      MFEM_VERIFY(root.contains(need), "wave deck '" << path << "': [" << need << "] is missing");
   }
   WaveRefuseUnknownKeys(root.at("meta"), "[meta]", {"schema_version", "description"});
   WaveRefuseUnknownKeys(root.at("mesh"), "[mesh]", {"path", "order"});
   // the shared loader has defaults for these (order 1); a wave deck types them
   MFEM_VERIFY(root.at("mesh").contains("path") && root.at("mesh").contains("order"),
               "[mesh] needs path and order (no defaults)");
   MFEM_VERIFY(root.at("meta").contains("schema_version"), "[meta] needs schema_version");
   WaveRefuseUnknownKeys(root.at("material_constant_fallback"), "[material_constant_fallback]",
                         {"lambda", "mu", "rho"});
   for (const char *k : {"lambda", "mu", "rho"})
   {
      MFEM_VERIFY(root.at("material_constant_fallback").contains(k),
                  "[material_constant_fallback] needs " << k << " (no defaults)");
   }
   WaveRefuseUnknownKeys(root.at("boundary"), "[boundary]", {"natural_attrs", "absorbing_attrs"});
   WaveRefuseUnknownKeys(root.at("time"), "[time]", {"tfinal", "dt_max"});
   MFEM_VERIFY(root.at("time").contains("tfinal") && root.at("time").contains("dt_max"),
               "[time] needs tfinal and dt_max (no defaults)");
   WaveRefuseUnknownKeys(root.at("numerics"), "[numerics]",
                         {"cfl", "penalty_factor", "kv_eta"});
   MFEM_VERIFY(root.at("numerics").contains("cfl"), "[numerics] needs cfl (no default)");
   // W1 has no output besides the log; stations, the peak map and snapshots
   // come with phases W2 and W4 and bring their tables
   WaveRefuseUnknownKeys(root.at("output"), "[output]", {"output_dir"});
   MFEM_VERIFY(root.at("output").contains("output_dir"), "[output] needs output_dir");
   if (root.contains("problem")) { WaveRefuseUnknownKeys(root.at("problem"), "[problem]", {"tag"}); }

   // ---- 2. the placeholders the shared loader insists on
   int max_attr = 0;
   for (const char *k : {"natural_attrs", "absorbing_attrs"})
   {
      if (!root.at("boundary").contains(k)) { continue; }
      for (const auto &a : root.at("boundary").at(k).as_array())
      {
         max_attr = std::max(max_attr, static_cast<int>(a.as_integer()));
      }
   }
   d.placeholder_fault_attr = max_attr + 1;
   toml::value full = root;
   full.at("meta")["law"] = "slip_weakening";
   full["friction"] = toml::table{{"slip_weakening", toml::table{}}};
   full["stress"] = toml::table{{"kind", "constant_tensor"},
                                {"sigma_xx_pa", 0.0}, {"sigma_yy_pa", 0.0}, {"sigma_zz_pa", 0.0},
                                {"sigma_xy_pa", 0.0}, {"sigma_yz_pa", 0.0}, {"sigma_xz_pa", 0.0}};
   full["pore_pressure"] = toml::table{};
   full["velocity"] = toml::table{{"use_sidecar", false}};
   full.at("boundary")["fault_attr"] = d.placeholder_fault_attr;
   // the wave deck's own table; the shared loader does not know it
   if (full.contains("initial_condition")) { full.as_table().erase("initial_condition"); }
   if (full.contains("source")) { full.as_table().erase("source"); }

   // ---- 3. as text through the loader, checked against the tree
   std::ostringstream text;
   text << std::setprecision(17) << full;
   {
      std::istringstream again(text.str());
      const toml::value back = toml::parse(again, "<wave deck, completed>");
      MFEM_VERIFY(back == full, "wave deck '" << path << "': the completed deck does not "
                  "survive being written as text (a value changed); this is a bug of "
                  "LoadWaveDeck, not of the deck");
   }
   d.cfg = spatial::ParseSpatialFrictionConfigString(text.str());
   return d;
}

/// The point sources of a wave deck (theory: docs/features/cvmsi-wave/theory/
/// point-source.md):
///
///   [[source.point]]                       one table per source; none = no source
///   x = [x, y, z]                          mesh frame, m
///   moment_tensor = [Mxx, Myy, Mzz, Mxy, Mxz, Myz]   mesh frame, N m
///   t0 = 0.0                               origin time, s (>= 0)
///   stf = "brune"                          the time function; typed, no default
///   f_c = 0.72                             corner frequency, Hz (> 0)
///
/// Every key is required; an unknown key stops the run.  scripts/wave/
/// make_source.py writes this table from a magnitude and a mechanism.
inline std::vector<PointSourceSpec> WaveDeckPointSources(const toml::value &root)
{
   std::vector<PointSourceSpec> out;
   if (!root.contains("source")) { return out; }
   const toml::value &ts = root.at("source");
   WaveRefuseUnknownKeys(ts, "[source]", {"point"});
   MFEM_VERIFY(ts.contains("point") && ts.at("point").is_array()
               && !ts.at("point").as_array().empty()
               && ts.at("point").as_array().front().is_table(),
               "[source] needs one or more [[source.point]] tables (leave [source] out for a "
               "run without a source)");
   auto numbers = [](const toml::value &t, const char *key, int n, real_t *v,
                     const std::string &where)
   {
      MFEM_VERIFY(t.contains(key) && t.at(key).is_array()
                  && static_cast<int>(t.at(key).as_array().size()) == n,
                  where << " needs " << key << " = [" << n << " numbers]");
      for (int i = 0; i < n; i++)
      {
         const toml::value &x = t.at(key).as_array()[i];
         MFEM_VERIFY(x.is_floating() || x.is_integer(), where << " " << key << "[" << i
                     << "] is not a number");
         v[i] = x.is_floating() ? x.as_floating() : static_cast<real_t>(x.as_integer());
         MFEM_VERIFY(std::isfinite(v[i]), where << " " << key << "[" << i << "] is not finite");
      }
   };
   int k = 0;
   for (const toml::value &tp : ts.at("point").as_array())
   {
      const std::string where = "[[source.point]] number " + std::to_string(k + 1);
      WaveRefuseUnknownKeys(tp, where, {"x", "moment_tensor", "t0", "stf", "f_c"});
      PointSourceSpec s;
      numbers(tp, "x", 3, s.x, where);
      numbers(tp, "moment_tensor", 6, s.m, where);
      MFEM_VERIFY(tp.contains("stf") && tp.at("stf").is_string(), where << " needs stf (the "
                  "time function; no default; \"brune\" is the one implemented)");
      MFEM_VERIFY(tp.at("stf").as_string() == "brune", where << ": stf = \""
                  << std::string(tp.at("stf").as_string()) << "\"; only \"brune\" is implemented");
      for (const char *key : {"t0", "f_c"})
      {
         MFEM_VERIFY(tp.contains(key) && (tp.at(key).is_floating() || tp.at(key).is_integer()),
                     where << " needs " << key << " (a number; no default)");
      }
      auto num = [&](const char *key)
      {
         const toml::value &x = tp.at(key);
         return x.is_floating() ? static_cast<real_t>(x.as_floating())
                                : static_cast<real_t>(x.as_integer());
      };
      s.t0 = num("t0");
      s.fc = num("f_c");
      MFEM_VERIFY(std::isfinite(s.t0) && s.t0 >= 0.0, where << ": t0 = " << s.t0
                  << " s must be >= 0 (the run starts at t = 0 from rest)");
      MFEM_VERIFY(std::isfinite(s.fc) && s.fc > 0.0, where << ": f_c = " << s.fc
                  << " Hz must be > 0");
      out.push_back(s);
      k++;
   }
   return out;
}

} // namespace seas
} // namespace mfem

#endif
