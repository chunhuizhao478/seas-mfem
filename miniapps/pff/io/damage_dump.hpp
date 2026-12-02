// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// damage_dump.hpp — dump one damage problem of pff_driver and read it back,
// for the G2 per-solve gate (G2_PLAN.md 10.3): the same problem solved on
// another device or rank count, compared by coordinates.
//
// Files in <dir>, one per rank, plain text with 17 significant digits:
//   dofs.<rank>.txt   x y z lo start   (owned true dofs of the damage space)
//   elems.<rank>.txt  cx cy cz D       (local elements: centroid, driving field)
//   meta.<rank>.txt   step t abs_tol
//   d.<rank>.txt      x y z d active   (the result and its active flag: d on a
//                                       bound with r pushing out; WriteDamageResult)
// Dofs and elements are matched by their coordinates, which are the same
// doubles for the same mesh file on any partition (vertex coordinates and
// ElementTransformation centers).

#ifndef MFEM_PFF_DAMAGE_DUMP_HPP
#define MFEM_PFF_DAMAGE_DUMP_HPP

#include "mfem.hpp"

#include <array>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <string>

namespace mfem
{
namespace pff
{

using Coord3 = std::array<double, 3>;

/// Coordinates of the owned true dofs of an H1 order-1 scalar space.
inline void TrueDofCoordinates(ParFiniteElementSpace &fes, std::vector<Coord3> &xyz)
{
   const int dim = fes.GetParMesh()->SpaceDimension();
   const int n = fes.GetTrueVSize();
   xyz.assign(n, Coord3{0.0, 0.0, 0.0});
   ParGridFunction g(&fes);
   Vector t(n);
   for (int k = 0; k < dim; k++)
   {
      FunctionCoefficient fc([k](const Vector &x) { return x(k); });
      g.ProjectCoefficient(fc);
      g.GetTrueDofs(t);
      t.HostRead();
      for (int i = 0; i < n; i++) { xyz[i][k] = t(i); }
   }
}

inline void ElementCentroids(ParMesh &mesh, std::vector<Coord3> &c)
{
   const int dim = mesh.SpaceDimension();
   c.assign(mesh.GetNE(), Coord3{0.0, 0.0, 0.0});
   Vector p(dim);
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      mesh.GetElementCenter(e, p);
      for (int k = 0; k < dim; k++) { c[e][k] = p(k); }
   }
}

inline std::string RankFile(const std::string &dir, const std::string &base, int rank)
{
   return dir + "/" + base + "." + std::to_string(rank) + ".txt";
}

/// Write the inputs of one damage solve.
inline void WriteDamageDump(const std::string &dir, MPI_Comm comm, long step, double t,
                            double abs_tol, const std::vector<Coord3> &dof_xyz,
                            const Vector &lo, const Vector &start,
                            const std::vector<Coord3> &centroids, const Vector &Dg)
{
   int rank;
   MPI_Comm_rank(comm, &rank);
   std::filesystem::create_directories(dir);
   lo.HostRead(); start.HostRead(); Dg.HostRead();
   {
      std::ofstream f(RankFile(dir, "dofs", rank));
      f << std::setprecision(17);
      for (size_t i = 0; i < dof_xyz.size(); i++)
      {
         f << dof_xyz[i][0] << ' ' << dof_xyz[i][1] << ' ' << dof_xyz[i][2] << ' '
           << lo(i) << ' ' << start(i) << '\n';
      }
   }
   {
      std::ofstream f(RankFile(dir, "elems", rank));
      f << std::setprecision(17);
      for (size_t e = 0; e < centroids.size(); e++)
      {
         f << centroids[e][0] << ' ' << centroids[e][1] << ' ' << centroids[e][2] << ' '
           << Dg(e) << '\n';
      }
   }
   std::ofstream f(RankFile(dir, "meta", rank));
   f << std::setprecision(17) << step << ' ' << t << ' ' << abs_tol << '\n';
}

/// r is the damage residual at d; the active flag is BoundConstrainedQP's rule.
inline void WriteDamageResult(const std::string &dir, MPI_Comm comm,
                              const std::vector<Coord3> &dof_xyz, const Vector &d,
                              const Vector &r, const Vector &lo, const Vector &hi)
{
   int rank;
   MPI_Comm_rank(comm, &rank);
   std::filesystem::create_directories(dir);
   d.HostRead(); r.HostRead(); lo.HostRead(); hi.HostRead();
   std::ofstream f(RankFile(dir, "d", rank));
   f << std::setprecision(17);
   for (size_t i = 0; i < dof_xyz.size(); i++)
   {
      const bool act = (d(i) <= lo(i) && r(i) > 0.0) || (d(i) >= hi(i) && r(i) < 0.0);
      f << dof_xyz[i][0] << ' ' << dof_xyz[i][1] << ' ' << dof_xyz[i][2] << ' ' << d(i)
        << ' ' << (act ? 1 : 0) << '\n';
   }
}

/// Read a dump written with any rank count and set this rank's lo, start
/// (owned true dofs) and Dg (local elements); returns abs_tol. Aborts when a
/// dof or element is not in the dump.
inline double ReadDamageDump(const std::string &dir, const std::vector<Coord3> &dof_xyz,
                             Vector &lo, Vector &start,
                             const std::vector<Coord3> &centroids, Vector &Dg,
                             long &step, double &t)
{
   std::map<Coord3, std::array<double, 2>> dofs;
   std::map<Coord3, double> elems;
   double abs_tol = -1.0;
   int files = 0;
   for (int r = 0; ; r++)
   {
      std::ifstream fd(RankFile(dir, "dofs", r)), fe(RankFile(dir, "elems", r)),
          fm(RankFile(dir, "meta", r));
      if (!fd || !fe || !fm) { break; }
      files++;
      Coord3 x;
      double a, b;
      while (fd >> x[0] >> x[1] >> x[2] >> a >> b) { dofs[x] = {a, b}; }
      while (fe >> x[0] >> x[1] >> x[2] >> a) { elems[x] = a; }
      fm >> step >> t >> abs_tol;
   }
   MFEM_VERIFY(files > 0, "ReadDamageDump: no dump in " << dir);
   lo.HostWrite(); start.HostWrite(); Dg.HostWrite();
   for (size_t i = 0; i < dof_xyz.size(); i++)
   {
      auto it = dofs.find(dof_xyz[i]);
      MFEM_VERIFY(it != dofs.end(), "ReadDamageDump: dof at (" << dof_xyz[i][0] << ", "
                  << dof_xyz[i][1] << ", " << dof_xyz[i][2] << ") not in the dump");
      lo(i) = it->second[0];
      start(i) = it->second[1];
   }
   for (size_t e = 0; e < centroids.size(); e++)
   {
      auto it = elems.find(centroids[e]);
      MFEM_VERIFY(it != elems.end(), "ReadDamageDump: element at (" << centroids[e][0] << ", "
                  << centroids[e][1] << ", " << centroids[e][2] << ") not in the dump");
      Dg(e) = it->second;
   }
   return abs_tol;
}

} // namespace pff
} // namespace mfem

#endif
