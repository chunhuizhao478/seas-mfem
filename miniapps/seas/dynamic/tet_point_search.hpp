// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// tet_point_search.hpp — which straight-sided tetrahedra hold a point.
//
// Shared by the off-fault station writer (dynamic/body_station_writer.hpp)
// and the point-source load of the wave driver (domain/point_source_load.hpp;
// wave plan rev7, section 5.2).  The arithmetic is that of the station writer
// before the two shared it, moved here unchanged.
//
// A tetrahedron holds a point when the point is inside its bounding box
// (padded by 1e-6 of the box's longest side) and its four barycentric
// coordinates are >= -kTol.  A point on a shared face, edge or vertex is
// therefore held by every element that touches it.

#ifndef MFEM_SEAS_TET_POINT_SEARCH_HPP
#define MFEM_SEAS_TET_POINT_SEARCH_HPP

#include "mfem.hpp"

#include <algorithm>

namespace mfem
{
namespace seas
{

struct TetPointSearch
{
   /// Barycentric tolerance: a point counts as inside a tetrahedron when its
   /// four barycentric coordinates are >= -kTol.
   static constexpr real_t kTol = 1e-9;

   /// Barycentric coordinates of P in the tetrahedron with corners V[0..3];
   /// false when the tetrahedron is degenerate.
   static bool Barycentric(const real_t V[4][3], const real_t P[3], real_t lam[4])
   {
      real_t a[3], b[3], c[3], p[3];
      for (int d = 0; d < 3; d++)
      {
         a[d] = V[1][d] - V[0][d];
         b[d] = V[2][d] - V[0][d];
         c[d] = V[3][d] - V[0][d];
         p[d] = P[d] - V[0][d];
      }
      auto det3 = [](const real_t *x, const real_t *y, const real_t *z)
      {
         return x[0] * (y[1] * z[2] - y[2] * z[1]) - x[1] * (y[0] * z[2] - y[2] * z[0])
                + x[2] * (y[0] * z[1] - y[1] * z[0]);
      };
      const real_t det = det3(a, b, c);
      if (det == 0.0) { return false; }
      lam[1] = det3(p, b, c) / det;
      lam[2] = det3(a, p, c) / det;
      lam[3] = det3(a, b, p) / det;
      lam[0] = 1.0 - lam[1] - lam[2] - lam[3];
      return true;
   }

   /// The corners V of local element e of `mesh` and their bounding box.
   static void Corners(const Mesh &mesh, int e, real_t V[4][3], real_t lo[3], real_t hi[3])
   {
      Array<int> vert;
      mesh.GetElementVertices(e, vert);
      for (int i = 0; i < 4; i++)
      {
         const real_t *x = mesh.GetVertex(vert[i]);
         for (int d = 0; d < 3; d++)
         {
            V[i][d] = x[d];
            lo[d] = (i == 0) ? x[d] : std::min(lo[d], x[d]);
            hi[d] = (i == 0) ? x[d] : std::max(hi[d], x[d]);
         }
      }
   }

   /// True when the tetrahedron V (bounding box lo, hi) holds P; lam: the
   /// barycentric coordinates of P (set when true).
   static bool Holds(const real_t V[4][3], const real_t lo[3], const real_t hi[3],
                     const real_t P[3], real_t lam[4])
   {
      const real_t pad = 1e-6 * std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
      if (P[0] < lo[0] - pad || P[0] > hi[0] + pad || P[1] < lo[1] - pad
          || P[1] > hi[1] + pad || P[2] < lo[2] - pad || P[2] > hi[2] + pad) { return false; }
      if (!Barycentric(V, P, lam)) { return false; }
      return !(std::min({lam[0], lam[1], lam[2], lam[3]}) < -kTol);
   }

   /// The reference point of barycentric coordinates lam (clamped to the
   /// element): MFEM's tetrahedron has vertex 0 at the origin and vertices
   /// 1, 2, 3 on the axes.
   static IntegrationPoint RefPoint(const real_t lam[4])
   {
      IntegrationPoint ip;
      ip.Set3(std::max(lam[1], real_t(0.0)), std::max(lam[2], real_t(0.0)),
              std::max(lam[3], real_t(0.0)));
      return ip;
   }
};

} // namespace seas
} // namespace mfem

#endif
