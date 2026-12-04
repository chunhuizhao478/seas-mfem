// Copyright (c) 2010-2025, Lawrence Livermore National Security, LLC.
//
// wave_initial_field.hpp — a start field for a wave run without a source
// (wave plan rev7, phase W1, gates D-1 and GD0).
//
//   u(x) = a sin(pi (x - x_lo)/L_x) sin(pi (y - y_lo)/L_y) sin(pi (z - z_lo)/L_z)
//
// on the mesh's bounding box [lo, hi], L = hi - lo; a is a constant vector
// (m).  The field is zero on the faces of the box.  The initial velocity is
// zero.  Deck: [initial_condition] kind = "box_sine", amplitude_m = [ax, ay, az].

#ifndef MFEM_SEAS_WAVE_INITIAL_FIELD_HPP
#define MFEM_SEAS_WAVE_INITIAL_FIELD_HPP

#include "mfem.hpp"

#include <cmath>

namespace mfem
{
namespace seas
{

/// Nodal projection of the box-sine field onto `fes` (the operator's space);
/// U gets the true-dof vector.  Collective (the bounding box is global).
inline void ProjectBoxSine(ParFiniteElementSpace &fes, const real_t amp[3], Vector &U)
{
   Vector lo, hi;
   fes.GetParMesh()->GetBoundingBox(lo, hi);
   const real_t a[3] = {amp[0], amp[1], amp[2]};
   const real_t l[3] = {lo(0), lo(1), lo(2)};
   const real_t L[3] = {hi(0) - lo(0), hi(1) - lo(1), hi(2) - lo(2)};
   VectorFunctionCoefficient cu(3, [a, l, L](const Vector &x, Vector &u)
   {
      const real_t s = std::sin(M_PI * (x(0) - l[0]) / L[0])
                       * std::sin(M_PI * (x(1) - l[1]) / L[1])
                       * std::sin(M_PI * (x(2) - l[2]) / L[2]);
      u.SetSize(3);
      for (int c = 0; c < 3; c++) { u(c) = a[c] * s; }
   });
   ParGridFunction gu(&fes);
   gu.ProjectCoefficient(cu);
   U = gu;
}

} // namespace seas
} // namespace mfem

#endif
