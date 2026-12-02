// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// damage_step_kernels.hpp — the per-step loops of pff_driver's damage step
// as device kernels (phase G2, [damage_solver] assembly = "device"). Each one
// computes what the C2 host loop in pff_driver.cpp computes; free functions,
// since nvcc refuses extended lambdas inside main's lambdas.

#ifndef MFEM_PFF_DAMAGE_STEP_KERNELS_HPP
#define MFEM_PFF_DAMAGE_STEP_KERNELS_HPP

#include "mfem.hpp"
#include "../phasefield/phase_field_functions.hpp"
#include "../solver/bound_constrained_qp.hpp"

#include <algorithm>

namespace mfem
{
namespace pff
{

/// Dg(e) = pf.DrivingFrom(psi(e)) (the non-hydromech driving field).
inline void DrivingFromElements(const PhaseFieldModel &pf, const Vector &psi, Vector &Dg)
{
   const int ne = psi.Size();
   const PhaseFieldModel P = pf;
   const auto S = psi.Read();
   auto G = Dg.Write();
   mfem::forall(ne, [=] MFEM_HOST_DEVICE (int e) { G[e] = P.DrivingFrom(S[e]); });
}

/// out = max(a, b) entrywise (lo = max(d_old, seed)).
inline void MaxOf(const Vector &a, const Vector &b, Vector &out)
{
   const int n = a.Size();
   const auto A = a.Read();
   const auto B = b.Read();
   auto O = out.Write();
   mfem::forall(n, [=] MFEM_HOST_DEVICE (int i) { O[i] = fmax(A[i], B[i]); });
}

/// Inactive-set residual norm at x (the active set of BoundConstrainedQP);
/// act and w are work vectors of the size of x.
inline real_t InactiveResidualNormDevice(MPI_Comm comm, const Vector &x, const Vector &r,
                                         const Vector &lo, const Vector &hi,
                                         Vector &act, Vector &w)
{
   BoundConstrainedQP::MarkActive(x, r, lo, hi, act);
   const real_t loc = BoundConstrainedQP::MaskedSquares(r, act, w);
   real_t glob = 0.0;
   MPI_Allreduce(&loc, &glob, 1, MPITypeMap<real_t>::mpi_type, MPI_SUM, comm);
   return std::sqrt(glob);
}

/// Largest node_r - r_hole over the nodes with d >= thr (0 if none, and at
/// least 0, as the host loop that starts its maximum at 0).
inline real_t ExtentDevice(MPI_Comm comm, const Vector &d, const Vector &node_r, real_t thr,
                           real_t r_hole, Vector &w)
{
   const int n = d.Size();
   const auto Dd = d.Read();
   const auto R = node_r.Read();
   auto W = w.Write();
   mfem::forall(n, [=] MFEM_HOST_DEVICE (int i)
   {
      W[i] = Dd[i] >= thr ? fmax(R[i] - r_hole, 0.0) : 0.0;
   });
   real_t loc = n ? std::max(w.Max(), real_t(0.0)) : 0.0, glob = 0.0;
   MPI_Allreduce(&loc, &glob, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX, comm);
   return glob;
}

} // namespace pff
} // namespace mfem

#endif
