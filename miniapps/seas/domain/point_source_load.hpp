// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// point_source_load.hpp — the load of point moment-tensor sources for the
// wave driver (wave plan rev7, sections 2.5 to 2.8 and 5.2; phase W2).
// Theory: docs/features/cvmsi-wave/theory/point-source.md (T4 to T7).
//
// A point source k has a position x_s, a symmetric moment tensor M (mesh
// frame, N m), an origin time t0 and a Brune time function with corner
// frequency f_c.  Its load on the displacement unknowns is
//
//   F(t) += s(t - t0) b,     b_{a,i} = (1/n_c) M_ij d_j psi_a(x_s)
//
// for every node a of every element that holds x_s (a "copy"; n_c of them
// over all ranks: 1 inside an element, more on a face, edge or vertex).
//
//   setup   (collective) every local tetrahedron that holds a source gives
//           one copy: the physical gradients of its shape functions at the
//           point, times M.  n_c is the sum over the ranks; a source in no
//           element stops the run.  The entries are stored per unknown
//           (each unknown: its list of (source, value)), so that Add is one
//           race-free loop on the host or on the device;
//   Add     s_k(t) for each source on the host (a handful of numbers), then
//           one loop over the unknowns that carry a load.
//
// Limits: straight-sided tetrahedra; a 3-component space.  The load vector
// has the layout of the space's local vector (an L2 space has no shared
// unknowns, so this is also the true vector).

#ifndef MFEM_SEAS_POINT_SOURCE_LOAD_HPP
#define MFEM_SEAS_POINT_SOURCE_LOAD_HPP

#include "mfem.hpp"
#include "../dynamic/tet_point_search.hpp"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace mfem
{
namespace seas
{

/// One point source, as typed in the deck ([[source.point]]).
struct PointSourceSpec
{
   real_t x[3] = {0.0, 0.0, 0.0};                  ///< position, mesh frame (m)
   real_t m[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};   ///< Mxx Myy Mzz Mxy Mxz Myz (N m)
   real_t t0 = 0.0;                                ///< origin time (s)
   real_t fc = 0.0;                                ///< corner frequency (Hz)
};

class PointSourceLoad
{
public:
   /// The Brune time function s(tau) = 1 - (1 + w) exp(-w), w = 2 pi f_c tau,
   /// for tau > 0, else 0 (theory T3.3).  For w < 1 the formula loses digits
   /// (it is w^2/2 at small w, formed from numbers near 1), so its power
   /// series is summed there:
   ///   s = sum_{n >= 2} (-1)^n (n - 1) w^n / n!  =  w^2/2 - w^3/3 + w^4/8 - ...
   /// (from exp(-w) = sum (-w)^n / n!).  The terms fall at least as 1/n for
   /// w < 1; 24 terms leave less than 1e-22 of the first.
   static real_t Brune(real_t tau, real_t fc)
   {
      if (!(tau > 0.0)) { return 0.0; }
      const real_t w = 2.0 * M_PI * fc * tau;
      if (w >= 1.0) { return 1.0 - (1.0 + w) * std::exp(-w); }
      real_t term = 0.5 * w * w, sum = 0.0;   // n = 2: (n - 1) w^n / n!
      for (int n = 2; n <= 25; n++)
      {
         sum += term;
         // (n w^(n+1) / (n+1)!) / ((n - 1) w^n / n!) = n w / ((n - 1)(n + 1))
         term *= -w * n / ((n - 1.0) * (n + 1.0));
      }
      return sum;
   }

   /// The symmetric 3 x 3 tensor of the six deck components.
   static void Tensor(const real_t m[6], real_t M[3][3])
   {
      M[0][0] = m[0]; M[1][1] = m[1]; M[2][2] = m[2];
      M[0][1] = M[1][0] = m[3];
      M[0][2] = M[2][0] = m[4];
      M[1][2] = M[2][1] = m[5];
   }

   /// Collective.  `fes`: the displacement space of the operator.
   PointSourceLoad(const ParFiniteElementSpace &fes, const std::vector<PointSourceSpec> &src)
      : src_(src), ns_(static_cast<int>(src.size())), size_(fes.GetVSize())
   {
      ParMesh &pm = *fes.GetParMesh();
      MFEM_VERIFY(pm.Dimension() == 3 && fes.GetVDim() == 3,
                  "point sources: a 3-D mesh and a 3-component space are needed");
      MFEM_VERIFY(pm.GetNodes() == nullptr || pm.GetNodalFESpace()->GetMaxElementOrder() == 1,
                  "point sources: the mesh has curved elements; only straight-sided "
                  "tetrahedra are supported");
      for (int k = 0; k < ns_; k++)
      {
         MFEM_VERIFY(src_[k].fc > 0.0 && std::isfinite(src_[k].fc), "point source " << k
                     << ": f_c = " << src_[k].fc << " Hz must be > 0");
         MFEM_VERIFY(std::isfinite(src_[k].t0), "point source " << k << ": t0 is not finite");
      }

      // local copies: (source, unknown, value at n_c = 1)
      struct Entry { int dof, k; real_t v; };
      std::vector<Entry> ent;
      std::vector<int> nloc(ns_, 0);
      DenseMatrix dshape;
      Array<int> vdofs;
      for (int e = 0; e < pm.GetNE() && ns_ > 0; e++)
      {
         MFEM_VERIFY(pm.GetElementGeometry(e) == Geometry::TETRAHEDRON,
                     "point sources: element " << e << " is not a tetrahedron");
         real_t V[4][3], lo[3], hi[3];
         TetPointSearch::Corners(pm, e, V, lo, hi);
         for (int k = 0; k < ns_; k++)
         {
            real_t lam[4];
            if (!TetPointSearch::Holds(V, lo, hi, src_[k].x, lam)) { continue; }
            const IntegrationPoint ip = TetPointSearch::RefPoint(lam);
            const FiniteElement *fe = fes.GetFE(e);
            ElementTransformation *T = pm.GetElementTransformation(e);
            T->SetIntPoint(&ip);
            const int nd = fe->GetDof();
            dshape.SetSize(nd, 3);
            fe->CalcPhysDShape(*T, dshape);   // d psi_a / d x_j (theory T5.2)
            fes.GetElementVDofs(e, vdofs);
            real_t M[3][3];
            Tensor(src_[k].m, M);
            for (int i = 0; i < 3; i++)
            {
               for (int a = 0; a < nd; a++)
               {
                  const real_t b = M[i][0] * dshape(a, 0) + M[i][1] * dshape(a, 1)
                                   + M[i][2] * dshape(a, 2);   // theory T5.1
                  ent.push_back({vdofs[i * nd + a], k, b});
               }
            }
            nloc[k]++;
         }
      }
      local_copies_ = nloc;
      ncopies_.assign(ns_, 0);
      if (ns_ > 0)
      {
         MPI_Allreduce(nloc.data(), ncopies_.data(), ns_, MPI_INT, MPI_SUM, pm.GetComm());
      }
      for (int k = 0; k < ns_; k++)
      {
         MFEM_VERIFY(ncopies_[k] > 0, "point source " << k << " at (" << src_[k].x[0] << ", "
                     << src_[k].x[1] << ", " << src_[k].x[2] << ") m is in no element of the mesh");
      }

      // per unknown: its (source, value / n_c) list, unknowns in rising order
      std::stable_sort(ent.begin(), ent.end(),
                       [](const Entry &a, const Entry &b) { return a.dof < b.dof; });
      const int ne = static_cast<int>(ent.size());
      int nu = 0;
      for (int j = 0; j < ne; j++) { if (j == 0 || ent[j].dof != ent[j - 1].dof) { nu++; } }
      dof_.SetSize(nu); off_.SetSize(nu + 1); esrc_.SetSize(ne); eval_.SetSize(ne);
      for (int j = 0, u = -1; j < ne; j++)
      {
         MFEM_VERIFY(ent[j].dof >= 0 && ent[j].dof < size_, "point sources: unknown "
                     << ent[j].dof << " outside the vector of size " << size_);
         if (j == 0 || ent[j].dof != ent[j - 1].dof) { u++; dof_[u] = ent[j].dof; off_[u] = j; }
         esrc_[j] = ent[j].k;
         eval_(j) = ent[j].v / ncopies_[ent[j].k];   // theory T5.3
      }
      off_[nu] = ne;
      sval_.SetSize(ns_);
      sval_.UseDevice(true);
      eval_.UseDevice(true);
   }

   int NumSources() const { return ns_; }
   const PointSourceSpec &Source(int k) const { return src_[k]; }
   /// Elements holding source k (all ranks).
   int NumCopies(int k) const { return ncopies_[k]; }
   /// Elements of this rank holding source k.
   int LocalCopies(int k) const { return local_copies_[k]; }
   /// Unknowns of this rank that carry a load.
   int LocalLoadedUnknowns() const { return dof_.Size(); }

   /// F += sum_k s_k(t - t0_k) b_k (theory T7.1).  Not collective.  Runs
   /// where F lives (host or device).
   void Add(Vector &F, real_t t) const
   {
      if (ns_ == 0) { return; }
      MFEM_ASSERT(F.Size() == size_, "PointSourceLoad::Add: size " << F.Size() << " != " << size_);
      bool any = false;
      {
         real_t *s = sval_.HostWrite();
         for (int k = 0; k < ns_; k++)
         {
            s[k] = Brune(t - src_[k].t0, src_[k].fc);
            any = any || s[k] != 0.0;
         }
      }
      const int nu = dof_.Size();
      if (!any || nu == 0) { return; }
      const bool dev = F.UseDevice();
      const auto s = sval_.Read(dev);
      const auto dof = dof_.Read(dev);
      const auto off = off_.Read(dev);
      const auto es = esrc_.Read(dev);
      const auto ev = eval_.Read(dev);
      auto f = F.ReadWrite(dev);
      mfem::forall_switch(dev, nu, [=] MFEM_HOST_DEVICE (int u)
      {
         real_t a = 0.0;
         for (int j = off[u]; j < off[u + 1]; j++) { a += s[es[j]] * ev[j]; }
         f[dof[u]] += a;
      });
   }

   /// b = the local load vector of source k at full moment (s = 1), on the
   /// host; for tests and logs.
   void SourceVector(int k, Vector &b) const
   {
      b.SetSize(size_);
      b.UseDevice(false);
      b = 0.0;
      const int *dof = dof_.HostRead(), *off = off_.HostRead(), *es = esrc_.HostRead();
      const real_t *ev = eval_.HostRead();
      for (int u = 0; u < dof_.Size(); u++)
      {
         for (int j = off[u]; j < off[u + 1]; j++) { if (es[j] == k) { b(dof[u]) += ev[j]; } }
      }
   }

private:
   std::vector<PointSourceSpec> src_;
   int ns_ = 0, size_ = 0;
   std::vector<int> ncopies_, local_copies_;
   Array<int> dof_, off_, esrc_;   ///< loaded unknowns; their entry ranges; entry -> source
   Vector eval_;                   ///< entry values (N), already divided by n_c
   mutable Vector sval_;           ///< s_k(t) of the current call
};

} // namespace seas
} // namespace mfem

#endif
