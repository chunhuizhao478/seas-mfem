// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// device_damage_operator.hpp — the damage problem of one staggered pass with
// the residual, b and A built by pff element kernels (mfem::forall), phase G2.
// Same problem as QsDamageOperator (MOOSE/RACCOON ADPFFDiffusion +
// ADPFFSource, p = 2; see qs_damage_operator.hpp), same quadrature rule:
//
//   r(x) = kappa K x + int Source(x, D) v,
//   A    = kappa K + M[SourceDerivative(0, D)],   b = -int Source(0, D) v.
//
// Why own kernels: MFEM 4.9.1's MassIntegrator PA/EA/FA and LinearForm fast
// assembly need tensor-product bases (simplices abort in
// FiniteElement::GetDofToQuad with DofToQuad::TENSOR, or the LinearForm falls
// back to the host loop); the production meshes are P1 simplices
// (/mnt/project-files/pff_g2/G2_PLAN.md, section 4a).
//
// D is the L2 order-0 driving field (one value per local element), as in
// pff_driver. The H1 space is order 1 on one element geometry (triangles,
// tetrahedra, quadrilaterals); conforming or nonconforming (the conforming
// prolongation P carries the hanging-node constraints).
//
// Residual: x -> P -> element restriction -> per element and quadrature point
//   r_e(i) = sum_q W(q,e) N(i,q) Source(sum_j N(j,q) x_e(j), D_e)
// -> restriction transpose -> P^T, plus kappa K x (hypre).
//
// A: one local (L-dof) SparseMatrix with the element graph, stored with the
// diagonal entry first in each row: HypreParMatrix's block-diagonal
// constructor aliases the local matrix and hypre_CSRMatrixReorder moves the
// diagonal first, writing J and data back (hypre.cpp:929-960), so a
// diagonal-first pattern keeps the stored positions valid (checked at the
// first assembly). Values by a deterministic gather (no atomics): entry k is
//   kappa K_loc[k] + sum_{c in contributions of k} G_c S1(D_{e_c}),
// G_c = sum_q W(q,e) N(i,q) N(j,q) (geometry only, computed once). Then the
// parallel matrix as in ParBilinearForm::ParallelAssemble (block diagonal,
// P^T A P unless P is the identity). K enters through K_loc, so no hypre Add.

#ifndef MFEM_PFF_DEVICE_DAMAGE_OPERATOR_HPP
#define MFEM_PFF_DEVICE_DAMAGE_OPERATOR_HPP

#include "mfem.hpp"
#include "../phasefield/phase_field_functions.hpp"

#include <algorithm>
#include <memory>
#include <vector>

namespace mfem
{
namespace pff
{

class DeviceDamageOperator
{
public:
   DeviceDamageOperator(ParFiniteElementSpace &fes, const PhaseFieldModel &pf,
                        const IntegrationRule &ir)
      : fes_(fes), pf_(pf), kappa_(pf.DiffusionCoefficient())
   {
      MFEM_VERIFY(pf.deg.p == 2.0, "DeviceDamageOperator: only p = 2 (a linear damage "
                  "residual) is implemented; p = " << pf.deg.p);
      MFEM_VERIFY(fes.GetVDim() == 1, "DeviceDamageOperator: scalar H1 space only");
      ParMesh &mesh = *fes.GetParMesh();
      ne_ = mesh.GetNE();
      nq_ = ir.GetNPoints();
      const Geometry::Type geom = mesh.GetTypicalElementGeometry();
      for (int e = 0; e < ne_; e++)
      {
         MFEM_VERIFY(mesh.GetElementGeometry(e) == geom, "DeviceDamageOperator: mixed element types");
      }
      MFEM_VERIFY(ne_ == 0 || fes.GetFE(0)->GetOrder() == 1, "DeviceDamageOperator: order 1 only");
      nd_ = ne_ ? fes.GetFE(0)->GetDof() : 0;
      MFEM_VERIFY(nd_ <= 8, "DeviceDamageOperator: at most 8 dofs per element (SourceTerm's ye[8])");

      // kappa K on true dofs (as QsDamageOperator) and its local element matrices.
      ConstantCoefficient kappa(kappa_);
      {
         ParBilinearForm k(&fes_);
         auto *di = new DiffusionIntegrator(kappa);
         di->SetIntRule(&ir);
         k.AddDomainIntegrator(di);
         k.Assemble();
         k.Finalize();
         K_.reset(k.ParallelAssemble());
      }

      // Basis values and W(q, e) = w_q |J(x_q)|.
      N_.SetSize(nd_ * nq_);
      W_.SetSize(nq_ * ne_);
      {
         auto Nh = N_.HostWrite();
         auto Wh = W_.HostWrite();
         Vector shape(nd_);
         for (int q = 0; q < nq_ && ne_; q++)
         {
            fes.GetFE(0)->CalcShape(ir.IntPoint(q), shape);
            for (int a = 0; a < nd_; a++) { Nh[a + nd_ * q] = shape(a); }
         }
         for (int e = 0; e < ne_; e++)
         {
            ElementTransformation &T = *mesh.GetElementTransformation(e);
            for (int q = 0; q < nq_; q++)
            {
               const IntegrationPoint &ip = ir.IntPoint(q);
               T.SetIntPoint(&ip);
               Wh[q + nq_ * e] = ip.weight * T.Weight();
            }
         }
      }

      // Local pattern: rows = L-dofs, diagonal first, then the other columns
      // ascending; element dofs in the order of the NATIVE element restriction.
      const int nl = fes.GetVSize();
      std::vector<std::vector<int>> cols(nl);
      Array<int> dofs;
      for (int e = 0; e < ne_; e++)
      {
         fes.GetElementDofs(e, dofs);
         for (int a = 0; a < nd_; a++)
            for (int b = 0; b < nd_; b++) { cols[dofs[a]].push_back(dofs[b]); }
      }
      Array<int> I(nl + 1);
      I[0] = 0;
      for (int r = 0; r < nl; r++)
      {
         auto &c = cols[r];
         std::sort(c.begin(), c.end());
         c.erase(std::unique(c.begin(), c.end()), c.end());
         if (c.empty()) { c.push_back(r); }   // a dof in no element: keep the diagonal
         auto it = std::find(c.begin(), c.end(), r);
         MFEM_VERIFY(it != c.end(), "DeviceDamageOperator: row without its diagonal");
         std::rotate(c.begin(), it, it + 1);   // diagonal first, the rest ascending
         I[r + 1] = I[r] + (int) c.size();
      }
      const int nnz = I[nl];
      Array<int> J(nnz);
      for (int r = 0; r < nl; r++)
         for (int k = 0; k < (int) cols[r].size(); k++) { J[I[r] + k] = cols[r][k]; }
      J_check_.SetSize(nnz);
      for (int k = 0; k < nnz; k++) { J_check_[k] = J[k]; }

      // Contributions per entry: (element, G) with G = sum_q W N_i N_j; and
      // kappa K_loc by entry from the DiffusionIntegrator element matrices.
      auto pos = [&](int r, int c)
      {
         for (int k = I[r]; k < I[r + 1]; k++) { if (J[k] == c) { return k; } }
         MFEM_ABORT("DeviceDamageOperator: entry not in the pattern");
         return -1;
      };
      std::vector<int> count(nnz, 0);
      for (int e = 0; e < ne_; e++)
      {
         fes.GetElementDofs(e, dofs);
         for (int a = 0; a < nd_; a++)
            for (int b = 0; b < nd_; b++) { count[pos(dofs[a], dofs[b])]++; }
      }
      cI_.SetSize(nnz + 1);
      cI_[0] = 0;
      for (int k = 0; k < nnz; k++) { cI_[k + 1] = cI_[k] + count[k]; }
      cE_.SetSize(cI_[nnz]);
      cG_.SetSize(cI_[nnz]);
      Kloc_.SetSize(nnz);
      {
         auto cEh = cE_.HostWrite();
         auto cGh = cG_.HostWrite();
         auto Kh = Kloc_.HostWrite();
         for (int k = 0; k < nnz; k++) { Kh[k] = 0.0; }
         std::vector<int> fill(nnz, 0);
         DiffusionIntegrator di(kappa);
         di.SetIntRule(&ir);
         DenseMatrix Ke;
         auto Nh = N_.HostRead();
         auto Wh = W_.HostRead();
         for (int e = 0; e < ne_; e++)
         {
            fes.GetElementDofs(e, dofs);
            di.AssembleElementMatrix(*fes.GetFE(e), *mesh.GetElementTransformation(e), Ke);
            for (int a = 0; a < nd_; a++)
               for (int b = 0; b < nd_; b++)
               {
                  const int k = pos(dofs[a], dofs[b]);
                  real_t g = 0.0;
                  for (int q = 0; q < nq_; q++)
                  {
                     g += Wh[q + nq_ * e] * Nh[a + nd_ * q] * Nh[b + nd_ * q];
                  }
                  const int c = cI_[k] + fill[k]++;
                  cEh[c] = e;
                  cGh[c] = g;
                  Kh[k] += Ke(a, b);
               }
         }
      }
      {
         int *Ih = new int[nl + 1];
         int *Jh = new int[nnz];
         real_t *Ah = new real_t[nnz];
         for (int r = 0; r <= nl; r++) { Ih[r] = I[r]; }
         for (int k = 0; k < nnz; k++) { Jh[k] = J[k]; Ah[k] = 0.0; }
         // not sorted: the diagonal comes first in each row. Copied into
         // MFEM-allocated memory (the host memory type may be a debug one).
         SparseMatrix tmp(Ih, Jh, Ah, nl, nl, false, false, false);
         Mloc_.reset(new SparseMatrix(tmp, true));
         tmp.LoseData();
         delete [] Ih;
         delete [] Jh;
         delete [] Ah;
      }
      cG_.UseDevice(true); Kloc_.UseDevice(true); N_.UseDevice(true); W_.UseDevice(true);

      R_ = fes.GetElementRestriction(ElementDofOrdering::NATIVE);
      xL_.SetSize(nl); rL_.SetSize(nl);
      xe_.SetSize(R_->Height()); re_.SetSize(R_->Height());
      xL_.UseDevice(true); rL_.UseDevice(true); xe_.UseDevice(true); re_.UseDevice(true);
      b_.SetSize(fes.GetTrueVSize());
      b_.UseDevice(true);
      zero_.SetSize(fes.GetTrueVSize());
      zero_.UseDevice(true);
      zero_ = 0.0;
   }

   /// r = kappa K x + int Source(x, D) v on true dofs.
   void Residual(const Vector &x, const Vector &D, Vector &r) const
   {
      SourceTerm(x, D, r);
      K_->AddMult(x, r);
   }

   /// A and b for the driving field D (element values).
   void Assemble(const Vector &D)
   {
      A_.reset();   // may alias Mloc_ (identity prolongation)
      FillLocal(D);
      OperatorHandle dA(Operator::Hypre_ParCSR);
      dA.MakeSquareBlockDiag(fes_.GetComm(), fes_.GlobalVSize(), fes_.GetDofOffsets(),
                             Mloc_.get());
      if (IsIdentityProlongation(fes_.GetProlongationMatrix()))
      {
         dA.SetOperatorOwner(false);
         A_.reset(dA.As<HypreParMatrix>());
      }
      else
      {
         OperatorHandle P(Operator::Hypre_ParCSR);
         P.ConvertFrom(fes_.Dof_TrueDof_Matrix());
         OperatorHandle Ah(Operator::Hypre_ParCSR);
         Ah.MakePtAP(dA, P);
         Ah.SetOperatorOwner(false);
         A_.reset(Ah.As<HypreParMatrix>());
      }
      // The block-diagonal constructor reorders (diagonal first) through the
      // alias: the pattern must be unchanged. Checked at the first assembly
      // (a host read of J; the pattern is the same at every assembly).
      if (!j_checked_)
      {
         j_checked_ = true;
         const int *Jh = Mloc_->HostReadJ();
         for (int k = 0; k < J_check_.Size(); k++)
         {
            MFEM_VERIFY(Jh[k] == J_check_[k], "DeviceDamageOperator: local pattern reordered at "
                        << k << " (stored positions would go stale)");
         }
      }
      // b = -int Source(0, D) v
      SourceTerm(zero_, D, b_);
      b_.Neg();
   }

   const HypreParMatrix &A() const { return *A_; }
   const HypreParMatrix &DiffusionMatrix() const { return *K_; }
   const Vector &b() const { return b_; }
   /// The local (L-dof) matrix given to the block-diagonal HypreParMatrix
   /// constructor (aliased or copied by hypre); for test diagnostics only.
   const SparseMatrix &LocalMatrix() const { return *Mloc_; }

   // nvcc: methods hosting mfem::forall must be public. Not part of the interface.

   /// r = P^T R^T [int Source(x, D) v]_e (no K term).
   void SourceTerm(const Vector &x, const Vector &D, Vector &r) const
   {
      fes_.GetProlongationMatrix()->Mult(x, xL_);
      R_->Mult(xL_, xe_);
      const int ND = nd_, NQ = nq_, NE = ne_;
      const PhaseFieldModel P = pf_;
      const auto Nq = Reshape(N_.Read(), ND, NQ);
      const auto Wq = Reshape(W_.Read(), NQ, NE);
      const auto De = D.Read();
      const auto X = Reshape(xe_.Read(), ND, NE);
      auto Y = Reshape(re_.Write(), ND, NE);
      mfem::forall(NE, [=] MFEM_HOST_DEVICE (int e)
      {
         real_t ye[8];
         for (int a = 0; a < ND; a++) { ye[a] = 0.0; }
         for (int q = 0; q < NQ; q++)
         {
            real_t xq = 0.0;
            for (int j = 0; j < ND; j++) { xq += Nq(j, q) * X(j, e); }
            const real_t s = Wq(q, e) * P.Source(xq, De[e]);
            for (int a = 0; a < ND; a++) { ye[a] += s * Nq(a, q); }
         }
         for (int a = 0; a < ND; a++) { Y(a, e) = ye[a]; }
      });
      R_->MultTranspose(re_, rL_);
      r.SetSize(fes_.GetTrueVSize());
      r.UseDevice(true);
      fes_.GetProlongationMatrix()->MultTranspose(rL_, r);
   }

   /// Local values: kappa K_loc + gathered element masses with S1(D_e).
   void FillLocal(const Vector &D)
   {
      const int NNZ = Kloc_.Size();
      const PhaseFieldModel P = pf_;
      const auto CI = cI_.Read();
      const auto CE = cE_.Read();
      const auto CG = cG_.Read();
      const auto KL = Kloc_.Read();
      const auto De = D.Read();
      auto Av = Mloc_->WriteData();
      mfem::forall(NNZ, [=] MFEM_HOST_DEVICE (int k)
      {
         real_t m = 0.0;
         for (int c = CI[k]; c < CI[k + 1]; c++) { m += CG[c] * P.SourceDerivative(0.0, De[CE[c]]); }
         Av[k] = KL[k] + m;
      });
   }

private:
   ParFiniteElementSpace &fes_;
   const PhaseFieldModel &pf_;
   real_t kappa_;
   int ne_ = 0, nq_ = 0, nd_ = 0;
   std::unique_ptr<HypreParMatrix> K_, A_;
   std::unique_ptr<SparseMatrix> Mloc_;
   Vector N_, W_, cG_, Kloc_, b_, zero_;
   Array<int> cI_, cE_, J_check_;
   const Operator *R_ = nullptr;
   bool j_checked_ = false;
   mutable Vector xL_, rL_, xe_, re_;
};

} // namespace pff
} // namespace mfem

#endif
