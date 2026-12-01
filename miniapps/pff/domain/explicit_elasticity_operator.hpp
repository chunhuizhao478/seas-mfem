// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// explicit_elasticity_operator.hpp — the pieces of one explicit displacement
// step: lumped mass, lumped dashpot blocks, the pulse load vector and the
// split internal force (kernels/split_force_kernels.hpp).
//
// MOOSE objects (farms@cdms pulsepower/spe_hftc/code_{2d,3d}/elasticity_absorbing.i):
//   ADInertialForce            consistent mass rho (Newmark); pff lumps it (row sum).
//   ADDynamicStressDivergenceTensors (alpha = 0)
//                              sigma.grad(test) (1 + zeta/dt) - zeta/dt sigma_old.grad(test),
//                              i.e. F_int + zeta (F_int - F_int_old)/dt with the stored
//                              (degraded) stress of the previous step.
//   [BCs]/[Pressure] (ADPressure, use_displaced_mesh = false)
//                              residual p(t, x) n_c test, n the outward normal, so the
//                              load on the solid is -p n: b = -int Peak(x) n phi, times Shape(t).
//   FarmsNonReflectDashpotBC   int test rho (c_p v_n n_c + c_s (v_c - v_n n_c)) ds; pff
//                              lumps it per node (row sum over each face, normals of
//                              each face kept), a dim x dim block per node.
//
// All vectors here are true-dof vectors. The vector space is byNODES, so true dof
// (c, i) of the displacement is c * nt + i, with i the true dof of the scalar space.
//
// Device (G1): the per-step methods (DashpotForce, ApplySystem, AddMassForce,
// SolveAcceleration, KineticEnergy, MaxNodalSpeed, ZeroFixed) run as
// mfem::forall loops on device-resident data (M_, Cb_, the fixed-dof list),
// so a step moves no state-sized vector between host and device. Assembly
// stays on the host. The consistent mass Ms_ is one HypreParMatrix on the
// vector space (VectorMassIntegrator: blockdiag of the scalar mass, byNODES), so
// a product is one SpMV; the PCG of SolveConsistent, its operator and its Jacobi
// preconditioner are built once and reused (no device allocation per step).
// Ms_ is assembled on the host; its product stays on the device only with a
// GPU-enabled hypre. Its entries round as (s_i s_j) w (VectorMassIntegrator)
// instead of (w s_i) s_j (MassIntegrator): equal to round-off, not bit for bit.

#ifndef MFEM_PFF_EXPLICIT_ELASTICITY_OPERATOR_HPP
#define MFEM_PFF_EXPLICIT_ELASTICITY_OPERATOR_HPP

#include "mfem.hpp"
#include "../kernels/split_force_kernels.hpp"
#include "../loading/pulse_load.hpp"

#include <cmath>
#include <vector>

namespace mfem
{
namespace pff
{

struct ExplicitElasticityParams
{
   real_t K = 0.0, G = 0.0, density = 0.0;
   Decomposition decomposition = Decomposition::Spectral;
   PowerDegradation deg;
   Array<int> pressure_marker;    ///< boundary attributes with the pulse pressure
   Array<int> absorbing_marker;   ///< boundary attributes with Lysmer dashpots
   Array<int> confinement_marker; ///< boundary attributes with the constant confinement pressure
   real_t confinement_pressure = 0.0; ///< MOOSE Pressure BC, factor = confinement_pressure, from t = 0
   int quadrature_order = 2;
   /// Consistent mass (MOOSE ADInertialForce; [time] mass, the default) or the
   /// row sum; consistent solves M a = r by PCG each step and sets the CFL from
   /// M_c^{-1} K. The dashpots and the mass damping keep the lumped mass.
   bool consistent_mass = false;
   real_t Cp() const { return std::sqrt((K + 4.0 / 3.0 * G) / density); }
   real_t Cs() const { return std::sqrt(G / density); }
};

class ExplicitElasticityOperator
{
public:
   ExplicitElasticityOperator(ParFiniteElementSpace &vfes, ParFiniteElementSpace &sfes,
                              const ExplicitElasticityParams &p, const PulseLoad &pulse,
                              const Array<int> &fixed_tdofs)
      : vfes_(vfes), sfes_(sfes), p_(p), pulse_(pulse), fixed_(fixed_tdofs),
        force_(vfes, sfes, p.K, p.G, p.decomposition, p.deg, p.quadrature_order)
   {
      dim_ = vfes.GetParMesh()->Dimension();
      nt_ = sfes.GetTrueVSize();
      MFEM_VERIFY(vfes.GetTrueVSize() == dim_ * nt_, "vector/scalar true dofs do not match");
      AssembleLumpedMass();
      if (p_.consistent_mass) { AssembleConsistentMass(); }
      AssembleDashpots();
      AssemblePressure();
   }

   int Dim() const { return dim_; }
   int ScalarTrueSize() const { return nt_; }
   const Vector &LumpedMass() const { return M_; }     ///< per scalar true dof
   const Vector &PressureVector() const { return b_; } ///< -int Peak n phi (true dofs)
   /// -int P_c n phi on the confinement boundary (true dofs; zero without one).
   const Vector &ConfinementVector() const { return bc_; }
   const Array<int> &FixedTrueDofs() const { return fixed_; }
   const SplitForceKernel &Force() const { return force_; }

   /// F_int(U; D) and optionally int psi.
   void InternalForce(const Vector &U, const Vector &D, Vector &F, real_t *psi = nullptr) const
   {
      force_.Mult(U, D, F, psi);
   }

   /// f = C v (lumped dashpot force).
   void DashpotForce(const Vector &v, Vector &f) const
   {
      f.SetSize(v.Size());
      f.UseDevice(true);
      const int D = dim_, NT = nt_;
      const auto C = Cb_.Read();
      const auto V = v.Read();
      auto F = f.Write();
      mfem::forall(NT, [=] MFEM_HOST_DEVICE (int i)
      {
         for (int r = 0; r < D; r++)
         {
            real_t s = 0.0;
            for (int c = 0; c < D; c++) { s += C[(r * D + c) * NT + i] * V[c * NT + i]; }
            F[r * NT + i] = s;
         }
      });
   }

   /// x(t) = val on the fixed true dofs.
   void ZeroFixed(Vector &x, real_t val = 0.0) const
   {
      const int nf = fixed_.Size();
      if (nf == 0) { return; }
      const auto T = fixed_.Read();
      auto X = x.ReadWrite();
      mfem::forall(nf, [=] MFEM_HOST_DEVICE (int k) { X[T[k]] = val; });
   }

   /// y(t) = x(t) on the fixed true dofs.
   void CopyFixed(const Vector &x, Vector &y) const
   {
      const int nf = fixed_.Size();
      if (nf == 0) { return; }
      const auto T = fixed_.Read();
      const auto X = x.Read();
      auto Y = y.ReadWrite();
      mfem::forall(nf, [=] MFEM_HOST_DEVICE (int k) { Y[T[k]] = X[T[k]]; });
   }

   /// y = (M + h alpha M_L + h C_b) x (M consistent or lumped), y = x on the
   /// fixed dofs: the operator SolveAcceleration inverts.
   void ApplySystem(real_t h, real_t alpha, const Vector &x, Vector &y) const
   {
      y.SetSize(x.Size());
      y.UseDevice(true);
      // inertia M a (consistent or lumped) + h alpha M_L a + h C_b a: the mass
      // damping always uses the lumped mass (AddMassForce), so its implicit part
      // does too. One kernel after the (optional) SpMV.
      const int D = dim_, NT = nt_;
      const bool cons = (bool)Ms_;
      if (cons) { Ms_->Mult(x, y); }
      {
         const real_t ha = h * alpha;
         const auto M = M_.Read();
         const auto C = Cb_.Read();
         const auto X = x.Read();
         auto Y = cons ? y.ReadWrite() : y.Write();
         mfem::forall(NT, [=] MFEM_HOST_DEVICE (int i)
         {
            for (int r = 0; r < D; r++)
            {
               const int k = r * NT + i;
               if (!cons) { Y[k] = M[i] * X[k]; }
               Y[k] += ha * M[i] * X[k];
               real_t s = 0.0;
               for (int c = 0; c < D; c++) { s += C[(r * D + c) * NT + i] * X[c * NT + i]; }
               Y[k] += h * s;
            }
         });
      }
      CopyFixed(x, y);
   }

   /// f += alpha M v with the lumped mass.
   void AddMassForce(real_t alpha, const Vector &v, Vector &f) const
   {
      const int NT = nt_;
      const auto M = M_.Read();
      const auto V = v.Read();
      auto F = f.ReadWrite();
      mfem::forall(dim_ * NT, [=] MFEM_HOST_DEVICE (int k) { F[k] += alpha * M[k % NT] * V[k]; });
   }

   /// a = ((1 + h alpha) M + h C)^{-1} rhs per node (dim x dim solve where the
   /// node has a dashpot block), a = 0 on the fixed dofs.
   void SolveAcceleration(const Vector &rhs, real_t h, Vector &a, real_t alpha = 0.0) const
   {
      if (Ms_) { SolveConsistent(rhs, h, alpha, a); return; }
      a.SetSize(rhs.Size());
      a.UseDevice(true);
      const int D = dim_, NT = nt_;
      const auto M = M_.Read();
      const auto C = Cb_.Read();
      const auto HD = has_dashpot_.Read();
      const auto R = rhs.Read();
      auto Ao = a.Write();
      mfem::forall(NT, [=] MFEM_HOST_DEVICE (int i)
      {
         const real_t m = (1.0 + h * alpha) * M[i];
         if (!HD[i])
         {
            for (int c = 0; c < D; c++) { Ao[c * NT + i] = R[c * NT + i] / m; }
            return;
         }
         real_t A[9], r[3], x[3];
         for (int rr = 0; rr < D; rr++)
         {
            r[rr] = R[rr * NT + i];
            for (int c = 0; c < D; c++)
            {
               A[rr * 3 + c] = h * C[(rr * D + c) * NT + i] + (rr == c ? m : 0.0);
            }
         }
         SolveSmall(D, A, r, x);
         for (int c = 0; c < D; c++) { Ao[c * NT + i] = x[c]; }
      });
      ZeroFixed(a);
   }

   /// 1/2 v^T M v (lumped).
   real_t KineticEnergy(const Vector &v) const
   {
      if (Ms_)
      {
         tmp_.SetSize(v.Size());
         tmp_.UseDevice(true);
         Ms_->Mult(v, tmp_);
         return 0.5 * InnerProduct(vfes_.GetComm(), v, tmp_);
      }
      // 1/2 v . (M v), M v formed per true dof on the device
      const int NT = nt_;
      tmp_.SetSize(v.Size());
      tmp_.UseDevice(true);
      {
         const auto M = M_.Read();
         const auto V = v.Read();
         auto Y = tmp_.Write();
         mfem::forall(v.Size(), [=] MFEM_HOST_DEVICE (int k) { Y[k] = M[k % NT] * V[k]; });
      }
      return 0.5 * InnerProduct(vfes_.GetComm(), v, tmp_);
   }

   /// max over nodes of |v|.
   real_t MaxNodalSpeed(const Vector &v) const
   {
      const int D = dim_, NT = nt_;
      tmp_.SetSize(NT);
      tmp_.UseDevice(true);
      {
         const auto V = v.Read();
         auto Y = tmp_.Write();
         mfem::forall(NT, [=] MFEM_HOST_DEVICE (int i)
         {
            real_t s = 0.0;
            for (int c = 0; c < D; c++) { s += V[c * NT + i] * V[c * NT + i]; }
            Y[i] = s;
         });
      }
      real_t m = NT ? tmp_.Normlinf() : 0.0, g = 0.0;
      MPI_Allreduce(&m, &g, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX, vfes_.GetComm());
      return std::sqrt(g);
   }

   /// omega_max^2 of M^{-1} K (M lumped, or consistent with -cm; K the
   /// undamaged stiffness, D = 0) by power
   /// iteration; the fixed dofs are held at 0.
   real_t MaxEigenvalue(int iterations) const
   {
      Vector x(vfes_.GetTrueVSize()), y(x.Size()), D0(nt_);
      x.UseDevice(true); y.UseDevice(true); D0.UseDevice(true);
      D0 = 0.0;
      // Start vector from the node coordinates: independent of the partition.
      {
         const int D = dim_;
         VectorFunctionCoefficient f(D, [D](const Vector &X, Vector &y)
         {
            real_t s = 0.0;
            for (int k = 0; k < X.Size(); k++) { s += (1234.5 + 1000.0 * k) * X(k); }
            for (int c = 0; c < D; c++) { y(c) = std::sin(s * (1.0 + 0.37 * c) + 0.3 + c); }
         });
         ParGridFunction xg(&vfes_);
         xg.ProjectCoefficient(f);
         xg.GetTrueDofs(x);
      }
      ZeroFixed(x);
      real_t lam = 0.0;
      for (int k = 0; k < iterations; k++)
      {
         // normalise in the M norm (x^T M x = 2 KE(x); consistent M with -cm)
         x /= std::sqrt(2.0 * KineticEnergy(x));
         force_.Mult(x, D0, y);
         lam = InnerProduct(vfes_.GetComm(), x, y);   // Rayleigh quotient, x^T M x = 1
         if (Ms_)
         {
            ZeroFixed(y);
            SolveConsistent(y, 0.0, 0.0, x);         // x = M_c^{-1} K x
         }
         else
         {
            const int NT = nt_;
            const auto M = M_.Read();
            const auto Y = y.Read();
            auto X = x.Write();
            mfem::forall(x.Size(), [=] MFEM_HOST_DEVICE (int k) { X[k] = Y[k] / M[k % NT]; });
         }
         ZeroFixed(x);
      }
      return lam;
   }

   /// Peak pressure on the pressure boundary (max over its nodes of Peak(x)).
   real_t PeakOnPressureBoundary() const { return peak_max_; }

   // nvcc: a method that hosts an extended __host__ __device__ lambda
   // (mfem::forall) must not be private or protected, so the kernel hosts
   // below are public. Not part of the interface.
   /// (M_c + h alpha M_L + h C_b) a = rhs, a = 0 on the fixed dofs; PCG with
   /// the lumped (M + h C_b diag) as Jacobi preconditioner.
   void SolveConsistent(const Vector &rhs, real_t h, real_t alpha, Vector &a) const
   {
      const int n = rhs.Size();
      if (!cg_)
      {
         sys_.reset(new SystemOperator(*this, n));
         pdiag_.SetSize(n);
         pdiag_.UseDevice(true);
         pdiag_ = 1.0;
         // OperatorJacobiSmoother inverts the diagonal in Setup and keeps a
         // pointer to the essential-dof list (the member no_ess_)
         jac_.reset(new OperatorJacobiSmoother(pdiag_, no_ess_, 1.0));
         cg_.reset(new CGSolver(vfes_.GetComm()));
         cg_->SetOperator(*sys_);
         cg_->SetPreconditioner(*jac_);
         cg_->SetRelTol(1e-12);
         cg_->SetAbsTol(0.0);
         cg_->SetMaxIter(500);
         cg_->SetPrintLevel(0);
         bc_rhs_.SetSize(n);
         bc_rhs_.UseDevice(true);
         sys_h_ = sys_al_ = -1.0;
      }
      if (h != sys_h_ || alpha != sys_al_)
      {
         sys_h_ = h;
         sys_al_ = alpha;
         SystemDiagonal(h, alpha, pdiag_);
         jac_->Setup(pdiag_);
      }
      bc_rhs_ = rhs;
      ZeroFixed(bc_rhs_);
      a.SetSize(n);
      a.UseDevice(true);
      a = 0.0;
      cg_->Mult(bc_rhs_, a);
      MFEM_VERIFY(cg_->GetConverged(), "consistent-mass PCG did not converge (" << cg_->GetNumIterations()
                  << " iterations, |r| = " << cg_->GetFinalNorm() << ")");
      pcg_its_ += cg_->GetNumIterations();
      ZeroFixed(a);
   }

   /// d = diag of the lumped (M + h alpha M_L + h C_b), 1 on the fixed dofs:
   /// the Jacobi preconditioner of SolveConsistent.
   void SystemDiagonal(real_t h, real_t alpha, Vector &d) const
   {
      const int n = dim_ * nt_, D = dim_, NT = nt_;
      d.SetSize(n);
      d.UseDevice(true);
      const auto M = M_.Read();
      const auto C = Cb_.Read();
      auto P = d.Write();
      mfem::forall(n, [=] MFEM_HOST_DEVICE (int k)
      {
         const int c = k / NT, i = k % NT;
         P[k] = (1.0 + h * alpha) * M[i] + h * C[(c * D + c) * NT + i];
      });
      ZeroFixed(d, 1.0);
   }

   /// The consistent mass on the vector space (nullptr with the lumped mass).
   const HypreParMatrix *ConsistentMass() const { return Ms_.get(); }

   /// Total PCG iterations of the consistent-mass solves so far.
   long ConsistentMassIterations() const { return pcg_its_; }

private:
   int Block(int i, int r, int c) const { return (r * dim_ + c) * nt_ + i; }

   /// x = A^{-1} r for D = 1, 2, 3 (A row-major with stride 3), by the adjugate.
   static MFEM_HOST_DEVICE void SolveSmall(int D, const real_t *A, const real_t *r, real_t *x)
   {
      if (D == 1) { x[0] = r[0] / A[0]; return; }
      if (D == 2)
      {
         const real_t det = A[0] * A[4] - A[1] * A[3];
         x[0] = ( A[4] * r[0] - A[1] * r[1]) / det;
         x[1] = (-A[3] * r[0] + A[0] * r[1]) / det;
         return;
      }
      const real_t c00 = A[4] * A[8] - A[5] * A[7];
      const real_t c01 = A[5] * A[6] - A[3] * A[8];
      const real_t c02 = A[3] * A[7] - A[4] * A[6];
      const real_t det = A[0] * c00 + A[1] * c01 + A[2] * c02;
      const real_t i10 = A[2] * A[7] - A[1] * A[8];
      const real_t i11 = A[0] * A[8] - A[2] * A[6];
      const real_t i12 = A[1] * A[6] - A[0] * A[7];
      const real_t i20 = A[1] * A[5] - A[2] * A[4];
      const real_t i21 = A[2] * A[3] - A[0] * A[5];
      const real_t i22 = A[0] * A[4] - A[1] * A[3];
      // inverse = adj / det, adj(j, i) = cofactor(i, j)
      x[0] = (c00 * r[0] + i10 * r[1] + i20 * r[2]) / det;
      x[1] = (c01 * r[0] + i11 * r[1] + i21 * r[2]) / det;
      x[2] = (c02 * r[0] + i12 * r[1] + i22 * r[2]) / det;
   }

   void AssembleLumpedMass()
   {
      ParLinearForm m(&sfes_);
      ConstantCoefficient rho(p_.density);
      m.AddDomainIntegrator(new DomainLFIntegrator(rho));
      m.Assemble();
      M_.SetSize(nt_);
      m.ParallelAssemble(M_);
      M_.HostRead();
      for (int i = 0; i < nt_; i++)
      {
         MFEM_VERIFY(M_(i) > 0.0, "lumped mass is not positive at true dof " << i);
      }
      M_.UseDevice(true);
   }

   void AssembleConsistentMass()
   {
      // blockdiag of the scalar consistent mass on the byNODES vector space
      ParBilinearForm m(&vfes_);
      ConstantCoefficient rho(p_.density);
      auto *vm = new VectorMassIntegrator(rho);
      vm->SetVDim(dim_);   // the vector space has vdim = dim (not the default spaceDim)
      m.AddDomainIntegrator(vm);
      m.Assemble();
      m.Finalize();
      Ms_.reset(m.ParallelAssemble());
   }

   void AssembleDashpots()
   {
      ParMesh &mesh = *sfes_.GetParMesh();
      const int D = dim_;
      const real_t rho = p_.density, cp = p_.Cp(), cs = p_.Cs();
      std::vector<Vector> L(D * D);
      for (auto &v : L) { v.SetSize(sfes_.GetVSize()); v = 0.0; }
      Vector shape, nor(D);
      Array<int> dofs;
      for (int be = 0; be < mesh.GetNBE(); be++)
      {
         const int attr = mesh.GetBdrAttribute(be);
         if (p_.absorbing_marker.Size() == 0 || attr > p_.absorbing_marker.Size() ||
             !p_.absorbing_marker[attr - 1]) { continue; }
         const FiniteElement &fe = *sfes_.GetBE(be);
         ElementTransformation &T = *mesh.GetBdrElementTransformation(be);
         sfes_.GetBdrElementDofs(be, dofs);
         shape.SetSize(fe.GetDof());
         const IntegrationRule &ir = IntRules.Get(fe.GetGeomType(), 2);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            T.SetIntPoint(&ip);
            CalcOrtho(T.Jacobian(), nor);
            const real_t ds = nor.Norml2();
            fe.CalcShape(ip, shape);
            for (int r = 0; r < D; r++)
               for (int c = 0; c < D; c++)
               {
                  const real_t nn = nor(r) * nor(c) / (ds * ds);
                  const real_t blk = rho * (cp * nn + cs * ((r == c ? 1.0 : 0.0) - nn));
                  for (int a = 0; a < fe.GetDof(); a++)
                  {
                     L[r * D + c](dofs[a]) += ip.weight * ds * shape(a) * blk;
                  }
               }
         }
      }
      Cb_.SetSize(D * D * nt_);
      Vector tmp(nt_);
      for (int k = 0; k < D * D; k++)
      {
         sfes_.GetProlongationMatrix()->MultTranspose(L[k], tmp);
         tmp.HostRead();
         for (int i = 0; i < nt_; i++) { Cb_(k * nt_ + i) = tmp(i); }
      }
      has_dashpot_.SetSize(nt_);
      has_dashpot_ = 0;
      for (int i = 0; i < nt_; i++)
         for (int k = 0; k < D * D; k++)
            if (Cb_(k * nt_ + i) != 0.0) { has_dashpot_[i] = 1; }
      Cb_.UseDevice(true);
   }

   void AssemblePressure()
   {
      real_t peak = 0.0;
      AssembleBoundaryPressure(p_.pressure_marker,
                               [&](const real_t *x) { const real_t P = pulse_.Peak(x); peak = std::max(peak, P); return P; },
                               b_);
      MPI_Allreduce(&peak, &peak_max_, 1, MPITypeMap<real_t>::mpi_type, MPI_MAX,
                    vfes_.GetComm());
      const real_t Pc = p_.confinement_pressure;
      AssembleBoundaryPressure(p_.confinement_marker, [&](const real_t *) { return Pc; }, bc_);
   }

   /// out = -int P(x) n phi over the marked boundary (2-point Gauss on faces).
   template <typename PFun>
   void AssembleBoundaryPressure(const Array<int> &marker, PFun P_of, Vector &out)
   {
      ParMesh &mesh = *vfes_.GetParMesh();
      const int D = dim_;
      Vector bL(vfes_.GetVSize());
      bL = 0.0;
      Vector shape, nor(D);
      Array<int> vdofs;
      for (int be = 0; be < mesh.GetNBE(); be++)
      {
         const int attr = mesh.GetBdrAttribute(be);
         if (marker.Size() == 0 || attr > marker.Size() || !marker[attr - 1]) { continue; }
         FaceElementTransformations *ft = mesh.GetBdrFaceTransformations(be);
         MFEM_VERIFY(ft, "pressure boundary element " << be << " has no face transformation");
         const FiniteElement &fe = *vfes_.GetBE(be);
         vfes_.GetBdrElementVDofs(be, vdofs);
         const int nd = fe.GetDof();
         shape.SetSize(nd);
         const IntegrationRule &ir = IntRules.Get(fe.GetGeomType(), 2);
         for (int q = 0; q < ir.GetNPoints(); q++)
         {
            const IntegrationPoint &ip = ir.IntPoint(q);
            ft->SetAllIntPoints(&ip);
            // outward normal of element 1 (the solid), |nor| = surface Jacobian
            CalcOrtho(ft->Jacobian(), nor);
            Vector x(3);
            x = 0.0;
            Vector xd(x.GetData(), D);
            ft->Transform(ip, xd);
            const real_t P = P_of(x.GetData());
            fe.CalcShape(ip, shape);
            for (int c = 0; c < D; c++)
               for (int a = 0; a < nd; a++)
               {
                  bL(vdofs[a + c * nd]) -= ip.weight * P * nor(c) * shape(a);
               }
         }
      }
      out.SetSize(vfes_.GetTrueVSize());
      out.UseDevice(true);
      vfes_.GetProlongationMatrix()->MultTranspose(bL, out);
   }

   ParFiniteElementSpace &vfes_, &sfes_;
   ExplicitElasticityParams p_;
   const PulseLoad &pulse_;
   Array<int> fixed_;
   SplitForceKernel force_;
   int dim_ = 0, nt_ = 0;
   Vector M_, Cb_, b_, bc_;
   std::unique_ptr<HypreParMatrix> Ms_;
   Array<int> has_dashpot_;
   mutable Vector tmp_;   ///< device scratch (KineticEnergy, MaxNodalSpeed)
   /// (M + h alpha M_L + h C_b), the operator SolveConsistent inverts.
   struct SystemOperator : public Operator
   {
      const ExplicitElasticityOperator &o;
      SystemOperator(const ExplicitElasticityOperator &o_, int n) : Operator(n), o(o_) {}
      void Mult(const Vector &x, Vector &y) const override { o.ApplySystem(o.sys_h_, o.sys_al_, x, y); }
   };
   mutable std::unique_ptr<SystemOperator> sys_;
   mutable std::unique_ptr<OperatorJacobiSmoother> jac_;
   mutable std::unique_ptr<CGSolver> cg_;
   mutable Vector pdiag_, bc_rhs_;
   mutable real_t sys_h_ = -1.0, sys_al_ = -1.0;
   mutable long pcg_its_ = 0;
   const Array<int> no_ess_;   ///< empty essential-dof list of jac_ (it keeps a pointer)
   real_t peak_max_ = 0.0;
};

} // namespace pff
} // namespace mfem

#endif
