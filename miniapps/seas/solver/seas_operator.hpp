// Copyright (c) 2010-2025, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-806117.
//
// This file is part of the MFEM library. For more information and source code
// availability visit https://mfem.org.
//
// MFEM is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

#ifndef MFEM_SEAS_OPERATOR_HPP
#define MFEM_SEAS_OPERATOR_HPP

#include "mfem.hpp"
#include "../domain/domain_operator.hpp"
#include "../domain/antiplane_operator.hpp"
#include "../domain/elasticity_operator.hpp"
#include "../fault/rate_state_fault.hpp"
#include "../common/seas_types.hpp"
#include "../trace/face_trace_logger.hpp"
#include <iomanip>
#include "../common/mpi_context.hpp"
#include "../common/stage_timers.hpp"

#include <memory>
#include <cmath>
#include <functional>

namespace mfem
{
namespace seas
{

/// @brief SEAS quasi-dynamic time integration operator.
///
/// Couples the domain solver (Phase 2) with the fault operator (Phase 3)
/// for quasi-dynamic earthquake cycle simulation.
///
/// Inherits from TimeDependentOperator for use with MFEM ODE solvers
/// (RK4Solver, etc.).
///
/// The coupling flow in each Mult() call:
/// 1. Extract slip from state vector
/// 2. Solve domain problem with slip BC -> displacement u
/// 3. Compute traction on fault from u -> tau_qs
/// 4. Compute fault RHS (slip rate V and dtheta/dt) from stress balance
///
/// @tparam MeshType Either Mesh for serial or ParMesh for parallel
/// @tparam DomainOpType Domain operator type (default: AntiplaneDomainOperator)
/// @tparam FaultOpType Fault operator type (default: RateStateFaultOperator<MeshType>)
template <typename MeshType = Mesh,
          typename DomainOpType = AntiplaneDomainOperator<MeshType>,
          typename FaultOpType = RateStateFaultOperator<MeshType>>
class SEASQuasiDynamicOperator : public TimeDependentOperator
{
public:
   using GridFuncType = typename DomainOpType::GridFuncType;

   /// @brief Construct the SEAS quasi-dynamic operator.
   ///
   /// @param domain Domain operator (Phase 2) - owned externally
   /// @param fault Fault operator (Phase 3) - owned externally
   /// @param mpi_ctx MPI context for parallel reductions (optional)
   SEASQuasiDynamicOperator(DomainOpType *domain,
                             FaultOpType *fault,
                             MPIContext *mpi_ctx = nullptr);

   /// Destructor
   ~SEASQuasiDynamicOperator() override = default;

   /// @brief Initialize state vector at t=0.
   ///
   /// Follows Tandem's two-phase initialization:
   /// 1. PreInit: Set slip=0, theta=placeholder
   /// 2. Solve domain with zero slip to get initial traction
   /// 3. Init: Compute theta from stress equilibrium
   /// 4. Verify initial slip rate matches V_init
   ///
   /// @param[out] state State vector to initialize [fault->StateSize()]
   void SetInitialCondition(Vector &state);

   /// @brief Compute d(state)/dt = RHS(t, state).
   ///
   /// This is the main ODE function called by MFEM ODE solvers (e.g., RK4Solver).
   ///
   /// @param[in] state Current state [StateSize()]
   /// @param[out] rate Time derivatives [StateSize()]
   void Mult(const Vector &state, Vector &rate) const override;

   /// @brief PETSc TS explicit RHS callback.
   ///
   /// PetscODESolver routes explicit RHS evaluations through ExplicitMult().
   /// This operator is explicit and already defines its RHS in Mult(), so
   /// forward both code paths to the same implementation.
   void ExplicitMult(const Vector &state, Vector &rate) const override
   {
      Mult(state, rate);
   }

   /// @brief Get current displacement solution.
   ///
   /// With --qd-green the stages compute no displacement: call
   /// RefreshDisplacement() first to solve it for the last stage.
   const GridFuncType &GetDisplacement() const { return *u_gf_; }

   /// @brief QD speed item 3: with the Green's-function stage, solve the
   /// displacement of the last Mult() (its time and slip) once, through
   /// the stage operators, if no stage has done so since.  No-op
   /// otherwise.  The solve is timed in the stage timers' solve parts.
   /// Collective.
   void RefreshDisplacement() const
   {
      if (!qd_green_ || !u_stale_) { return; }
      domain_->SolveStage(green_last_t_, slip_, *u_gf_, green_T_,
                          qd_matrix_normal_ ? &green_Tn_ : nullptr);
      u_stale_ = false;
   }

   /// @brief Contact ([cycle.opening] mode = "contact", fault opening B5):
   /// RefreshDisplacement() with the opening as the third kernel slip
   /// component, so the slip matches the widened stage operators and the
   /// displacement carries the gap's elastic field.  Always re-solves: the
   /// open set moves the gap without a stage.  @a gap is the kernel opening
   /// per owned fault DOF [m].  Collective.
   void RefreshDisplacement(const Vector &gap) const
   {
      if (!qd_green_) { return; }
      const int nc = domain_->NumSlipComponents();
      const int n = domain_->GetNumOwnedFaultDOFs();
      MFEM_VERIFY(gap.Size() == n && slip_.Size() == nc * n,
                  "RefreshDisplacement(gap): gap size " << gap.Size()
                  << " and slip size " << slip_.Size() << " against " << n
                  << " owned fault DOFs x " << nc << " slip components");
      Vector slip3((nc + 1) * n);
      slip_.HostRead();
      gap.HostRead();
      slip3.HostWrite();
      for (int j = 0; j < n; j++)
      {
         for (int c = 0; c < nc; c++)
         {
            slip3((nc + 1) * j + c) = slip_(nc * j + c);
         }
         slip3((nc + 1) * j + nc) = gap(j);
      }
      domain_->SolveStage(green_last_t_, slip3, *u_gf_, green_T_,
                          qd_matrix_normal_ ? &green_Tn_ : nullptr);
      u_stale_ = false;
   }

   /// @brief Whether stages run through the Green's function (--qd-green).
   bool QDGreenActive() const { return qd_green_; }

   /// @brief Set displacement from checkpoint data.
   void SetDisplacement(const Vector &u) { *u_gf_ = u; }

   /// @brief Get traction at fault from last evaluation.
   const Vector &GetTraction() const { return traction_; }

   /// @brief Get elastic normal traction from last evaluation (owned DOFs).
   /// Only valid when elastic_sigma_n_ is true; empty otherwise.
   const Vector &GetNormalTraction() const { return normal_traction_; }

   /// @brief Whether elastic sigma_n feedback is active.
   bool ElasticSigmaNEnabled() const { return elastic_sigma_n_; }

   /// @brief Normal traction used by the last friction solve, or nullptr.
   ///
   /// Pairs with GetTraction(): both come from the same evaluation.  Returns
   /// &GetNormalTraction() when that evaluation passed elastic normal
   /// traction to the fault RHS (Mult() with elastic sigma_n on), and
   /// nullptr when it used the constant pre-stress sigma_n
   /// (SetInitialCondition(), or elastic sigma_n off).  Output code passes
   /// this to RateStateFaultOperator::RecomputeSlipRate() so the re-solved
   /// slip rate uses the same sigma_n_eff as the solver.
   const Vector *GetFrictionNormalTraction() const
   {
      return friction_used_normal_traction_ ? &normal_traction_ : nullptr;
   }

   /// @brief Get maximum slip rate from last evaluation (global in parallel).
   real_t GetMaxSlipRate() const
   {
      if (mpi_ctx_)
      {
         return fault_->GetGlobalMaxSlipRate();
      }
      return fault_->GetMaxSlipRate();
   }

   /// @brief Get the domain operator.
   const DomainOpType *GetDomain() const { return domain_; }

   /// @brief Get the fault operator.
   const FaultOpType *GetFault() const { return fault_; }

   /// v51: Zero dip traction component after ComputeTraction, before friction law.
   /// Tests whether the 21% cross-component contamination in {σ·n} causes the dip offset.
   void SetZeroDipTraction(bool v) { zero_dip_traction_ = v; }

   /// v51: Dump dip/strike traction ratio during coseismic (V_max > threshold).
   void SetDiagCoseismicDip(bool v, real_t v_threshold = 0.1)
   {
      diag_coseismic_dip_ = v;
      coseismic_v_threshold_ = v_threshold;
   }

   /// v51: Use elastic normal stress (sigma_n from displacement field)
   /// instead of constant sigma_n. Matches Tandem's DieterichRuinaAgeing.
   void SetElasticSigmaN(bool v) { elastic_sigma_n_ = v; }

   /// Time the parts of Mult() into @a timers (nullptr = no timing).  The
   /// domain solve's own parts are timed by the domain operator, which the
   /// caller points at the same object.
   void SetStageTimers(StageTimers *timers) { stage_timers_ = timers; }

   /// Called with the stage time t in Mult() just before the fault RHS
   /// (Chunhui Zhao, 2026-11-02: the sigma_n' relaxation fills the kernel's
   /// normal-stress reduction at t, cycle/normal_stress_relaxation.hpp).
   /// Empty (the default): nothing is called, every bit unchanged.
   void SetFrictionStageHook(std::function<void(real_t)> hook)
   {
      friction_stage_hook_ = std::move(hook);
   }

   /// Called in Mult() right after each Green's-function stage, with the
   /// stage time, the slip it used and the traction (and normal traction,
   /// or nullptr) it produced, all on owned fault DOFs; the hook may change
   /// all three (Chunhui Zhao, 2026-11-04: "start version A", fault opening
   /// design rev 1.1: the open-set solve of cycle/fault_opening.hpp).  The
   /// check against the solve path, RefreshDisplacement() and the friction
   /// see what the hook left.  Empty (the default): nothing is called, every
   /// bit unchanged.
   using GreenStageHook = std::function<void(real_t, Vector &, Vector &, Vector *)>;
   void SetGreenStageHook(GreenStageHook hook) { green_stage_hook_ = std::move(hook); }

   /// The slip of the last Mult() (owned fault DOFs), after the
   /// Green's-function stage hook.
   const Vector &GetStageSlip() const { return slip_; }

   /// Set face tracer (non-owning pointer, caller manages lifetime).
   void SetFaceTracer(FaceTraceLogger<MeshType> *tracer)
   {
      face_tracer_ = tracer;
   }

   /// GPU plan G2 (--qd-operators): run each stage through the domain's
   /// prebuilt operators (true) or the face loops (false, the default).
   /// true builds the operators now, with N_u, N_δ when elastic sigma_n is
   /// on, so call it after SetElasticSigmaN().  SetInitialCondition() and
   /// the face tracer's decomposed traction stay on the loops.
   /// Fault opening version B, B3: @a slip_comps = 3 builds them with the
   /// opening columns (the contact mode's unit g columns, QDUnitColumn);
   /// the stage path itself stays tangential (the dense G keeps 2 columns
   /// per DOF, D-B6).  2 (the default) is today's build, unchanged.
   void SetQDOperators(bool matrix, int slip_comps = 2)
   {
      if (matrix) { domain_->BuildQDStageOperators(elastic_sigma_n_, slip_comps); }
      qd_matrix_ = matrix;
      qd_matrix_normal_ = elastic_sigma_n_;
   }

   /// QD speed item 3 (--qd-green, opt-in): run each stage as
   /// T = G·δ + t·T_D through the discrete Green's function, built (or read
   /// from config.cache_path) now from the stage operators, so call it
   /// after SetQDOperators(true).  Valid only while K is constant (linear
   /// elastic bulk, fixed mesh) and g(t) = t·ĝ; the build checks the
   /// loading and compares G with a solve.  @a check_every > 0: every that
   /// many stages, also run the solve path and report the difference.
   void SetQDGreen(const QDGreenConfig &config, int check_every)
   {
      MFEM_VERIFY(qd_matrix_, "--qd-green needs --qd-operators matrix");
      domain_->BuildQDGreen(config);
      qd_green_ = true;
      green_check_every_ = check_every;
   }

   /// Checks of --qd-green-check so far: count and the largest relative
   /// differences (shear, normal) to the solve path.  Prints on the root.
   void PrintQDGreenCheckSummary(std::ostream &os) const
   {
      if (!qd_green_ || (mpi_ctx_ && !mpi_ctx_->IsRoot())) { return; }
      os << "[QD-GREEN] stages " << green_stages_ << ", checks "
         << green_checks_;
      if (green_checks_ > 0)
      {
         os << ", largest rel. difference to the solve path: shear "
            << std::scientific << std::setprecision(3) << green_check_max_s_;
         if (qd_matrix_normal_) { os << ", normal " << green_check_max_n_; }
         os << std::defaultfloat;
      }
      os << "\n";
      os.flush();
   }

private:
   DomainOpType *domain_;
   FaultOpType *fault_;
   MPIContext *mpi_ctx_ = nullptr;

   /// Displacement grid function (solution of domain problem)
   std::unique_ptr<GridFuncType> u_gf_;

   /// Work vectors (mutable for use in const Mult)
   mutable Vector slip_;
   mutable Vector local_slip_;
   mutable Vector traction_;
   mutable Vector local_traction_;
   mutable Vector normal_traction_;  // v51: elastic T_n for sigma_n feedback
   mutable Vector local_normal_traction_;

   StageTimers *stage_timers_ = nullptr;
   std::function<void(real_t)> friction_stage_hook_;   ///< SetFrictionStageHook
   GreenStageHook green_stage_hook_;                    ///< SetGreenStageHook

   // Face tracer decomposition vectors (allocated only when tracer is active)
   FaceTraceLogger<MeshType> *face_tracer_ = nullptr;
   mutable Vector local_traction_stress_, local_traction_correction_;
   mutable Vector local_jump_residual_;
   mutable Vector local_normal_stress_, local_normal_corr_;
   mutable Vector traction_stress_, traction_correction_, jump_residual_;
   mutable Vector normal_stress_, normal_corr_;

   // v57 MPI diagnostic: fire once on first non-zero slip
   mutable bool mpi_diag_done_ = true;  // v58: disabled by default

   // GPU plan G2: stages through the domain's stage operators
   bool qd_matrix_ = false;
   bool qd_matrix_normal_ = false;  // elastic sigma_n when they were built

   // QD speed item 3: stages through the Green's function
   bool qd_green_ = false;
   int green_check_every_ = 0;
   mutable long long green_stages_ = 0, green_checks_ = 0;
   mutable real_t green_check_max_s_ = 0.0, green_check_max_n_ = 0.0;
   mutable real_t green_last_t_ = 0.0;
   mutable bool u_stale_ = false;   // u_gf_ older than the last stage
   mutable Vector green_T_, green_Tn_;
   /// --qd-green-check: the solve path at the last stage's time and slip,
   /// compared with traction_ / normal_traction_.  Collective.
   void CheckGreenStage() const;

   // v51 flags
   bool zero_dip_traction_ = false;
   // v54: default ON to match Tandem's DieterichRuinaBase.h:87
   // (sigma_n = -sn_elastic + SnPre). Previously off by default (v51).
   bool elastic_sigma_n_ = true;
   /// Whether the last fault_->ComputeRHS() call received normal_traction_
   /// (see GetFrictionNormalTraction()).
   mutable bool friction_used_normal_traction_ = false;
   bool diag_coseismic_dip_ = false;
   mutable bool diag_coseismic_dip_done_ = false;
   real_t coseismic_v_threshold_ = 0.1;
};

// ============================================================================
// Implementation
// ============================================================================

template <typename MeshType, typename DomainOpType, typename FaultOpType>
SEASQuasiDynamicOperator<MeshType, DomainOpType, FaultOpType>::SEASQuasiDynamicOperator(
   DomainOpType *domain,
   FaultOpType *fault,
   MPIContext *mpi_ctx)
   : TimeDependentOperator(fault->StateSize()),
     domain_(domain), fault_(fault), mpi_ctx_(mpi_ctx)
{
   MFEM_VERIFY(domain_ != nullptr, "Domain operator must not be null");
   MFEM_VERIFY(fault_ != nullptr, "Fault operator must not be null");

   // Allocate displacement grid function on the domain FE space
   u_gf_ = std::make_unique<GridFuncType>(&domain_->GetFESpace());
   *u_gf_ = 0.0;

   // Allocate work vectors (sized for slip/traction components)
   slip_.SetSize(fault_->SlipSize());
   // GPU plan G4: GetSlip fills slip_ on the device when there is one.
   slip_.UseDevice(true);
   local_slip_.SetSize(domain_->NumSlipComponents() * domain_->GetNumFaultDOFs());
   traction_.SetSize(fault_->TractionSize());
   local_traction_.SetSize(domain_->NumSlipComponents() * domain_->GetNumFaultDOFs());
   local_normal_traction_.SetSize(domain_->GetNumFaultDOFs());
}

template <typename MeshType, typename DomainOpType, typename FaultOpType>
void SEASQuasiDynamicOperator<MeshType, DomainOpType, FaultOpType>::CheckGreenStage() const
{
   domain_->SolveStage(green_last_t_, slip_, *u_gf_, green_T_,
                       qd_matrix_normal_ ? &green_Tn_ : nullptr);
   u_stale_ = false;
   auto rel = [this](const Vector &a, const Vector &b)
   {
      real_t num = 0.0, den = 0.0;
      a.HostRead();
      b.HostRead();
      for (int i = 0; i < a.Size(); i++)
      {
         num = std::max(num, std::abs(a(i) - b(i)));
         den = std::max(den, std::abs(b(i)));
      }
      if (mpi_ctx_)
      {
         num = mpi_ctx_->GlobalMax(num);
         den = mpi_ctx_->GlobalMax(den);
      }
      return den > 0.0 ? num / den : num;
   };
   const real_t rs = rel(traction_, green_T_);
   const real_t rn = qd_matrix_normal_ ? rel(normal_traction_, green_Tn_)
                                       : 0.0;
   green_checks_++;
   green_check_max_s_ = std::max(green_check_max_s_, rs);
   green_check_max_n_ = std::max(green_check_max_n_, rn);
   if (!mpi_ctx_ || mpi_ctx_->IsRoot())
   {
      std::cout << "[QD-GREEN] check at stage " << green_stages_ << " (t = "
                << std::scientific << std::setprecision(6) << green_last_t_
                << " s): rel. difference to the solve path shear "
                << std::setprecision(3) << rs;
      if (qd_matrix_normal_) { std::cout << ", normal " << rn; }
      std::cout << std::defaultfloat << "\n";
   }
}

template <typename MeshType, typename DomainOpType, typename FaultOpType>
void SEASQuasiDynamicOperator<MeshType, DomainOpType, FaultOpType>::SetInitialCondition(Vector &state)
{
   MFEM_VERIFY(state.Size() == fault_->StateSize(),
               "State vector size mismatch: got " << state.Size()
               << ", expected " << fault_->StateSize());

   // Phase 1: Pre-initialize (slip=0, theta=placeholder)
   fault_->PreInit(state);

   // Phase 2: Solve domain with zero slip to get initial traction
   fault_->GetSlip(state, slip_);
   domain_->ExpandOwnedToLocalFault(slip_, local_slip_, domain_->NumSlipComponents());
   domain_->Solve(0.0, local_slip_, *u_gf_);
   domain_->ComputeTraction(*u_gf_, local_slip_, local_traction_);
   domain_->RestrictToOwnedFault(local_traction_, traction_,
                                 domain_->NumSlipComponents());

   // Phase 3: Initialize theta from stress equilibrium
   //   tau0 + traction = sigma_n * f(V_init, theta) + eta * V_init
   // V_max is recomputed below after the verification re-solve
   real_t V_max = fault_->Init(traction_, state);

   // Phase 4: Verify initial slip rate
   // Re-solve domain and recompute traction with updated state
   fault_->GetSlip(state, slip_);
   domain_->ExpandOwnedToLocalFault(slip_, local_slip_, domain_->NumSlipComponents());
   domain_->Solve(0.0, local_slip_, *u_gf_);
   domain_->ComputeTraction(*u_gf_, local_slip_, local_traction_);
   domain_->RestrictToOwnedFault(local_traction_, traction_,
                                 domain_->NumSlipComponents());

   // Compute RHS to populate slip rates
   Vector rate_temp(fault_->StateSize());
   fault_->ComputeRHS(traction_, state, rate_temp);
   friction_used_normal_traction_ = false;

   // Use global V_max in parallel, local in serial
   V_max = GetMaxSlipRate();

   // Verify stress equilibrium (local check, each rank verifies its own DOFs)
   real_t eq_error = fault_->VerifyStressEquilibrium(traction_, state);
   if (mpi_ctx_)
   {
      eq_error = mpi_ctx_->GlobalMax(eq_error);
   }
   MFEM_VERIFY(eq_error < 1e-6,
               "Initial stress equilibrium error too large: " << eq_error);

   // v58 diagnostic: dump post-init state at fault-tip DOFs (disabled for production)
   if (false)
   {
      const auto *geom = fault_->GetGeometry();
      if (geom)
      {
         const Vector &x2 = geom->GetCoordsX2();
         const Vector &x3 = geom->GetCoordsX3();
         const Vector &a_val = geom->GetAValues();
         const Vector &slip_rate = fault_->GetSlipRate();
         int num_nodes = fault_->NumNodes();

         for (int i = 0; i < num_nodes; i++)
         {
            if (std::abs(x2(i)) > 45000.0 && x3(i) < 3000.0)
            {
               int rank = mpi_ctx_ ? mpi_ctx_->Rank() : 0;
               // State: [slip_dip, slip_strike, psi] per node for BP5
               real_t psi0 = state(i * 3 + 2);  // BP5: 3 state per node
               mfem::out << std::scientific << std::setprecision(10)
                         << "[TIP-POST] rank=" << rank
                         << " dof=" << i
                         << " x2=" << x2(i)
                         << " x3=" << x3(i)
                         << " a=" << a_val(i)
                         << " psi0=" << psi0
                         << " V=(" << slip_rate(2*i) << ","
                         << slip_rate(2*i+1) << ")"
                         << " traction=(" << traction_(2*i) << ","
                         << traction_(2*i+1) << ")"
                         << "\n";
            }
         }
      }
   }

   // Log initial slip rate comparison (use global V_ref in parallel).
   // For BP5-QD, the nucleation zone has δτ overstress so V_max > V_nuc
   // is expected and correct — do not assert.
   {
      real_t V_ref = fault_->GetReferenceVInit();
      if (mpi_ctx_)
      {
         V_ref = mpi_ctx_->GlobalMax(V_ref);
      }
      if (mpi_ctx_ == nullptr || mpi_ctx_->IsRoot())
      {
         mfem::out << "  Initial V_max = " << V_max
                   << ", V_ref (max V_init) = " << V_ref << "\n";
      }
   }
}

template <typename MeshType, typename DomainOpType, typename FaultOpType>
void SEASQuasiDynamicOperator<MeshType, DomainOpType, FaultOpType>::Mult(
   const Vector &state, Vector &rate) const
{
   ScopedStageTimer stage_timer(stage_timers_, StageTimers::StageTotal);

   // 1. Extract slip from state vector
   if (stage_timers_) { stage_timers_->Start(StageTimers::SlipExpand); }
   // GPU plan G4: GetSlip and the fault RHS read state where it is (under
   // PETSc TS on a GPU, a PetscParVector on the device), so nothing
   // state-sized crosses to the host here.
   fault_->GetSlip(state, slip_);

   // Debug: check for NaN in slip before domain solve
#ifndef NDEBUG
   if (Device::Allows(Backend::DEVICE_MASK) && slip_.UseDevice())
   {
      // On a device the slip stays there: the loop below would copy it
      // to the host in every stage (UCERF 3-D plan Q1.4d, Horizon job
      // 115125: one device-to-host copy of the slip per stage, in
      // seas:slip_expand).  The sum of squares is computed on the device; a
      // NaN or Inf entry makes it non-finite, so none is missed.  (It also
      // overflows if the entries reach about 1e152 m, which then aborts
      // although every entry is finite.)
      const real_t s2 = slip_ * slip_;
      MFEM_VERIFY(std::isfinite(s2), "NaN/Inf in the slip (sum of squares "
                  << s2 << "; on a GPU the DOF is not located)");
   }
   else
   {
      slip_.HostRead();
      for (int i = 0; i < slip_.Size(); i++)
      {
         MFEM_VERIFY(std::isfinite(slip_(i)),
            "NaN/Inf in slip at DOF " << i << ": " << slip_(i));
      }
   }
#endif

   if (qd_green_)
   {
      // QD speed item 3: T = G·δ + t·T_D, T_n likewise; no volume solve,
      // so u_gf_ is left as it was (RefreshDisplacement()).
      MFEM_VERIFY(!(face_tracer_ && face_tracer_->IsActive()),
                  "--qd-green: the face tracer needs the decomposed "
                  "traction of the face loops");
      MFEM_VERIFY(qd_matrix_normal_ == elastic_sigma_n_,
                  "--qd-green: elastic sigma_n changed after G was built");
      if (stage_timers_) { stage_timers_->Stop(StageTimers::SlipExpand); }
      domain_->GreenStage(t, slip_, traction_,
                          elastic_sigma_n_ ? &normal_traction_ : nullptr);
      if (green_stage_hook_)
      {
         green_stage_hook_(t, slip_, traction_,
                           elastic_sigma_n_ ? &normal_traction_ : nullptr);
      }
      green_last_t_ = t;
      u_stale_ = true;
      green_stages_++;
      if (green_check_every_ > 0 && green_stages_ % green_check_every_ == 0)
      {
         CheckGreenStage();
      }
   }
   else if (qd_matrix_)
   {
      // GPU plan G2: b = B·δ + D·g(t), solve, T = C_u·u + C_δ·δ and
      // T_n = N_u·u + N_δ·δ on owned fault DOFs (no local fault vectors).
      MFEM_VERIFY(!(face_tracer_ && face_tracer_->IsActive()),
                  "--qd-operators matrix: the face tracer needs the "
                  "decomposed traction of the face loops; use "
                  "--qd-operators loops");
      MFEM_VERIFY(qd_matrix_normal_ == elastic_sigma_n_,
                  "--qd-operators matrix: elastic sigma_n changed after "
                  "the stage operators were built");
      if (stage_timers_) { stage_timers_->Stop(StageTimers::SlipExpand); }
      domain_->SolveStage(t, slip_, *u_gf_, traction_,
                          elastic_sigma_n_ ? &normal_traction_ : nullptr);
   }
   else
   {
      // 2. Solve domain problem with slip BC
      domain_->ExpandOwnedToLocalFault(slip_, local_slip_, domain_->NumSlipComponents());
      if (stage_timers_) { stage_timers_->Stop(StageTimers::SlipExpand); }
      domain_->Solve(t, local_slip_, *u_gf_);

      // 3. Compute traction at fault from displacement
      // v51: optionally compute elastic normal traction for sigma_n feedback
      if (stage_timers_) { stage_timers_->Start(StageTimers::Traction); }
      if (face_tracer_ && face_tracer_->IsActive())
      {
         // GPU plan G4: the tracer reads the fault vectors on the host every
         // stage, which a GPU run must not do.
         MFEM_VERIFY(!Device::Allows(Backend::CUDA_MASK | Backend::HIP_MASK),
                     "the face tracer reads the fault vectors on the host "
                     "every stage; run it without a GPU device");
         // Decomposed traction for face tracer (including normal decomposition)
         domain_->ComputeTractionDiagnostics(
            *u_gf_, local_slip_, local_traction_,
            local_traction_stress_, local_traction_correction_,
            local_jump_residual_,
            elastic_sigma_n_ ? &local_normal_traction_ : nullptr,
            elastic_sigma_n_ ? &local_normal_stress_ : nullptr,
            elastic_sigma_n_ ? &local_normal_corr_ : nullptr);
         domain_->RestrictToOwnedFault(local_traction_, traction_,
                                       domain_->NumSlipComponents());
         domain_->RestrictToOwnedFault(local_traction_stress_, traction_stress_,
                                       domain_->NumSlipComponents());
         domain_->RestrictToOwnedFault(local_traction_correction_,
                                       traction_correction_,
                                       domain_->NumSlipComponents());
         domain_->RestrictToOwnedFault(local_jump_residual_, jump_residual_,
                                       domain_->NumSlipComponents());
         if (elastic_sigma_n_)
         {
            domain_->RestrictToOwnedFault(local_normal_traction_,
                                          normal_traction_);
            domain_->RestrictToOwnedFault(local_normal_stress_,
                                          normal_stress_);
            domain_->RestrictToOwnedFault(local_normal_corr_,
                                          normal_corr_);
         }
      }
      else
      {
         domain_->ComputeTraction(*u_gf_, local_slip_, local_traction_,
                                  elastic_sigma_n_ ? &local_normal_traction_
                                                   : nullptr);
         domain_->RestrictToOwnedFault(local_traction_, traction_,
                                       domain_->NumSlipComponents());
         if (elastic_sigma_n_)
         {
            domain_->RestrictToOwnedFault(local_normal_traction_,
                                          normal_traction_);
         }
      }
      if (stage_timers_) { stage_timers_->Stop(StageTimers::Traction); }
   }

   // v57 MPI diagnostic: print norms on first non-zero-slip evaluation
   // (face loops only: it reads the local fault vectors)
   if (!mpi_diag_done_ && !qd_matrix_)
   {
      real_t slip_norm = local_slip_.Normlinf();
      if (mpi_ctx_) { slip_norm = mpi_ctx_->GlobalMax(slip_norm); }
      if (slip_norm > 1e-30)
      {
         mpi_diag_done_ = true;
         real_t u_norm = u_gf_->Normlinf();
         real_t trac_norm = local_traction_.Normlinf();
         if (mpi_ctx_)
         {
            u_norm = mpi_ctx_->GlobalMax(u_norm);
            trac_norm = mpi_ctx_->GlobalMax(trac_norm);
         }
         if (mpi_ctx_ == nullptr || mpi_ctx_->IsRoot())
         {
            mfem::out << "[MPI-DIAG] First non-zero-slip Mult:\n"
                      << "  ||slip||_inf=" << std::scientific << std::setprecision(15)
                      << slip_norm << "\n"
                      << "  ||u||_inf=" << u_norm << "\n"
                      << "  ||traction||_inf=" << trac_norm << "\n";
         }
      }
   }

   // v51: Zero dip traction component (index 0 of each DOF's [dip, strike] pair)
   if (zero_dip_traction_)
   {
      // GPU plan G4: a kernel, on the device when there is one.
      const bool use_dev = Device::Allows(Backend::DEVICE_MASK);
      real_t *T = traction_.ReadWrite(use_dev);
      forall_switch(use_dev, traction_.Size() / 2,
                    [=] MFEM_HOST_DEVICE (int i)
      {
         T[2 * i] = 0.0;  // tau_dip = 0
      });
   }

   // v51: Dump dip/strike traction ratio during coseismic phase
   if (diag_coseismic_dip_ && !diag_coseismic_dip_done_)
   {
      // Check if V_max exceeds coseismic threshold
      real_t v_max = fault_->GetMaxSlipRate();
      if (mpi_ctx_) { v_max = fault_->GetGlobalMaxSlipRate(); }
      if (v_max > coseismic_v_threshold_)
      {
         traction_.HostRead();
         int n_dofs = traction_.Size() / 2;
         real_t sum_ratio = 0.0;
         real_t max_ratio = 0.0;
         int count = 0;
         real_t max_tau_dip = 0.0, max_tau_strike = 0.0;
         int max_ratio_dof = -1;

         for (int i = 0; i < n_dofs; i++)
         {
            real_t td = std::abs(traction_(2*i));      // |tau_dip|
            real_t ts = std::abs(traction_(2*i + 1));   // |tau_strike|
            if (ts > 1e3)  // only count DOFs with significant strike traction (> 1 kPa)
            {
               real_t ratio = td / ts;
               sum_ratio += ratio;
               count++;
               if (ratio > max_ratio)
               {
                  max_ratio = ratio;
                  max_ratio_dof = i;
                  max_tau_dip = traction_(2*i);
                  max_tau_strike = traction_(2*i + 1);
               }
            }
         }

         if (count > 0)
         {
            bool is_root = !mpi_ctx_ || mpi_ctx_->IsRoot();
            if (is_root)
            {
               mfem::out << "[COSEISMIC-DIP] V_max=" << v_max
                  << " n_active=" << count
                  << " mean_|td/ts|=" << sum_ratio / count
                  << " max_|td/ts|=" << max_ratio
                  << " @DOF=" << max_ratio_dof
                  << " tau_dip=" << max_tau_dip
                  << " tau_strike=" << max_tau_strike
                  << std::endl;
            }
            diag_coseismic_dip_done_ = true;
         }
      }
   }

   // 4. Compute fault RHS (slip rate and state rate)
   // v51: pass elastic normal traction for sigma_n feedback (nullptr = use constant)
   {
      ScopedStageTimer timer(stage_timers_, StageTimers::Friction);
      if (friction_stage_hook_) { friction_stage_hook_(t); }
      fault_->ComputeRHS(traction_, state, rate,
                          elastic_sigma_n_ ? &normal_traction_ : nullptr);
   }
   friction_used_normal_traction_ = elastic_sigma_n_;

   // Per-stage coupling loop norms (first 10 evaluations)
   {
      static int stage_count = 0;
      if (stage_count < 10 && domain_->IsFirstStepDebugEnabled())
      {
         stage_count++;
         traction_.HostRead();
         real_t trac_l1 = 0.0, trac_linf = 0.0;
         for (int i = 0; i < traction_.Size(); i++)
         {
            real_t a = std::abs(traction_(i));
            trac_l1 += a;
            if (a > trac_linf) trac_linf = a;
         }
         real_t V_l1 = 0.0, V_linf = 0.0;
         const Vector &V = fault_->GetSlipRate();
         V.HostRead();
         for (int i = 0; i < V.Size(); i++)
         {
            real_t a = std::abs(V(i));
            V_l1 += a;
            if (a > V_linf) V_linf = a;
         }
         // MPI reduce (traction_ and V are owned-restricted, one value per owned DOF).
         // Serial-build compile fragility fix: MPIContext::GetComm is only
         // defined under `#ifdef SEAS_USE_MPI` (common/mpi_context.hpp:34-66),
         // so the MPI branch must be guarded at the same granularity to
         // keep seas_operator.hpp serial-compilable by unit tests that
         // include it transitively.
         real_t g_trac_l1, g_trac_linf, g_V_l1, g_V_linf;
#ifdef SEAS_USE_MPI
         if (mpi_ctx_)
         {
            MPI_Reduce(&trac_l1, &g_trac_l1, 1, MPI_DOUBLE, MPI_SUM,
                        0, mpi_ctx_->GetComm());
            MPI_Reduce(&trac_linf, &g_trac_linf, 1, MPI_DOUBLE, MPI_MAX,
                        0, mpi_ctx_->GetComm());
            MPI_Reduce(&V_l1, &g_V_l1, 1, MPI_DOUBLE, MPI_SUM,
                        0, mpi_ctx_->GetComm());
            MPI_Reduce(&V_linf, &g_V_linf, 1, MPI_DOUBLE, MPI_MAX,
                        0, mpi_ctx_->GetComm());
         }
         else
#endif
         {
            g_trac_l1 = trac_l1; g_trac_linf = trac_linf;
            g_V_l1 = V_l1; g_V_linf = V_linf;
         }
         bool is_root = !mpi_ctx_ || mpi_ctx_->IsRoot();
         if (is_root)
         {
            mfem::out << std::setprecision(15);
            mfem::out << "  [COUPLING] Stage " << stage_count
                      << " t=" << t << "\n";
            mfem::out << "  [COUPLING] ||traction||_1   = " << g_trac_l1 << "\n";
            mfem::out << "  [COUPLING] ||traction||_inf = " << g_trac_linf << "\n";
            mfem::out << "  [COUPLING] ||V||_1   = " << g_V_l1 << "\n";
            mfem::out << "  [COUPLING] ||V||_inf = " << g_V_linf << "\n";
         }
      }
   }

   // Face tracer: stage decomposition data for committed step
   if (face_tracer_ && face_tracer_->IsActive())
   {
      traction_.HostRead();
      normal_traction_.HostRead();
      fault_->GetSlipRate().HostRead();
      face_tracer_->RecordMult(
         traction_, traction_stress_, traction_correction_,
         jump_residual_, normal_traction_,
         normal_stress_, normal_corr_,
         fault_->GetSlipRate(), fault_->GetSigmaN());
   }
}

// BP2 type alias (uses default template arguments)
using BP2SEASOp = SEASQuasiDynamicOperator<Mesh>;

// BP5 type aliases
using BP5DomainOp = ElasticityDomainOperator<Mesh>;
using BP5SEASOp   = SEASQuasiDynamicOperator<Mesh, BP5DomainOp, BP5FaultOp>;

#ifdef MFEM_USE_MPI
// Parallel BP5 type alias
using PBP5SEASOp = SEASQuasiDynamicOperator<ParMesh,
                      ElasticityDomainOperator<ParMesh>,
                      RateStateFaultOperator<ParMesh, 2>>;
#endif

} // namespace seas
} // namespace mfem

#endif // MFEM_SEAS_OPERATOR_HPP
