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

// The stage-time table of the cycle driver's QD regime (UCERF 3-D plan Q1.4d,
// gate V-Q5t; 2026-12-01).
//
// A QD stage is one call of the fault operator: right-hand side b = B d + D g,
// solve K u = b, traction T = C_u u + C_d d, friction (the fault kernel).
// common/stage_timers.hpp times the pieces; this file adds them up into those
// four parts and prints one table.  It only measures: with --stage-timers off
// no timer object exists and no result, file or other screen line changes.
//
// Input:  the timers of this rank, a label, the communicator.
// Output: lines "[QD-STAGE-TIMES] ..." on rank 0 (slowest rank and mean over
//         ranks, seconds and milliseconds per stage).
//
//   sec[p] = timers.Seconds(p) for every part p        (this rank)
//   rhs    = slip_expand + slip_rhs + dirichlet_rhs
//   solve  = solve + solve_post
//   other  = stage_total - rhs - solve - traction - friction
//   reduce max and sum over ranks, print

#ifndef MFEM_SEAS_CYCLE_QD_STAGE_TIMERS_HPP
#define MFEM_SEAS_CYCLE_QD_STAGE_TIMERS_HPP

#include "mfem.hpp"
#include "../common/stage_timers.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

namespace mfem
{
namespace seas
{
namespace cycle
{

/// Print the four-part table of the QD stages timed so far (cumulative: the
/// timers are not reset between QD phases).  Collective.
inline void PrintQDStageTimes(const StageTimers &timers, const std::string &when,
                              MPI_Comm comm, std::ostream &os = std::cout)
{
   using ST = StageTimers;
   enum { Rhs = 0, Solve, Traction, Friction, Other, Total, Setup, N };
   static const char *names[N] =
   {
      "right-hand side", "solve", "traction", "friction", "other", "stage total",
      "matrix set-up (once)"
   };
   double sec[N], sec_max[N], sec_sum[N];
   sec[Rhs] = timers.Seconds(ST::SlipExpand) + timers.Seconds(ST::SlipRHS)
              + timers.Seconds(ST::DirichletRHS);
   sec[Solve] = timers.Seconds(ST::Solve) + timers.Seconds(ST::SolvePost);
   sec[Traction] = timers.Seconds(ST::Traction);
   sec[Friction] = timers.Seconds(ST::Friction);
   sec[Total] = timers.Seconds(ST::StageTotal);
   sec[Other] = sec[Total] - sec[Rhs] - sec[Solve] - sec[Traction] - sec[Friction];
   sec[Setup] = timers.Seconds(ST::MatrixSetup);
   long long calls[2] = { timers.Calls(ST::StageTotal), timers.Calls(ST::Solve) };
   long long calls_max[2] = { 0, 0 };
   MPI_Reduce(sec, sec_max, N, MPI_DOUBLE, MPI_MAX, 0, comm);
   MPI_Reduce(sec, sec_sum, N, MPI_DOUBLE, MPI_SUM, 0, comm);
   MPI_Reduce(calls, calls_max, 2, MPI_LONG_LONG, MPI_MAX, 0, comm);
   int rank = 0, nranks = 1;
   MPI_Comm_rank(comm, &rank);
   MPI_Comm_size(comm, &nranks);
   if (rank != 0) { return; }
   const double stages = calls_max[0] > 0 ? double(calls_max[0]) : 1.0;
   std::ostringstream o;
   o << "[QD-STAGE-TIMES] " << when << ": " << calls_max[0] << " stages, "
     << calls_max[1] << " solves, " << nranks << " rank(s), device \""
     << (Device::Allows(Backend::CUDA_MASK | Backend::HIP_MASK) ? "gpu"
         : Device::Allows(Backend::DEVICE_MASK) ? "debug" : "host")
     << "\", hypre on the "
     << (HypreUsingGPU() ? "device" : "host") << "\n"
     << "[QD-STAGE-TIMES] " << std::left << std::setw(22) << "part" << std::right
     << std::setw(14) << "max [s]" << std::setw(14) << "mean [s]"
     << std::setw(16) << "max [ms/stage]" << std::setw(10) << "share\n";
   for (int p = 0; p < N; p++)
   {
      o << "[QD-STAGE-TIMES] " << std::left << std::setw(22) << names[p] << std::right
        << std::scientific << std::setprecision(4) << std::setw(14) << sec_max[p]
        << std::setw(14) << sec_sum[p] / nranks;
      if (p == Setup) { o << "\n"; continue; }
      o << std::fixed << std::setprecision(3) << std::setw(16) << 1e3 * sec_max[p] / stages
        << std::setprecision(1) << std::setw(8)
        << (sec_max[Total] > 0.0 ? 100.0 * sec_max[p] / sec_max[Total] : 0.0) << "%\n";
   }
   os << o.str();
   os.flush();
}

} // namespace cycle
} // namespace seas
} // namespace mfem

#endif
