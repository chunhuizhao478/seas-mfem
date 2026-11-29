// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC.
//
// cycle/node_shared_matrix.hpp — one dense N x N array held once per node.
//
// Why (general-fix plan rev 2, part B.2; Chunhui Zhao, 2026-11-29: "let's
// proceed with part B ... we want better codebase"): the implicit QD fault
// solve (cycle/qd_implicit.hpp) reads the planar Green's function Gt, Gs and
// the gap columns Ggt, Ggs on every rank.  Replicated, each of them costs
// 8 N^2 bytes on every rank: on the UCERF 250 m model (N = 6,580, 144 ranks
// on one Vista node) that is 0.32 GiB x 144 = 46 GiB per array.  The arrays
// are read-only after set-up, so one copy per node is enough: the ranks of
// a node map the same memory (an MPI shared-memory window).
//
// What goes in and out:
//   NodeSharedMatrix(comm, N)   allocates N x N real_t once per node of
//                               comm (MPI_Comm_split_type, MPI_COMM_TYPE_
//                               SHARED; MPI_Win_allocate_shared by the
//                               node's first rank).  Collective.
//   Data()                      this node's copy, row-major, entry (r, c)
//                               at r N + c.  Not zeroed: every entry must
//                               be written before it is read.
//   SyncRows(lo, n)             every rank has written rows [lo, lo + n),
//                               all columns, into Data() (its own lo, n;
//                               the ranks' ranges are disjoint and cover
//                               [0, N)); on return every node's copy holds
//                               every row.  Collective.
//   SyncCols(lo, n)             the same with columns [lo, lo + n) of
//                               every row.  Collective.
//
// Filling: a rank writes straight into the node's memory (the ranges are
// disjoint, so there is no race; the pages a rank touches first are placed
// near it).  Sync then only moves data BETWEEN nodes, through the nodes'
// first ranks (the "leaders"): on one node it sends nothing.  The values are
// copied, never recomputed, so a shared array equals the replicated one bit
// for bit.
//
// Ordering: a rank's writes finish before it enters Sync; Sync's first step
// is a gather of the ranges on the node, which the leader leaves only after
// every rank of the node has entered; its last step is a barrier on the
// node, which the other ranks leave only after the leader has finished the
// exchange.  After Sync the array is read-only.
//
// Visibility (independent review 2026-11-29, M1): the ranks use plain loads
// and stores on the window, so the MPI standard's shared-memory pattern is
// followed (MPI-4.0 sec. 12.7, unified model): the window is held in a
// passive-target epoch (MPI_Win_lock_all with MPI_MODE_NOCHECK) for its whole
// life, and each hand-over is  write, MPI_Win_sync, process synchronization
// (the gather or the barrier), MPI_Win_sync, read.  MPI_Win_sync is the
// memory barrier that makes one rank's stores visible to the others on
// weakly ordered cores (Vista's Arm nodes); x86 would hide a missing one.
//
// Tests only: @a test_nodes > 0 splits comm into that many pretend nodes
// (rank % test_nodes) instead of the real ones, so the exchange between
// nodes runs on one machine (T0k of tests/2d_inplane/
// test_qd_esdirk_points.cpp, G2d of tests/2d_inplane/
// test_qd_implicit_green.cpp).

#ifndef MFEM_SEAS_CYCLE_NODE_SHARED_MATRIX_HPP
#define MFEM_SEAS_CYCLE_NODE_SHARED_MATRIX_HPP

#include "mfem.hpp"
#include <algorithm>
#include <limits>
#include <vector>

namespace mfem
{
namespace seas
{
namespace cycle
{

class NodeSharedMatrix
{
public:
   NodeSharedMatrix(MPI_Comm comm, int N, int test_nodes = 0) : comm_(comm), N_(N)
   {
      MFEM_VERIFY(N > 0, "NodeSharedMatrix: N = " << N);
      MFEM_VERIFY(test_nodes >= 0, "NodeSharedMatrix: test_nodes = " << test_nodes);
      int rank = 0;
      MPI_Comm_rank(comm_, &rank);
      if (test_nodes > 0)
      {
         MPI_Comm_split(comm_, rank % test_nodes, rank, &node_);
      }
      else
      {
         MPI_Comm_split_type(comm_, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node_);
      }
      MPI_Comm_rank(node_, &node_rank_);
      MPI_Comm_size(node_, &node_size_);
      MPI_Comm_split(comm_, node_rank_ == 0 ? 0 : MPI_UNDEFINED, rank, &leaders_);
      int lead = node_rank_ == 0 ? 1 : 0;
      MPI_Allreduce(&lead, &nodes_, 1, MPI_INT, MPI_SUM, comm_);
      // the node's first rank allocates all of it; the others attach
      const MPI_Aint bytes = node_rank_ == 0
                             ? static_cast<MPI_Aint>(sizeof(real_t)) * N_ * N_ : 0;
      void *mine = nullptr;
      int err = MPI_Win_allocate_shared(bytes, static_cast<int>(sizeof(real_t)),
                                        MPI_INFO_NULL, node_, &mine, &win_);
      MFEM_VERIFY(err == MPI_SUCCESS, "NodeSharedMatrix: MPI_Win_allocate_shared of "
                  << bytes << " bytes failed (error " << err << ")");
      MPI_Aint got = 0;
      int unit = 0;
      void *base = nullptr;
      err = MPI_Win_shared_query(win_, 0, &got, &unit, &base);
      MFEM_VERIFY(err == MPI_SUCCESS && base &&
                  got == static_cast<MPI_Aint>(sizeof(real_t)) * N_ * N_,
                  "NodeSharedMatrix: the node's shared segment has " << got
                  << " bytes (wanted " << sizeof(real_t) * size_t(N_) * N_ << ")");
      data_ = static_cast<real_t *>(base);
      // one passive-target epoch for the window's life (see Visibility)
      err = MPI_Win_lock_all(MPI_MODE_NOCHECK, win_);
      MFEM_VERIFY(err == MPI_SUCCESS, "NodeSharedMatrix: MPI_Win_lock_all failed (error "
                  << err << ")");
   }

   ~NodeSharedMatrix()
   {
      if (win_ != MPI_WIN_NULL)
      {
         MPI_Win_unlock_all(win_);
         MPI_Win_free(&win_);
      }
      if (leaders_ != MPI_COMM_NULL) { MPI_Comm_free(&leaders_); }
      if (node_ != MPI_COMM_NULL) { MPI_Comm_free(&node_); }
   }

   NodeSharedMatrix(const NodeSharedMatrix &) = delete;
   NodeSharedMatrix &operator=(const NodeSharedMatrix &) = delete;

   int N() const { return N_; }
   /// Nodes of the communicator (copies of the array), and this node's ranks.
   int Nodes() const { return nodes_; }
   int NodeSize() const { return node_size_; }
   real_t *Data() { return data_; }
   const real_t *Data() const { return data_; }

   void SyncRows(int lo, int n) { Sync_(lo, n, true); }
   void SyncCols(int lo, int n) { Sync_(lo, n, false); }

private:
   MPI_Comm comm_;
   int N_;
   MPI_Comm node_ = MPI_COMM_NULL, leaders_ = MPI_COMM_NULL;
   MPI_Win win_ = MPI_WIN_NULL;
   int node_rank_ = 0, node_size_ = 1, nodes_ = 1;
   real_t *data_ = nullptr;

   /// Entries per message between leaders (64 MiB of real_t).
   static constexpr int kChunk = 1 << 23;

   void Sync_(int lo, int n, bool rows)
   {
      MFEM_VERIFY(lo >= 0 && n >= 0 && lo + n <= N_, "NodeSharedMatrix: range [" << lo
                  << ", " << lo + n << ") of " << N_);
      // the node's ranges, on its leader (and: every rank of the node has
      // finished writing)
      int mine[2] = {lo, n};
      std::vector<int> rg(node_rank_ == 0 ? 2 * node_size_ : 0);
      MPI_Win_sync(win_);   // this rank's stores, before the leader is released
      MPI_Gather(mine, 2, MPI_INT, rg.data(), 2, MPI_INT, 0, node_);
      MPI_Win_sync(win_);   // the leader reads the node's rows below
      if (node_rank_ == 0 && nodes_ > 1)
      {
         const MPI_Datatype RT = MPITypeMap<real_t>::mpi_type;
         const size_t N = static_cast<size_t>(N_);
         std::vector<real_t> buf;
         for (int k = 0; k < nodes_; k++)
         {
            int me = 0;
            MPI_Comm_rank(leaders_, &me);
            int cnt = me == k ? static_cast<int>(rg.size()) : 0;
            MPI_Bcast(&cnt, 1, MPI_INT, k, leaders_);
            std::vector<int> r(cnt);
            if (me == k) { r = rg; }
            MPI_Bcast(r.data(), cnt, MPI_INT, k, leaders_);
            for (int i = 0; i < cnt; i += 2)
            {
               const int l = r[i], m = r[i + 1];
               if (m == 0) { continue; }
               if (rows)
               {
                  // rows [l, l + m): contiguous, straight from and into the
                  // nodes' memory
                  const int per = std::max(1, kChunk / N_);
                  for (int a = l; a < l + m; a += per)
                  {
                     const int c = std::min(per, l + m - a);
                     MPI_Bcast(data_ + size_t(a) * N, c * N_, RT, k, leaders_);
                  }
               }
               else
               {
                  // columns [l, l + m) of every row: packed, a block of rows
                  // at a time
                  const int per = std::max(1, kChunk / m);
                  buf.resize(size_t(std::min(per, N_)) * m);
                  for (int a = 0; a < N_; a += per)
                  {
                     const int c = std::min(per, N_ - a);
                     if (me == k)
                     {
                        for (int q = 0; q < c; q++)
                        {
                           std::copy_n(data_ + size_t(a + q) * N + l, m,
                                       buf.data() + size_t(q) * m);
                        }
                     }
                     MPI_Bcast(buf.data(), c * m, RT, k, leaders_);
                     if (me != k)
                     {
                        for (int q = 0; q < c; q++)
                        {
                           std::copy_n(buf.data() + size_t(q) * m, m,
                                       data_ + size_t(a + q) * N + l);
                        }
                     }
                  }
               }
            }
         }
      }
      // the other ranks of the node wait for its leader
      MPI_Win_sync(win_);   // the leader's stores (what it received)
      MPI_Barrier(node_);
      MPI_Win_sync(win_);   // every rank reads the whole array from here on
   }
};

} // namespace cycle
} // namespace seas
} // namespace mfem

#endif
