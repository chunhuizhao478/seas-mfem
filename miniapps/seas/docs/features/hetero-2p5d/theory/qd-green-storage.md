---
title: "Dense Green's function storage in the implicit QD solve: theory"
feature: hetero-2p5d
kind: theory
branch: fully-dynamic-fault-opening-hetergeneity
doc_revision: 1
updated: 2026-12-02
---

# Dense Green's function storage in the implicit QD solve: theory

Part of the [2.5D heterogeneity feature](../README.md). How it is coded: [implementation doc](../implementation/qd-green-storage.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** the implicit quasi-dynamic (QD) solve ("option I") reads four dense $N \times N$ arrays: the planar Green's function rows for slip and the fault-opening ("gap") columns. This document states where they enter the fault equations, counts what they cost in memory when every MPI rank holds them, shows why one copy per compute node gives the same numbers bit for bit (given the same arrays), and shows why building all gap columns up front ("prebuilt") gives the same solutions as fetching them on demand ("lazy") but agrees with it only to the solver tolerance, not to round-off. Every symbol is defined where it first appears; equations used again later are repeated there.

**Contents:** T1 the fault equations and the four arrays · T2 memory per node · T3 one copy per node gives the same bits · T4 prebuilt and lazy gap columns.

## T1. The fault equations and the four arrays

**T1.1 Unknowns.** The fault carries $N$ points, numbered $j = 0, \dots, N-1$ in the order of the Green's function (rank by rank). Each point carries the in-plane slip $\delta_j$ [m], the state variable $\psi_j$, and the opening $g_j \ge 0$ [m].

**T1.2 Tractions.** The shear traction $\tau_j$ and the normal stress $\sigma_j$ (compression $> 0$) at point $j$ are linear in the slip and opening of all points:

$$
\begin{aligned}
\tau_j &= \tau^{\text{pre}}_j + \sum_{l} G^{t}_{jl}\,\delta_l + \sum_{l} G^{gt}_{jl}\,g_l + t\,T^{D,t}_j, \\
\sigma_j &= \sigma^{0}_j + \sum_{l} G^{s}_{jl}\,\delta_l + \sum_{l} G^{gs}_{jl}\,g_l + t\,T^{D,s}_j .
\end{aligned} \tag{T1.1}
$$

- $G^t, G^s$: shear and normal traction at $j$ per unit slip at $l$ (the planar Green's function rows).
- $G^{gt}, G^{gs}$: shear and normal traction at $j$ per unit opening at $l$ (the gap columns). Column $l$ is one elastic solve with a unit opening at $l$ and nothing else.
- $T^{D,t}, T^{D,s}$: traction rates of the remote loading; $t$ is time; $\tau^{\text{pre}}, \sigma^0$ the prestress.
- A sum over $l$ with $g_l = 0$ adds nothing, so only columns of points that have opened are ever needed.

**T1.3 The gap row.** Contact is the complementarity condition $\min(\sigma_j, \gamma_j g_j) = 0$, with the scale

$$
\gamma_j = G^{gs}_{jj} > 0 , \tag{T1.2}
$$

the point's own normal stress per unit opening (it makes the two arguments of the min the same units). The Newton solve of each implicit stage uses the residual row

$$
F_{g,j} =
\begin{cases}
\sigma_j & \text{if } s_j < 0 \text{ (open)},\\
\tilde\gamma_j\, g_j & \text{otherwise (closed)},
\end{cases}
\qquad s_j = \sigma_j - \tilde\gamma_j\, g_j , \tag{T1.3}
$$

where $\tilde\gamma_j$ is the scale the code has for point $j$: $\gamma_j$ when the column of $j$ is held, and $1$ otherwise. A point whose column is not held has $g_j = 0$ (a nonzero opening needs the column), so there $s_j = \sigma_j$ whatever $\tilde\gamma_j$ is. T4 shows why the choice of $\tilde\gamma_j$ still matters.

## T2. Memory per node

**T2.1 One array.** An $N \times N$ array of 8-byte reals costs

$$
M_1 = 8 N^2 \ \text{bytes}. \tag{T2.1}
$$

On the UCERF 250 m model, $N = 6{,}580$: $M_1 = 8 \times 6580^2 = 3.46 \times 10^8$ bytes $= 0.32$ GiB.

**T2.2 Replicated.** With $R$ ranks on a node, each holding its own copy of $k$ arrays,

$$
M_{\text{rep}} = k\,R\,M_1 . \tag{T2.2}
$$

Vista nodes run $R = 144$ ranks. $G^t, G^s$ alone ($k = 2$) cost $2 \times 144 \times 0.32 = 93$ GiB per node; all four arrays ($k = 4$) cost 186 GiB, above the 118.8 GiB commit limit of a Vista node (220.7 GiB of RAM, most of it not committable by one job).

**T2.3 One copy per node.**

$$
M_{\text{node}} = k\,M_1 , \tag{T2.3}
$$

$1.29$ GiB for all four arrays, independent of $R$. The dense LU factor of the Newton matrix is not part of this saving. In the serial factor every rank holds an $(N+m) \times (N+m)$ array, $m$ the number of open points in the factored system, so it costs at least $R\,M_1 = 46$ GiB per node (the value at $m = 0$).

## T3. One copy per node gives the same bits

![One array per node: each rank writes its own part, the node leaders exchange the parts between nodes](../figures/fig1_node_shared.png)

**T3.1 Claim.** Given the same arrays, every result computed from the node-shared copy equals, bit for bit, the result computed from the replicated copies.

**T3.2 Why, and the assumption.** *Assumption:* both runs build $G$ and the gap columns with identical bits. Building them runs the volume solver (a direct factorization, MUMPS), and on several ranks MUMPS does not always repeat its bits from one run to the next, even with the same binary and inputs (part B test logs, `results/h5dbg/p3/logs/README.md`). Two separate runs, one shared and one replicated, therefore agree bit for bit only when their builds did; otherwise they agree to the solver's round-off in the arrays, and the dynamics can grow that difference (as in T4.4). The unit tests compare the two storages on the same built arrays, where the claim holds exactly.

Each entry of the shared array is written once, by the rank that computed it, with the same value that rank would have sent to every other rank in the replicated build (the entries are copied between nodes, never recomputed). So the shared array and each replicated copy hold the same bits. Every later use reads the array; it never writes it. A sum such as (T1.1) is formed by the same code, in the same order, from the same bits, so it gives the same bits.

- The argument needs every write to be visible to every reader before the first read. That is a property of the memory model of the machine, not of the math; the implementation doc (3.4) says how the code ensures it.

## T4. Prebuilt and lazy gap columns

**T4.1 Two ways to hold the columns.** *Lazy:* the column of point $l$ is computed by one elastic solve the first time a Newton iterate puts $l$ on the open branch, and kept. *Prebuilt:* all $N$ columns are computed once, before the first step, by blocked solves (several right-hand sides per solve).

**T4.2 Same columns.** Both compute column $l$ from the same linear system with the same right-hand side (a unit opening at $l$), so they agree to the accuracy of the linear solver (a direct factorization here; measured $8 \times 10^{-16}$ relative, implementation doc 4).

**T4.3 Same solutions.** In (T1.3), $\tilde\gamma_j$ is $\gamma_j$ (prebuilt: every column is held from the start) or $1$ (lazy, at a closed point whose column was never fetched). At a solution of the stage system:

- closed point: $F_{g,j} = \tilde\gamma_j g_j = 0$ gives $g_j = 0$ for any $\tilde\gamma_j > 0$, so $s_j = \sigma_j \ge 0$;
- open point: $F_{g,j} = \sigma_j = 0$, which does not involve $\tilde\gamma_j$.

So the set of solutions of the stage system does not depend on $\tilde\gamma_j$.

**T4.4 Different iterates.** Three things make the two runs differ before any solution is reached.

- *The columns.* A column from a blocked solve and the same column from a single solve differ in round-off (T4.2).
- *The Newton matrix.* Scaling row $j$ of $F$ by $\tilde\gamma_j$ scales the same row of the Newton matrix $J = \partial F/\partial U$, where $U$ is the vector of all stage unknowns $(\delta_j, \psi_j, g_j)$ of T1.1. In exact arithmetic the update $J^{-1}F$ does not change; in floating point the factorization rounds differently.
- *Residual norms.* Any quantity that measures the size of $F$, such as the residual norm that picks the starting guess of a stage (the safeguarded starting guess, which takes the candidate with the smaller residual), weighs the gap rows by $\tilde\gamma_j$, so the two runs can pick different starting guesses.

Once two runs differ at round-off, the Newton iteration stops at different iterates inside its tolerance, and the step-size controller can take different steps. The two runs therefore agree to the Newton and time-step tolerances, and

$$
\boxed{\text{prebuilt} = \text{lazy up to the solver tolerances, not to round-off.}} \tag{T4.1}
$$

A comparison of a prebuilt run with a lazy run is not a round-off check; a comparison of a shared run with a replicated run is (T3).

## References

- MPI Forum, *MPI: A Message-Passing Interface Standard*, version 4.0 (2021), section 12.7 (shared-memory windows, the unified memory model).
- General-fix plan rev 2 (`qd-opening-general-fix-plan-rev2.pdf`, project Library), parts A and B.
