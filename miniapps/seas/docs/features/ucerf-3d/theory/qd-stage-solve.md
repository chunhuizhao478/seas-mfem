---
title: "QD stage solve with PCG: theory"
feature: ucerf-3d
kind: theory
branch: fully-dynamic-fault-opening-3d
doc_revision: 1
updated: 2026-12-02
---

# QD stage solve with PCG: theory

Part of the [3D UCERF feature](../README.md). How it is coded: [implementation doc](../implementation/qd-stage-solve.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** in the quasi-dynamic (QD) regime, every Runge-Kutta stage computes the fault traction from a static elastic solve of the whole volume, $K u = b$. This document derives that problem, why conjugate gradients apply to it, the two-level preconditioner, the projection starting guess, and the rule that ties the solve tolerance to the time-step error. Every symbol is defined where it first appears; equations used again later are repeated there.

**Contents:** T1 the stage problem and why $K$ is SPD · T2 PCG and the stopping test · T3 the two-level preconditioner · T4 the projection starting guess · T5 the tolerance rule.


## T1. The stage problem and why $K$ is SPD

**T1.1 Unknowns.** The mesh is made of tetrahedra $E$. The displacement $u_h$ is a discontinuous Galerkin (DG) field: a polynomial of degree $p$ on each tetrahedron, with no continuity between neighbours. On the fault, the two sides may differ by the slip; on Dirichlet faces, $u_h$ is close to the prescribed boundary value $g(t)$.

**T1.2 SIPG form.** For two DG fields $u, v$, the symmetric interior penalty (SIPG) bilinear form is

$$
\begin{aligned}
a(u,v) = {} & \sum_E \int_E \sigma(u) : \varepsilon(v)\,dV
- \sum_F \int_F \{\sigma(u)\,n\}\cdot[v]\,dA \\
& + \epsilon \sum_F \int_F \{\sigma(v)\,n\}\cdot[u]\,dA
+ \sum_F \int_F \frac{\kappa}{h_F}\,[u]\cdot[v]\,dA .
\end{aligned} \tag{T1.1}
$$

- $\sigma(u) = \lambda\,\mathrm{tr}\,\varepsilon(u)\,I + 2\mu\,\varepsilon(u)$ is the stress, $\varepsilon(u) = \tfrac12(\nabla u + \nabla u^T)$ the strain, $\lambda, \mu$ the Lamé moduli.
- $F$ runs over interior faces, fault faces and Dirichlet faces; $n$ is the face normal; $[v]$ the jump of $v$ across $F$; $\{\cdot\}$ the average of the two sides.
- $\epsilon$ selects the variant: $\epsilon = -1$ is SIPG. $\kappa$ is the penalty, $h_F$ the face size.

**T1.3 Where the slip and the loading enter.** Let $s$ be the vector of slip values at the fault nodes (two tangential components per node), and $\delta(s)$ the slip field on the fault faces that interpolates them. On a fault face, the jump the solution should have is $\delta(s)$, not zero; on a Dirichlet face, the solution should equal $g$. So in the face terms of (T1.1) the jump $[u]$ is replaced by $[u] - \delta(s)$ on fault faces and by $u - g$ on Dirichlet faces. Each such term splits into a part with $u$ (kept on the left) and a part with $s$ or $g$ (moved to the right). Both parts are linear, so, after choosing a basis,

$$
K\,u = B\,s + D\,g(t) \equiv b . \tag{T1.2}
$$

- $K$: the matrix of (T1.1). $B$: the matrix of the slip terms. $D$: the matrix of the Dirichlet terms. $b$: the right-hand side.
- The traction on the fault is read from the same face terms, which are linear in $u$ and $s$: $T = C_u u + C_\delta s$, with $C_u$ and $C_\delta$ the matrices of those face terms. (Their face formula is not restated here; the operators that apply it are in the implementation doc, 3.2.)

**T1.4 Why $K$ is SPD, and the two checks.**

- *Symmetric.* The second and third terms of (T1.1) swap into each other when $u$ and $v$ swap only if $\epsilon = -1$. So $K = K^T$ exactly for SIPG. The implementation refuses PCG for any other variant (implementation doc, 3.3).
- *Positive definite.* For $\kappa$ large enough, $a(u,u) \ge c\,(\text{energy} + \text{penalty on jumps})$, which is zero only for a rigid-body motion with zero jumps. A Dirichlet face penalizes $u$ itself there, which rules out the rigid-body motions. So $u^T K u > 0$ for every $u \ne 0$ when Dirichlet faces exist. The implementation refuses PCG without Dirichlet faces (implementation doc, 3.3).
- CG needs both: it minimizes $\tfrac12 x^T K x - b^T x$, which has a unique minimum only for SPD $K$.

## T2. PCG and the stopping test

**T2.1 Iteration.** PCG with preconditioner $M^{-1}$ (an SPD approximation of $K^{-1}$) builds iterates $x_k$, residuals $r_k = b - K x_k$, and preconditioned residuals $z_k = M^{-1} r_k$.

**T2.2 Stopping test.** The solver (MFEM's `CGSolver`, in squared form) stops at the first $k$ with

$$
\sqrt{r_k \cdot z_k} \le \max\left(\text{rel\_tol}\,\sqrt{r_0\cdot z_0},\ \text{abs\_tol}\right). \tag{T2.1}
$$

- $\sqrt{r\cdot M^{-1} r} = \lVert r\rVert_{M^{-1}}$ is the residual size in the preconditioner's norm.

**T2.3 Same stop with and without a guess.**

- *Zero guess.* Then $x_0 = 0$ and $r_0 = b$, so with `abs_tol = 0` the test (T2.1) is
$$
\lVert r_k\rVert_{M^{-1}} \le \text{tol}\,\lVert b\rVert_{M^{-1}} . \tag{T2.2}
$$
- *With a guess $x_0$.* Then $r_0 = b - K x_0 \ne b$, and a relative test would stop at $\text{tol}\,\lVert r_0\rVert_{M^{-1}}$, which is tighter by the factor $\lVert r_0\rVert/\lVert b\rVert$ (wasted iterations). So the solve with a guess computes
$$
n_b = \sqrt{b \cdot M^{-1} b} \tag{T2.3}
$$
with one preconditioner call, sets `rel_tol = 0` and `abs_tol` $= \text{tol}\,n_b$. Now (T2.1) reads $\lVert r_k\rVert_{M^{-1}} \le \text{tol}\,n_b$, which is (T2.2) again.
- The PCG run is on $K e = r_0$ from $e = 0$. Its residual is $r_0 - K e_k = b - K(x_0 + e_k)$, the residual of $x_0 + e_k$ for the original system. So the test is on the right quantity.

## T3. The two-level `aux_h1` preconditioner

**T3.1 The coarse space.** Let $V_c$ be the continuous, piecewise-linear ($p = 1$) vector field space on the same tetrahedra: one value per vertex and component. Every continuous $p=1$ field is also a DG field of degree $p \ge 1$, because on each tetrahedron it is a linear polynomial. So the embedding $P: V_c \to V_h$ is exact, and it is computed by evaluating the vertex basis functions $\phi_j$ at the DG nodes:

$$
P_{(i,c),(j,c)} = \phi_j(\mathbf{x}_i), \qquad i \text{ a DG node of } E,\ j \text{ a vertex of } E,\ c \in \{x,y,z\}. \tag{T3.1}
$$

- Size. With $p = 1$ there are 4 DG nodes per tetrahedron and about one vertex per 5 to 6 tetrahedra in an unstructured mesh, so $n / n_c$ is roughly 20 to 25 (code comment: about 21). Estimate, from typical mesh statistics.

**T3.2 Coarse matrix.** The Galerkin coarse matrix is

$$
K_c = P^T K P . \tag{T3.2}
$$

- $K_c$ is SPD when $K$ is and $P$ has full column rank. It is the elasticity matrix of the continuous $p=1$ space (with the DG penalty acting on its zero jumps), which BoomerAMG in systems mode handles well. $C$ denotes one V-cycle of that AMG: an SPD approximation of $K_c^{-1}$.

**T3.3 One application.** For a right-hand side $b$, with a symmetric smoother $S$ on $K$:

$$
x_1 = S\,b, \qquad
x_2 = x_1 + P\,C\,P^T (b - K x_1), \qquad
x_3 = x_2 + S\,(b - K x_2) = M^{-1} b . \tag{T3.3}
$$

**T3.4 Error propagation.** Put $b = K u^*$ and look at the error $u^* - x$.

- Step 1: $u^* - x_1 = u^* - S K u^* = (I - SK)\,u^*$.
- Step 2: $u^* - x_2 = (u^* - x_1) - PCP^T K (u^* - x_1) = (I - PCP^TK)(I - SK)\,u^*$.
- Step 3: $u^* - x_3 = (I - SK)(I - PCP^TK)(I - SK)\,u^*$.

So, with

$$
E = (I - SK)(I - PCP^TK)(I - SK), \qquad M^{-1} = (I - E)\,K^{-1} . \tag{T3.4}
$$

**T3.5 $M^{-1}$ is symmetric.** Expand $E K^{-1}$ from the right:

- $(I - SK)K^{-1} = K^{-1} - S$.
- $(I - PCP^TK)(K^{-1} - S) = K^{-1} - S - PCP^T + PCP^TKS = (K^{-1} - PCP^T)(I - KS)$.
- So $E K^{-1} = (I - SK)(K^{-1} - PCP^T)(I - KS)$.

With $S, K, C$ symmetric, $(I - SK)^T = I - KS$, and the middle factor is symmetric. So $EK^{-1}$ is symmetric, and $M^{-1} = K^{-1} - EK^{-1}$ is symmetric. This is why the smoother must be symmetric (l1-GS in hypre's symmetric form, l1-Jacobi, Chebyshev) and why the forward-only two-stage Gauss-Seidel failed (implementation doc, 3.7).

**T3.6 Positive definite.** $M^{-1}$ is positive definite when the K-norm of $E$ is below 1, which holds for a convergent smoother and a coarse solve that does not overshoot. This is not proven for our $K$; it is checked in practice by CG converging in every test run so far, on the host and on the GPU (implementation doc, 4: tests U-Q1, U-Q5).

## T4. The projection starting guess (Fischer 1998)

**T4.1 Idea.** Consecutive stage solves have the same $K$ and slowly changing $b$. Keep a few earlier solution directions and start each solve from the best combination of them.

**T4.2 Basis.** Store $w_1, \dots, w_m$ with

$$
w_i^T K w_j = \delta_{ij} \tag{T4.1}
$$

(K-orthonormal), and the products $K w_i$.

**T4.3 Best combination.** Look for $x_0 = \sum_i \alpha_i w_i = W\alpha$ closest to the answer $u^* = K^{-1}b$ in the energy norm:

$$
\min_\alpha\ (u^* - W\alpha)^T K\,(u^* - W\alpha). \tag{T4.2}
$$

- Set the gradient in $\alpha$ to zero: $W^T K W \alpha = W^T K u^*$.
- Use (T4.1), $W^TKW = I$, and $K u^* = b$:
$$
\alpha = W^T b, \qquad \alpha_i = w_i \cdot b . \tag{T4.3}
$$
No solve is needed, only $m$ dot products.

**T4.4 Residual without a product.** Since the $K w_i$ are stored,

$$
x_0 = \sum_i (w_i\cdot b)\,w_i, \qquad r_0 = b - K x_0 = b - \sum_i (w_i\cdot b)\,K w_i . \tag{T4.4}
$$

![K-orthogonal projection of the answer onto the stored span](../figures/fig3_projection.png)

**T4.5 Growing the basis.** After the solve, the correction $e = u - x_0$ is new information. Make it K-orthogonal to the basis by one modified Gram-Schmidt pass with $z = K e$:

$$
c_i = w_i \cdot z, \qquad e \leftarrow e - c_i\,w_i, \qquad z \leftarrow z - c_i\,K w_i \quad (i = 1..m), \tag{T4.5}
$$

then scale both by $1/\sqrt{e\cdot z}$ so that (T4.1) holds, and append.

- If $e\cdot z$ after the pass is below $10^{-12}$ of its value before, $e$ lies in the span already and is dropped.
- When the basis holds $m_{\max}$ vectors (a user setting), it is cleared and restarted from the current solution $u$ alone.
- Starting from the previous solution without projection is the special case $m = 1$ without (T4.3).

## T5. The tolerance rule tied to the step error

**T5.1 Traction error of a solve.** A solve to relative residual tol leaves a fault traction error. The rule assumes it is at most

$$
\delta T \le C\,\text{tol}\,T_{\max}, \tag{T5.1}
$$

- $T_{\max}$: the largest elastic traction magnitude on the fault at the last stage.
- $C$: a constant set by the user (default 100). Measured ratios $\delta T/(\text{tol}\,T_{\max})$: BoomerAMG on $K$ up to 31; the two-level preconditioner of T3 56 at tol 1e-10 but 137 to 164 at 1e-12 with the l1 Gauss-Seidel smoother, and 330 to 543 with the l1-Jacobi smoother. So (T5.1) with $C = 100$ does not hold for the two-level preconditioner with l1-Jacobi from tol 1e-10 down, nor with l1 Gauss-Seidel at 1e-12 (open point, implementation doc 5).

**T5.2 Friction law.** The code uses the regularized rate-and-state law in the $\psi$ form and the aging law:

$$
f(V,\psi) = a\,\operatorname{asinh}\!\left[\frac{V}{2V_0}\,e^{\psi/a}\right], \qquad
\dot\psi = \frac{b\,V_0}{D_c}\left[e^{(f_0-\psi)/b} - \frac{V}{V_0}\right]. \tag{T5.2}
$$

- $V$ slip rate, $\psi$ state variable (dimensionless), $a, b$ the direct and evolution parameters, $V_0, f_0$ reference rate and friction, $D_c$ the critical slip.

**T5.3 Stress balance with radiation damping.** At each fault node the elastic traction balances friction plus radiation damping:

$$
T = \sigma\,f(V,\psi) + \eta\,V, \tag{T5.3}
$$

with $\sigma$ the effective normal stress and $\eta$ the radiation-damping coefficient.

**T5.4 Sensitivity of $V$ to $T$.** Hold $\psi$ fixed and differentiate (T5.3):

- $dT = \left(\sigma\,\partial f/\partial V + \eta\right) dV$.
- From (T5.2), with $x = \frac{V}{2V_0}e^{\psi/a}$: $\ \partial f/\partial V = \frac{a}{\sqrt{1+x^2}}\cdot\frac{x}{V}$.
- For $x \gg 1$, $x/\sqrt{1+x^2} \to 1$, so $\partial f/\partial V \approx a/V$. (Example: $\psi = 0.6$, $a = 0.01$ gives $e^{\psi/a} = e^{60}$, so $x \gg 1$ at any slip rate of interest.)
- Then
$$
\frac{dV}{dT} = \frac{1}{a\sigma/V + \eta} \le \min\!\left(\frac{V}{a\sigma},\ \frac{1}{\eta}\right) \equiv \chi_i . \tag{T5.4}
$$
The inequality holds because dropping either positive term in the denominator makes the fraction larger.

**T5.5 Errors over one step.** A traction error $\delta T$ gives $\delta V_i \le \chi_i\,\delta T$ at node $i$. Over a step of length $\Delta t$:

- slip: $\dot s_i = V_i$, so the slip error after the step is $\delta s_i \le \Delta t\,\chi_i\,\delta T$;
- state: from (T5.2), $\partial\dot\psi/\partial V = -b/D_c$, so the state error is $\delta\psi_i \le \Delta t\,(b_i/D_{c,i})\,\chi_i\,\delta T$.

Together, with $\delta_i = \max(\delta s_i, \delta\psi_i)$ the larger of the two errors at node $i$ (the integrator applies one absolute tolerance to both):

$$
\delta_i \le \Delta t\,\chi_i\,\max\!\left(1, \frac{b_i}{D_{c,i}}\right)\delta T . \tag{T5.5}
$$

**T5.6 Keep it below the integrator's tolerance.** Ask that the solve error stay below a fraction $\theta$ (a user setting, default 0.1) of the integrator's absolute tolerance $\varepsilon_a$:

$$
\Delta t\,\max_i\!\left[\chi_i \max\!\left(1,\tfrac{b_i}{D_{c,i}}\right)\right] C\,\text{tol}\,T_{\max} \le \theta\,\varepsilon_a, \tag{T5.6}
$$

using (T5.1) for $\delta T$. Solve for tol:

$$
\boxed{\ \text{tol}_1 = \frac{\theta\,\varepsilon_a}{C\,T_{\max}\,\Delta t\,\max_i\left[\chi_i\max(1, b_i/D_{c,i})\right]}\ } \tag{T5.7}
$$

**T5.7 Slip-rate limit.** $V$ is not integrated, so the step control never sees its error. From (T5.4), the relative error is

$$
\frac{\delta V_i}{V_i} \le \frac{\chi_i}{V_i}\,\delta T = \min\!\left(\frac{1}{a_i\sigma_i},\ \frac{1}{\eta V_i}\right) C\,\text{tol}\,T_{\max} . \tag{T5.8}
$$

Asking this to be at most $\varepsilon_V$ (a user setting, default $10^{-6}$):

$$
\boxed{\ \text{tol}_2 = \frac{\varepsilon_V}{C\,T_{\max}\,\max_i \min\left(\frac{1}{a_i\sigma_i}, \frac{1}{\eta V_i}\right)}\ } \tag{T5.9}
$$

**T5.8 The tolerance used.** $\text{tol} = \min(\text{tol}_1, \text{tol}_2)$, clamped to a user range $[\text{tol}_{\min}, \text{tol}_{\max}]$ (default $[10^{-12}, 10^{-6}]$). Nodes that are open or have $\sigma_i \le 0$ carry no friction and are skipped. Measured on the T-bend mesh (implementation doc 4, test U-Q3t): (T5.7) alone kept slip and state at 3.6e-9 but let the slip rate drift to 2.1e-5; with (T5.9) the slip rate stayed at 5.2e-7.

## References

- Fischer, P. F. (1998), Projection techniques for iterative solution of Ax = b with successive right-hand sides, Comput. Methods Appl. Mech. Engrg. 163.
- MFEM `CGSolver` (linalg/solvers.cpp): the stopping test (T2.1).
- hypre BoomerAMG manual: relax types 8, 16, 18 (T3.5).
