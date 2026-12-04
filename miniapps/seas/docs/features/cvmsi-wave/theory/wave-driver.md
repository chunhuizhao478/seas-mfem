---
title: "Wave driver without a fault: theory"
feature: cvmsi-wave
kind: theory
branch: scec-wave-propagation
doc_revision: 1
updated: 2026-12-04
---

# Wave driver without a fault: theory

Part of the [CVM-SI wave propagation feature](../README.md). How it is coded: [implementation doc](../implementation/wave-driver.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** the problem the fault-free wave driver solves (phase W1: no source yet), and the time step it takes. No new physics: the equations are those of the rupture driver with the fault removed. They are written out here so that the later parts (point source, surface output) can add their terms to numbered equations. Every symbol is defined where it first appears; equations used again later are repeated there.

**Contents:** T1 the wave problem · T2 the discrete system · T3 one time step · T4 size of the time step · T5 the start field of the tests

## T1. The wave problem

![The domain, the free surface and the absorbing walls](../figures/fig4_wave_box.png)

**T1.1 Equation of motion.** In the body $\Omega$ the displacement $\mathbf u(\mathbf x, t)$ (m) obeys

$$
\rho\,\ddot{\mathbf u} = \nabla\cdot\boldsymbol\sigma(\mathbf u) \quad \text{in } \Omega \tag{T1.1}
$$

- $\rho(\mathbf x)$: density (kg/m³). A dot is a time derivative: $\dot{\mathbf u} = \mathbf v$ is the velocity, $\ddot{\mathbf u}$ the acceleration.
- $\boldsymbol\sigma$: stress change caused by the wave (Pa). There is no body force and no source in this part (the source is added in the part of phase W2).

**T1.2 Hooke's law.** The material is linear elastic and isotropic:

$$
\boldsymbol\sigma(\mathbf u) = \lambda\,(\nabla\cdot\mathbf u)\,\mathbf I + 2\mu\,\boldsymbol\varepsilon(\mathbf u), \qquad \boldsymbol\varepsilon(\mathbf u) = \tfrac12\left(\nabla\mathbf u + \nabla\mathbf u^{T}\right) \tag{T1.2}
$$

- $\lambda(\mathbf x)$, $\mu(\mathbf x)$: Lamé moduli (Pa). $\mathbf I$: identity tensor. $\boldsymbol\varepsilon$: strain.
- Wave speeds: $c_p = \sqrt{(\lambda + 2\mu)/\rho}$ (P wave), $c_s = \sqrt{\mu/\rho}$ (S wave).
- **Assumption A1:** no attenuation and no plastic yielding (elastic). Optional Kelvin-Voigt damping is a numerical term, see T2.4.

**T1.3 Free surface.** On the part $\Gamma_{\text{free}}$ of the boundary (the ground surface), with outward unit normal $\mathbf n$, the traction is zero:

$$
\boldsymbol\sigma(\mathbf u)\,\mathbf n = \mathbf 0 \quad \text{on } \Gamma_{\text{free}} \tag{T1.3}
$$

**T1.4 Absorbing walls.** The body is cut out of the Earth. On the cut faces $\Gamma_{\text{abs}}$ a wave should leave and not come back. A plane P wave that hits a wall at a right angle carries the traction $-\rho c_p v_n \mathbf n$, and a plane S wave the traction $-\rho c_s \mathbf v_t$. Prescribing exactly that traction lets such waves pass (first-order absorbing condition; Lysmer and Kuhlemeyer 1969, Clayton and Engquist 1977):

$$
\boldsymbol\sigma(\mathbf u)\,\mathbf n = -\rho\left(c_p\,v_n\,\mathbf n + c_s\,\mathbf v_t\right) \quad \text{on } \Gamma_{\text{abs}}, \qquad v_n = \mathbf v\cdot\mathbf n,\quad \mathbf v_t = \mathbf v - v_n\,\mathbf n \tag{T1.4}
$$

- $v_n$: velocity along the normal. $\mathbf v_t$: velocity in the wall.
- **Assumption A2:** the condition is exact only for plane waves at a right angle to the wall. A wave that arrives at an angle is partly reflected. The walls are therefore placed away from the region of interest.
- The whole boundary is $\Gamma_{\text{free}} \cup \Gamma_{\text{abs}}$: the driver has no wall with a prescribed displacement and no fault.

**T1.5 Start values.** At $t = 0$:

$$
\mathbf u(\mathbf x, 0) = \mathbf u_0(\mathbf x), \qquad \mathbf v(\mathbf x, 0) = \mathbf 0 \tag{T1.5}
$$

- A real run starts at rest, $\mathbf u_0 = \mathbf 0$, and is driven by the source (phase W2). With no source and $\mathbf u_0 = \mathbf 0$ nothing moves. The tests of this part use the smooth $\mathbf u_0$ of T5.

## T2. The discrete system

**T2.1 Space.** The mesh is made of tetrahedra. On each one, every component of $\mathbf u$ is a polynomial of degree $p$ (the order), with no continuity between neighbours (discontinuous Galerkin). The unknowns of all elements form the vector $U(t)$.

**T2.2 Weak form.** Multiply (T1.1) by a test function $\mathbf w$ of the same kind, integrate over each tetrahedron $e$ and integrate by parts. On a face between two tetrahedra the stress is replaced by the symmetric interior-penalty (SIPG, Nitsche) flux: the average traction, a symmetry term, and a penalty on the jump of $\mathbf u$. On $\Gamma_{\text{free}}$ the boundary term is zero by (T1.3). On $\Gamma_{\text{abs}}$ the traction is replaced by (T1.4). The result is

$$
M\,\ddot U + C\,\dot U + K\,U = 0 \tag{T2.1}
$$

- $M$: mass matrix, $\sum_e\int_e \rho\,\mathbf w\cdot\mathbf u$. It has one block per element (no coupling between elements), so $M^{-1}$ is applied element by element.
- $K$: stiffness matrix of the SIPG form with the moduli of each element. It is symmetric by construction. It is positive semi-definite when the penalty is large enough (**assumption A3**: taken from the theory of interior-penalty methods, not shown here; the code uses the penalty of the rupture driver). The form itself is the one of the rupture driver and of the order benchmark; it is not rederived here.
- $C$: the walls' matrix from (T1.4), $\int_{\Gamma_{\text{abs}}} \rho\left(c_p\,(\mathbf w\cdot\mathbf n)(\mathbf u\cdot\mathbf n) + c_s\,\mathbf w_t\cdot\mathbf u_t\right)$ with $\rho$, $c_p$, $c_s$ of the element at the wall. It couples only the unknowns of one element (the one that owns the wall face), is symmetric and positive semi-definite, and is zero for every element without a wall face.
- The right-hand side is zero: no source, no body force, no prescribed displacement.

**T2.3 Material per element.** $\lambda$, $\mu$, $\rho$ are constant on each tetrahedron (one value at its centroid). A surface where the material jumps must therefore be made of mesh faces (the implementation doc, section 3.2, says where the code checks this).

**T2.4 Optional Kelvin-Voigt damping.** A numerical damping that removes waves the mesh cannot carry adds the term $K_\eta\,\dot U$ to the left side of (T2.1), where $K_\eta$ is the SIPG matrix built with the moduli $\beta_e\lambda_e$, $\beta_e\mu_e$ and $\beta_e$ is a time of the order of the step ($\beta_e = \bar\eta\,\tfrac13\,(h_e/p)/c_{s,e}$; $\bar\eta$ the number typed in the deck, $h_e$ of T4). It is off unless the deck turns it on.

## T3. One time step

**T3.1 Central difference.** With the step $\Delta t$ and $U^n \approx U(n\,\Delta t)$, replace $\ddot U$ in (T2.1) at time $t_n$ by the central difference:

$$
\ddot U(t_n) \approx \frac{U^{n+1} - 2U^n + U^{n-1}}{\Delta t^2} \tag{T3.1}
$$

**T3.2 The same step with velocity and acceleration.** Carry the velocity $V^n$ and the acceleration $A^n$ along with $U^n$ and define the step by

$$
U^{n+1} = U^n + \Delta t\,V^n + \tfrac12\Delta t^2 A^n \tag{T3.2}
$$

$$
V^{\ast} = V^n + \tfrac12\Delta t\,A^n \tag{T3.3}
$$

$$
V^{n+1} = V^{\ast} + \tfrac12\Delta t\,A^{n+1} \tag{T3.4}
$$

- $V^\ast$: the velocity at the half step $t_n + \Delta t/2$.
- This is the Newmark scheme with $\beta = 0$, $\gamma = \tfrac12$.
- It is the same as (T3.1): write (T3.2) for the steps $n$ and $n-1$ and subtract: $U^{n+1} - 2U^n + U^{n-1} = \Delta t\,(V^n - V^{n-1}) + \tfrac12\Delta t^2 (A^n - A^{n-1})$. By (T3.3) and (T3.4) at the step before, $V^n - V^{n-1} = \tfrac12\Delta t\,(A^{n-1} + A^n)$. Insert: the right side is $\Delta t^2 A^n$, which is (T3.1) with $\ddot U(t_n) = A^n$.

**T3.3 The new acceleration.** $A^{n+1}$ makes (T2.1) hold at $t_{n+1}$ with the new displacement and the new velocity (T3.4):

$$
M A^{n+1} + C\left(V^\ast + \tfrac12\Delta t\,A^{n+1}\right) + K\,U^{n+1} = 0
$$

Collect $A^{n+1}$:

$$
\boxed{\left(M + \tfrac12\Delta t\,C\right) A^{n+1} = -K\,U^{n+1} - C\,V^\ast} \tag{T3.5}
$$

- The matrix on the left has one block per element, like $M$, because $C$ couples only the unknowns of one element (T2.2). Its inverse is formed once per element with a wall face; every other element uses $M^{-1}$. No global system is solved: the step is explicit.
- The walls enter implicitly ($V^{n+1}$, not $V^n$), so they do not shorten the stable step.
- With the Kelvin-Voigt term of T2.4 the right side gains $-K_\eta V^\ast$ (the half-step velocity; first order in $\Delta t$ for that term). This term is explicit, so it lowers the stable step: the constants $C(p)$ of T4 are measured without it, and a run with damping needs a smaller fraction $f$ (the implementation doc, section 4, gives the measurement).

**T3.4 The first acceleration.** At $t = 0$, from (T2.1) with the start values (T1.5):

$$
M A^0 = -K\,U^0 - C\,V^0 \tag{T3.6}
$$

**T3.5 The step in order.**

1. once: $A^0$ from (T3.6);
2. $U^{n+1}$ from (T3.2), $V^\ast$ from (T3.3);
3. $A^{n+1}$ from (T3.5);
4. $V^{n+1}$ from (T3.4); go to 2.

## T4. Size of the time step

The explicit step is stable only below a limit set by the smallest element. The rule is derived in the theory doc of the order benchmark ([order-benchmark.md](order-benchmark.md), T1) and repeated here:

$$
\boxed{\Delta t = \min\left(f\,C(p)\,\min_e \frac{h_e}{p^2\,c_{p,e}},\ \Delta t_{\max}\right)} \tag{T4.1}
$$

- $h_e = 6V_e/A_e$: inscribed diameter of tetrahedron $e$ ($V_e$ volume, $A_e$ total face area). $c_{p,e}$: its P-wave speed. $\min_e$: over all elements.
- $C(p)$ for $p = 1,\dots,6$: 0.113, 0.212, 0.282, 0.332, 0.367, 0.396 (measured; sources in the implementation doc of the order benchmark, section 3.1).
- $f \le 1$: the fraction typed in the deck. $\Delta t_{\max}$: an upper bound typed in the deck.
- The number of steps to the end time $T$ is $N = \lceil T/\Delta t \rceil$, so the run ends at $N\,\Delta t \ge T$ (the step is not shortened to land on $T$).

## T5. The start field of the tests

To move something without a source, the tests start from a smooth displacement on the bounding box of the mesh, $[x_{lo}, x_{hi}] \times [y_{lo}, y_{hi}] \times [z_{lo}, z_{hi}]$, with the edge lengths $L_x = x_{hi} - x_{lo}$ and so on:

$$
\mathbf u_0(\mathbf x) = \mathbf a\,\sin\frac{\pi (x - x_{lo})}{L_x}\,\sin\frac{\pi (y - y_{lo})}{L_y}\,\sin\frac{\pi (z - z_{lo})}{L_z} \tag{T5.1}
$$

- $\mathbf a$: a constant vector (m), typed in the deck.
- $\mathbf u_0$ is zero on the faces of the box, has one half wave per edge, and is not in equilibrium, so it starts to move at once and radiates through the walls.
- It is a test field, not a model of an earthquake.

## References

- Lysmer, J. and Kuhlemeyer, R. L., "Finite dynamic model for infinite media", *J. Eng. Mech. Div. ASCE* 95, 1969 (viscous boundary).
- Clayton, R. and Engquist, B., "Absorbing boundary conditions for acoustic and elastic wave equations", *Bull. Seism. Soc. Am.* 67, 1977.
- Newmark, N. M., "A method of computation for structural dynamics", *J. Eng. Mech. Div. ASCE* 85, 1959.
- Wave plan rev7, `/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`, section 5.4 and phase W1.
