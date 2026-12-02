---
title: "Order benchmark and cost model: theory"
feature: cvmsi-wave
kind: theory
branch: scec-wave-propagation
doc_revision: 1
updated: 2026-12-02
---

# Order benchmark and cost model: theory

Part of the [CVM-SI wave propagation feature](../README.md). How it is coded: [implementation doc](../implementation/order-benchmark.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** which polynomial order $p$ carries a wave of a given accuracy at the lowest computing cost. The cost of a run is split into three measurable factors (unknowns, steps, time per unknown and step), and the ideal time of a step on many ranks is defined so that a measured excess can be named. Every symbol is defined where it first appears; equations used again later are repeated there.

**Contents:** T1 stable time step · T2 nodes per wavelength · T3 error per period · T4 cost of a cubic wavelength for one period · T5 nodes needed for a target error · T6 ideal step time on many ranks

## T1. Stable time step of the explicit scheme

**T1.1 Semi-discrete system.** After the discontinuous Galerkin discretization in space, the displacement unknowns $u(t)$ (a vector of all degrees of freedom) obey

$$
M\,\ddot u = -K\,u \tag{T1.1}
$$

- $M$: mass matrix (symmetric positive definite). $K$: stiffness matrix of the SIPG Nitsche form (symmetric positive semi-definite).
- **Assumption A1:** no damping and no absorbing-wall term in this section. Both add a velocity term; the step used by the code is the one derived here (the implementation doc, section 3.1, says where the code sets it).

**T1.2 One mode.** Let $\omega_j^2 \ge 0$ and $\phi_j$ be the eigenvalues and eigenvectors of $M^{-1}K$. With $u = \sum_j a_j(t)\,\phi_j$, (T1.1) gives one equation per mode:

$$
\ddot a_j = -\omega_j^2\,a_j \tag{T1.2}
$$

**T1.3 Central difference.** With the time step $\Delta t$ and $a^n = a_j(n\,\Delta t)$, the central difference replaces $\ddot a$ by $(a^{n+1} - 2a^n + a^{n-1})/\Delta t^2$:

$$
a^{n+1} - (2 - \theta)\,a^n + a^{n-1} = 0, \qquad \theta = \Delta t^2\,\omega_j^2 \tag{T1.3}
$$

**T1.4 Stability.** Insert $a^n = z^n$ in (T1.3): $z^2 - (2-\theta)z + 1 = 0$. The product of the two roots is 1. For a negative discriminant, $(2-\theta)^2 < 4$, that is $0 < \theta < 4$, the roots are a complex pair of modulus 1: no growth. For $\theta > 4$ one root has modulus above 1 and the mode grows. At $\theta = 4$ the double root $z = -1$ gives $a^n = (c_1 + c_2 n)(-1)^n$, which grows linearly, so the limit itself is excluded. With $\theta = \Delta t^2 \omega_j^2$ for the largest $\omega_j$, called $\omega_{\max}$:

$$
\Delta t < \frac{2}{\omega_{\max}} \tag{T1.4}
$$

**T1.5 Step rule.** For order $p$ on an element of length $h$ with P-wave speed $c_p$, $\omega_{\max}$ grows as $p^2 c_p / h$ (**assumption A2**, the usual scaling of DG operators; it is not derived here, it is measured: the constant below absorbs it). Define the constant $C(p)$ by $2/\omega_{\max} = C(p)\,h_{\min}/(p^2 c_p)$ on a reference mesh. The step is then a chosen fraction $f \le 1$ of the limit:

$$
\boxed{\Delta t = f\,C(p)\,\min_e \frac{h_e}{p^2\,c_{p,e}}} \tag{T1.5}
$$

- $h_e$: inscribed diameter of tetrahedron $e$, $h_e = 6V_e/A_e$ ($V_e$ volume, $A_e$ total face area). $c_{p,e}$: P-wave speed of element $e$. $\min_e$: over all elements.
- $C(p)$ for $p = 1,\dots,6$: 0.113, 0.212, 0.282, 0.332, 0.367, 0.396 (measured; source in the implementation doc, section 3.1).
- $f$: the "cfl fraction" of the benchmark.

## T2. Nodes per wavelength

![Nodes per wavelength and the three factors of the cost](../figures/fig2_cost_model.png)

**T2.1 Nodes of a tetrahedron.** A polynomial of degree $p$ in three variables has

$$
N_p = \frac{(p+1)(p+2)(p+3)}{6} \tag{T2.1}
$$

coefficients, so a discontinuous element of order $p$ carries $N_p$ scalar nodes, not shared with its neighbours. Each node carries $d = 3$ displacement components.

**T2.2 Node spacing.** A mesh of $N_e$ tetrahedra filling the volume $V$ has $N_e N_p$ scalar nodes. The mean node spacing is the edge of the cube each node would own:

$$
\Delta = \left(\frac{V}{N_e\,N_p}\right)^{1/3} \tag{T2.2}
$$

**T2.3 Nodes per wavelength.** For a wave of wavelength $\lambda$:

$$
\boxed{n_\lambda = \frac{\lambda}{\Delta}} \tag{T2.3}
$$

**T2.4 Unknowns per cubic wavelength.** A cube of edge $\lambda$ holds $(\lambda/\Delta)^3 = n_\lambda^3$ scalar nodes (from T2.2 and T2.3), hence

$$
D_\lambda = d\,n_\lambda^3 = 3\,n_\lambda^3 \tag{T2.4}
$$

vector degrees of freedom (dofs).

## T3. Error per period

**T3.1 Measured quantity.** A plane S wave with exact displacement $u_{\text{ex}}(x,t)$ travels through a periodic cube for $n_T$ periods. The relative error at the end is

$$
E(n_T) = \frac{\lVert u_h - u_{\text{ex}}\rVert_{L^2}}{\lVert u_{\text{ex}}\rVert_{L^2}} \tag{T3.1}
$$

- $u_h$: the computed displacement at the end time. $\lVert\cdot\rVert_{L^2}$: the $L^2$ norm over the cube.

**T3.2 Error per period.** A scheme that carries the wave with a small phase-speed error shifts it a little more every period, so while $E \ll 1$ the error grows in proportion to the distance travelled (**assumption A3**; measured at 5, 20 and 40 periods, implementation doc section 4: it holds only roughly, see the last point below):

$$
E(n_T) \approx \varepsilon\,n_T, \qquad \boxed{\varepsilon = \frac{E(n_T)}{n_T}} \tag{T3.2}
$$

- $\varepsilon$ depends on the order $p$, on $n_\lambda$ and on the fraction $f$ of (T1.5).
- When $E$ is near 1 the wave is lost and $\varepsilon$ has no meaning.
- The measured $E$ at order 4 fits a constant offset (the error of the projected initial field and of the first steps) plus a growth per period. $E(n_T)/n_T$ counts the offset as growth, so it overstates the growth (by about 17 % at 40 periods for order 4). The cost model uses $E(40)/40$, which is on the safe side.
- The periodic cube has no wall: with exact data on a wall, the wall feeds the exact wave back in and the error stops growing.

## T4. Cost of one cubic wavelength for one period

**T4.1 Steps per period.** The period of the wave is $T = \lambda / c_s$ ($c_s$: S-wave speed). The number of steps in one period is $S = T/\Delta t$. With (T1.5) on a uniform mesh in a uniform material, $\Delta t \propto h$, and $h \propto \Delta$ at fixed $p$ (same mesh family), so with (T2.3):

$$
S = \frac{\lambda}{c_s\,\Delta t} \propto \frac{\lambda}{\Delta} = n_\lambda
\quad\Longrightarrow\quad
S(n_\lambda) = S_0\,\frac{n_\lambda}{n_{\lambda,0}} \tag{T4.1}
$$

- $S_0$: steps per period measured in one run at $n_{\lambda,0}$ nodes per wavelength (same $p$, same $f$).

**T4.2 Time per dof-step.** A run of $D$ vector dofs that takes the wall time $t_{\text{step}}$ per step on one compute node costs

$$
\tau = \frac{t_{\text{step}}}{D} \tag{T4.2}
$$

node-seconds per dof and step. **Assumption A4:** $\tau$ does not depend on the size of the run (the step is a sum of element and face kernels, each of fixed cost at fixed $p$). It depends on $p$ and on the machine.

**T4.3 Cost.** One cubic wavelength holds $D_\lambda = 3 n_\lambda^3$ dofs (T2.4), each advanced $S$ times per period (T4.1) at $\tau$ per dof-step (T4.2):

$$
\boxed{W = 3\,n_\lambda^3 \; S(n_\lambda) \; \tau} \tag{T4.3}
$$

- $W$: node-seconds per cubic wavelength of volume and per period of simulated time. A run over the volume $V$ for the time $T_{\text{sim}}$ costs $W\,(V/\lambda^3)\,(T_{\text{sim}}/T)$.
- With (T4.1), $W \propto n_\lambda^4$: one more node per wavelength costs both more unknowns and more steps.

## T5. Nodes needed for a target error

**T5.1 Interpolation.** The benchmark measures $\varepsilon$ at a few values $n_{\lambda,1} < n_{\lambda,2} < \dots$ of one order. Between two neighbours $i$ and $i+1$ with $\varepsilon_i \ge \varepsilon^\ast \ge \varepsilon_{i+1}$, a power law $\varepsilon \propto n_\lambda^{-q}$ is assumed (**assumption A5**: a straight line in the log-log plot between two measured points). The nodes per wavelength needed for the target $\varepsilon^\ast$ are

$$
\ln n_\lambda^\ast = \ln n_{\lambda,i} + \frac{\ln \varepsilon^\ast - \ln \varepsilon_i}{\ln \varepsilon_{i+1} - \ln \varepsilon_i}\,\bigl(\ln n_{\lambda,i+1} - \ln n_{\lambda,i}\bigr) \tag{T5.1}
$$

- If no measured point of the order reaches $\varepsilon^\ast$, the order "does not reach" the target in the tested range; nothing is extrapolated on that side.

**T5.2 Order choice.** For a target $\varepsilon^\ast$, each order gets $n_\lambda^\ast(p)$ from (T5.1), $S$ from (T4.1), and the cost from (T4.3):

$$
\boxed{W(p) = 3\,\bigl(n_\lambda^\ast(p)\bigr)^3\;S_0(p)\,\frac{n_\lambda^\ast(p)}{n_{\lambda,0}(p)}\;\tau(p)} \tag{T5.2}
$$

The cheapest order is the one with the smallest $W(p)$ on the machine that $\tau(p)$ was measured on.

## T6. Ideal step time on many ranks

**T6.1 One-rank cost.** One rank alone on a mesh of $N_{e,1}$ elements takes $t_1$ per step. Its cost per element and step is

$$
c_1 = \frac{t_1}{N_{e,1}} \tag{T6.1}
$$

**T6.2 Ideal time on $R$ ranks.** With $N_e$ elements split evenly over $R$ ranks, each rank advances $N_e/R$ elements. If the ranks did not disturb each other and communication were free (**assumption A6**, the definition of "ideal"), a step would take

$$
t_{\text{ideal}} = \frac{N_e}{R}\,c_1 \tag{T6.2}
$$

**T6.3 Excess.** The measured step time $t_R$ on $R$ ranks is compared with (T6.2):

$$
\boxed{t_{\text{excess}} = t_R - \frac{N_e}{R}\,c_1} \tag{T6.3}
$$

- A part of $t_{\text{excess}}$ is expected: cores of one node share memory bandwidth, and the exchange of face data between ranks takes time.
- The benchmark splits a rank's step into its own work and the time it waits for its neighbours (implementation doc 3.2), so the excess can be assigned to one or the other.

## References

- Hesthaven, J. S. and Warburton, T., *Nodal Discontinuous Galerkin Methods*, Springer 2008 (step limit of explicit DG schemes, scaling with $p^2/h$).
- Wave plan rev7, `/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`, phase K4.
