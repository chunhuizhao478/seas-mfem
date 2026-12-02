---
title: "BP5 static Okada check: theory"
feature: bp5-dip
kind: theory
branch: scec-benchmarks
doc_revision: 1
updated: 2026-12-02
---

# BP5 static Okada check: theory

Part of the [BP5 dip-slip feature](../README.md). How it is coded: [implementation doc](../implementation/okada-static-check.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** our BP5 runs, like Tandem's, carry more dip slip at the surface than the boundary-element codes. This part checks the quasi-static operator's dip traction against Okada's exact half-space solution, for an imposed strike-slip patch that breaks the free surface. It derives the quantities compared and the error measures. It also shows why, where the fault meets the surface, the exact field has no single value to compare against. Every symbol is defined where it first appears; equations used again later are repeated there.

**Contents:** T1 setting and notation · T2 the imposed slip · T3 the discrete traction · T4 Okada's reference · T5 the exact stress at the fault trace · T6 error measures

## T1. Setting and notation

**T1.1 Geometry.** BP5's fault is the vertical plane $y=0$. Here $x$ runs along strike, $z$ points up with the free surface at $z=0$, and the depth is $d=-z$. The two sides of the fault are

$$
\Omega^-=\{y<0\},\qquad \Omega^+=\{y>0\}. \tag{T1.1}
$$

- The face normal $\hat n=(0,1,0)$ points from $\Omega^-$ into $\Omega^+$.

**T1.2 Jump and average.** For a function $v$ with one-sided traces $v^\pm$ on the fault,

$$
[\![v]\!]=v^--v^+,\qquad \{\!\{v\}\!\}=\tfrac12\,(v^-+v^+). \tag{T1.2}
$$

**T1.3 Fault frame.** $t_1$ is the dip direction and $t_2$ the strike direction. On BP5

$$
t_1=(0,0,1),\qquad t_2=(-1,0,0). \tag{T1.3}
$$

**T1.4 Stress and dip traction.** With displacement $u$ and Lamé constants $\lambda,\mu$ ($\mu$ the shear modulus),

$$
\sigma=\lambda\,(\nabla\!\cdot u)\,I+\mu\,(\nabla u+\nabla u^{\mathsf T}),\qquad
\tau_\text{dip}=t_1\cdot\sigma\hat n=\sigma_{yz}. \tag{T1.4}
$$

- BP5 uses $\lambda=\mu=32.04$ GPa.
- The strike traction is $\tau_\text{strike}=t_2\cdot\sigma\hat n=-\sigma_{xy}$.

**T1.5 Free surface.** On $z=0$ the traction vanishes:

$$
\sigma e_z=0\quad\Longrightarrow\quad \sigma_{xz}=\sigma_{yz}=\sigma_{zz}=0\ \ \text{at } z=0. \tag{T1.5}
$$

So $\tau_\text{dip}=\sigma_{yz}$ is 0 at every point *of the surface*. T5 asks whether it tends to 0 when the surface is approached *along the fault*.

## T2. The imposed slip

![Slip patch and the corner node](../figures/fig1_patch_and_corner.png)

**T2.1 Slip.** The check imposes pure strike slip, written as Okada's Burgers vector $b=u(\Omega^-)-u(\Omega^+)$:

$$
[\![u]\!]=S(x,d)\,e_x,\qquad S(x,d)=S_0\,T(|x|;24,36)\,T(d;12,18),\qquad S_0=1\ \text{m}, \tag{T2.1}
$$

with $x$ and $d$ in km and the taper

$$
T(r;a,c)=\begin{cases}1 & r\le a\\ \cos^2\!\Big(\dfrac{\pi}{2}\,\dfrac{r-a}{c-a}\Big) & a<r<c\\ 0 & r\ge c,\end{cases} \tag{T2.2}
$$

which is $C^1$. At the surface, $S$ varies along strike only for $24<|x|<36$ km.

**T2.2 Slip gradient at the surface.** Write $\theta=\tfrac{\pi}{2}\,\tfrac{|x|-24}{12}=\pi(|x|-24)/24$, so the strike taper is $\cos^2\theta$. Since $\tfrac{d}{d|x|}\cos^2\theta=-2\cos\theta\sin\theta\,\tfrac{\pi}{24}=-\tfrac{\pi}{24}\sin2\theta$, for $24<|x|<36$ km at $d\le12$ km:

$$
\partial_x S=-\operatorname{sign}(x)\,S_0\,\frac{\pi}{24\ \text{km}}\,\sin2\theta. \tag{T2.3}
$$

- The largest value is at $|x|=30$ km ($\theta=\pi/4$, $\sin2\theta=1$): $|\partial_xS|=\pi/24$ m/km $=1.309\times10^{-4}$, so $\mu\,|\partial_xS|=4.19$ MPa.

## T3. The discrete traction

**T3.1 SIPG traction.** At each quadrature point of a fault face, the operator forms the symmetric interior penalty (Nitsche) traction, as in Tandem (Uphoff et al. 2023, eq. 23a):

$$
T_h=\underbrace{\{\!\{\sigma(u_h)\}\!\}\,\hat n}_{\text{stress part}}\;\underbrace{-\,\delta\,\big([\![u_h]\!]-S\big)}_{\text{penalty part}}. \tag{T3.1}
$$

- $u_h$ is the discrete displacement; $S$ here is the slip of (T2.1) embedded in 3-D.
- The dip and strike tractions are $t_1\cdot T_h$ and $t_2\cdot T_h$.

**T3.2 Penalty.** With $D=3$ the dimension and $p$ the polynomial order,

$$
\delta=\pi_f\,\frac{p_1+p_2}{4},\qquad p_i=(D+1)\,c_N\,\frac{D\,|J_F|}{|J_i|}\,\frac{(D\lambda+2\mu)^2}{2\mu},\qquad c_N=\frac{p\,(p+D-1)}{D}. \tag{T3.2}
$$

- $|J_F|$ is the face Jacobian, $|J_i|$ that of the element on side $i$, and $\pi_f$ a scale factor (1 on BP5).
- Since $|J_F|/|J_i|\sim1/h$ for element size $h$, $\delta\sim p^2\mu/h$. With $\lambda=\mu$ and $p=4$: $p_i/2=4\cdot8\cdot3\cdot12.5\,\mu\cdot|J_F|/|J_i|/2$, so $\delta=600\,\mu\,|J_F|/|J_i|$.

**T3.3 Nodal values.** The quadrature-point traction is $L^2$-projected onto the nodal (Gauss-Lobatto) basis of the face, component by component on $(t_1,t_2)$. Gauss-Lobatto nodes include the face's edges, so the top edge of every surface-breaking fault face carries nodes. Friction acts on these nodal values.

**T3.4 Consistency.** If $u_h$ is replaced by the exact $u$, then $[\![u]\!]=S$ and $\{\!\{\sigma(u)\}\!\}\hat n=\sigma(u)\hat n$, so (T3.1) returns the exact traction wherever $\sigma(u)$ is continuous.

## T4. Okada's reference

**T4.1 Tiles.** Okada (1992) gives the displacement and its gradient in a half-space for a uniform-slip rectangle. The patch (T2.1) is approximated by square tiles of side $h_t$, centred at

$$
x_k=k\,h_t,\qquad d_j=(j+\tfrac12)\,h_t, \tag{T4.1}
$$

each with the uniform slip $S(x_k,d_j)$. The fields of all tiles are summed.

**T4.2 Stress on the plane.** Okada's displacement jumps across the fault plane, so the stress is evaluated at $y=\pm\Delta$, $\Delta=1$ m, and averaged:

$$
\sigma^\text{Ok}(x,0,-d)=\tfrac12\big(\sigma(x,+\Delta,-d)+\sigma(x,-\Delta,-d)\big), \tag{T4.2}
$$

with $\sigma$ from the gradient by (T1.4). Its dip and strike tractions use the same $t_1,t_2$ and $\hat n$ as (T1.3) and (T3.1).

**T4.3 Reference check.** The sum is formed with $h_t=500/3$ m and $500/9$ m. Every evaluation point below the surface is a tile centre on both grids; the points at $d=0$ lie on the top edge of the top tiles, which is the free surface itself. The reference is accepted when the dip and the strike traction each change by less than 1 % of their largest value between the two.

- This check compares values at fixed points. T5 shows that at $d=0$ both tile sizes return exactly 0 by (T1.5), so the check cannot see the behaviour just below the surface.

## T5. The exact stress at the fault trace

![Okada's dip traction near the trace](../figures/fig2_okada_near_trace.png)

**T5.1 Tangential derivatives.** On the fault, the displacement jumps by $S\,e_x$ (T2.1). Its derivatives *along* the fault ($x$ and $z$) therefore jump by those of $S$:

$$
[\![\partial_x u_x]\!]=\partial_x S,\qquad [\![\partial_z u_x]\!]=\partial_z S,\qquad [\![\partial_x u_y]\!]=[\![\partial_x u_z]\!]=[\![\partial_z u_y]\!]=[\![\partial_z u_z]\!]=0. \tag{T5.1}
$$

**T5.2 Traction continuity.** Equilibrium across the fault needs $[\![\sigma\hat n]\!]=0$, so $[\![\sigma_{yy}]\!]=0$. With $\sigma_{yy}=\lambda(\partial_xu_x+\partial_yu_y+\partial_zu_z)+2\mu\,\partial_yu_y$ from (T1.4) and (T5.1):

$$
0=\lambda\,\partial_xS+(\lambda+2\mu)\,[\![\partial_yu_y]\!]
\quad\Longrightarrow\quad
[\![\partial_yu_y]\!]=-\frac{\lambda}{\lambda+2\mu}\,\partial_xS. \tag{T5.2}
$$

**T5.3 The vertical normal stress.** With $\sigma_{zz}=\lambda(\partial_xu_x+\partial_yu_y+\partial_zu_z)+2\mu\,\partial_zu_z$, (T5.1) and (T5.2):

$$
[\![\sigma_{zz}]\!]=\lambda\Big(\partial_xS-\frac{\lambda}{\lambda+2\mu}\,\partial_xS\Big)=\frac{2\lambda\mu}{\lambda+2\mu}\,\partial_xS=\tfrac23\,\mu\,\partial_xS\quad(\lambda=\mu). \tag{T5.3}
$$

**T5.4 Contradiction at the trace.** (T5.3) holds at every depth on the fault, however small. The free surface (T1.5) needs $\sigma_{zz}=0$ on both sides at $z=0$, so there the jump is 0. If the stress on both sides were continuous up to the trace, both would hold at the trace, which is impossible where $\partial_xS\ne0$. So at least one side is discontinuous there.

- **Assumption A1** (homogeneous material, pure strike slip on a vertical plane, as in this check): the field is antisymmetric about $y=0$, so $\sigma_{zz}$ is odd in $y$ and $\sigma_{zz}^\pm=\mp\tfrac12[\![\sigma_{zz}]\!]$ on the fault. Then (T5.3) gives $\sigma_{zz}^\pm=\mp\tfrac13\mu\,\partial_xS\ne0$ just below the trace on each side, against 0 on the surface: both sides are discontinuous.

$$
\boxed{\partial_xS\ne0\ \text{at the trace (and A1)}\ \Longrightarrow\ \sigma\ \text{is not continuous up to the trace on either side}} \tag{T5.4}
$$

- The value of $\sigma$ at the trace depends on the direction of approach: along the surface $\tau_\text{dip}\to0$; along the fault it need not.

**T5.5 Measured along-fault limit.** Okada's $\tau_\text{dip}$ by (T4.2), at $x=30$ km, with $h_t=56$ m and $19$ m (corner probe, 2026-12-01; values in the implementation doc, section 4):

- Below about 100 m both tile sizes agree. Closer to the surface, the drop towards 0 happens within about 25 m with 56 m tiles and within about 5 m with 19 m tiles, so the drop scales with the tile size, not the physics.
- With 19 m tiles the value levels off at $-0.88$ MPa at 25 to 50 m depth. At $x=27$ km it levels off at $-0.62$ MPa.
- Dividing by $\mu\,\partial_xS$ from (T2.3) ($-4.19$ and $-2.96$ MPa) gives 0.21 at both points:

$$
\boxed{\lim_{d\to0^+}\tau^\text{Okada}_\text{dip}\big|_\text{along the fault}\approx 0.21\,\mu\,\partial_xS} \tag{T5.5}
$$

- The coefficient is measured at two points with finite tiles and is not derived. It is close to $2/(3\pi)=0.212$, which may be a coincidence.

**T5.6 Consequence for the comparison.** At $d=0$ the reference has two values, 0 on the surface and (T5.5) along the fault. A nodal value at the corner cannot converge to both. Below the surface, the exact field is smooth and (T3.4) holds.

## T6. Error measures

**T6.1 Pointwise.** At each evaluation point $i$ (depth $d_i$), the error of a traction component $c\in\{\text{dip},\text{strike}\}$ is $e_i^c=\tau_{h,i}^c-\tau_i^{c,\text{Ok}}$.

**T6.2 Normalised RMS.** For a set $I$ of points,

$$
E(I,c)=\frac{\sqrt{\tfrac1{|I|}\sum_{i\in I}(e^c_i)^2}}{\max_{i\in A}|\tau^{c,\text{Ok}}_i|}, \tag{T6.1}
$$

- $A$ is the set of all 669 points, so every measure has the same denominator (0.807 MPa for dip in job 1183594).

The three measures of the plan are

$$
\begin{aligned}
e_\text{near}&=E(\{d_i\le2.75\},\text{dip}),\\
e_\text{deep}&=E(\{5.25\le d_i\le15\},\text{dip}),\\
e_\text{strike}&=E(\{5.25\le d_i\le15\},\text{strike}),
\end{aligned} \tag{T6.2}
$$

with depths in km.

**T6.3 Outcomes (plan rev2).** At p4 and 2.5 km elements: O-A if $e_\text{near}\le0.10$, $e_\text{deep}\le0.10$ and $e_\text{near}$ falls at least twofold from p1 to p4; O-B if $e_\text{deep}\le0.10$, $e_\text{near}\ge0.30$ and $e_\text{near}$ falls less than 1.5-fold from p2 to p4; O-C if $e_\text{deep}\ge0.30$ or $e_\text{strike}\ge0.10$.

- By T5.6, $e_\text{near}$ as defined in (T6.2) includes the $d=0$ row, where the reference is ambiguous. The implementation doc (section 4) reports it both with and without that row.

## References

- Okada, Y. (1992), Internal deformation due to shear and tensile faults in a half-space, Bull. Seismol. Soc. Am. 82(2), 1018-1040.
- Uphoff, C., D. A. May and A.-A. Gabriel (2023), A discontinuous Galerkin method for sequences of earthquakes and aseismic slip on multiple faults using unstructured curvilinear grids, Geophys. J. Int. 233(1), 586-626.
- Jiang, J., et al. (2022), Community-driven code comparisons for three-dimensional dynamic modeling of sequences of earthquakes and aseismic slip, J. Geophys. Res. 127, e2021JB023519.
- Plan rev2: `/mnt/project-files/scec-database/bp5-dip-okada/bp5-dip-okada-plan-rev2.pdf`. Problem summary: `/mnt/project-files/scec-database/bp5-dip-okada/dip-corner-problem/bp5-dip-corner-problem-rev1.pdf`.
