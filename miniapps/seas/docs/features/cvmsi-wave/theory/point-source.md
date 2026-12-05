---
title: "Point source for the wave driver: theory"
feature: cvmsi-wave
kind: theory
branch: scec-wave-propagation
doc_revision: 1
updated: 2026-12-04
---

# Point source for the wave driver: theory

Part of the [CVM-SI wave propagation feature](../README.md). How it is coded: [implementation doc](../implementation/point-source.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** how an earthquake given by a magnitude, a position and a mechanism becomes a load vector in the wave driver (phase W2). The steps are: magnitude to moment, mechanism to moment tensor, tensor and position into the mesh frame, the time function, the load in the weak form, the load on the nodes, and the term in the time step. The wave problem itself and its time step are in the [theory doc of the wave driver](wave-driver.md); equations taken from it are repeated here with their numbers there. Every symbol is defined where it first appears.

**Contents:** T1 from magnitude and mechanism to the moment tensor · T2 into the mesh frame · T3 the time function · T4 the source in the weak form · T5 the load on the nodes (tetrahedron; triangle forms listed) · T6 two exact checks · T7 the source in the time step · T8 when one point is enough

**Workflow of the source, in one line:**

$$
(M_w,\ \phi,\ \delta,\ \lambda)\ \xrightarrow{\text{T1}}\ \mathbf M^{\rm NED}\ \xrightarrow{\text{T2}}\ \mathbf M,\ \mathbf x_s\ \xrightarrow{\text{T4, T5}}\ \mathbf b\ \xrightarrow{\text{T3, T7}}\ F(t) = s(t - t_0)\,\mathbf b
$$

## T1. From magnitude and mechanism to the moment tensor

![The fault plane, its normal and its slip vector](../figures/fig5_source_mechanism.png)

**T1.1 Seismic moment.** The size of an earthquake is its scalar seismic moment $M_0$ (N m): shear modulus times rupture area times mean slip. The moment magnitude $M_w$ (no unit) is defined from it. The form used here is the standard of IASPEI (2005), $M_w = \tfrac23(\log_{10}M_0 - 9.1)$ with $M_0$ in N m. Solved for $M_0$:

$$
M_0 = 10^{\,1.5\,M_w + 9.1}\ \text{N m} \tag{T1.1}
$$

- Worked number: $M_w = 5$ gives $1.5 \times 5 + 9.1 = 16.6$ and $M_0 = 10^{16.6} = 3.981 \times 10^{16}$ N m.
- One magnitude unit is a factor $10^{1.5} = 31.6$ in moment.
- The original paper (Hanks and Kanamori 1979) has $\log_{10}M_0 = 1.5\,M_w + 16.05$ in dyne cm, which is the constant 9.05 in N m ($1$ N m $= 10^7$ dyne cm). The two constants differ by a factor $10^{0.05} = 1.122$ in $M_0$ (12 %). Codes and catalogues use one or the other. A comparison with another code must therefore use the same $M_0$ in N m, not only the same $M_w$: $M_0$ can be given directly in place of $M_w$, and then (T1.1) is not used.

**T1.2 The frame NED.** In this section vectors have the components north, east, down, written $x$, $y$, $z$ or $1$, $2$, $3$. This is the frame in which seismology defines the angles of a mechanism.

**T1.3 Strike, dip, rake.** A shear earthquake is slip on a plane (Aki and Richards 2002, section 4.2).

- Strike $\phi$: the azimuth of the horizontal line in the plane, clockwise from north, chosen so that the plane dips to the right when one looks along the strike.
- Dip $\delta$: the angle of the plane below the horizontal, $0 < \delta \le 90°$.
- Rake $\lambda$: the direction in which the hanging wall (the block above the plane) moves against the foot wall, measured in the plane from the strike direction, positive upward.

Two unit vectors lie in the plane:

$$
\hat{\mathbf e}_\phi = \begin{pmatrix}\cos\phi\\ \sin\phi\\ 0\end{pmatrix}, \qquad
\hat{\mathbf e}_\delta = \begin{pmatrix}-\cos\delta\,\sin\phi\\ \ \ \cos\delta\,\cos\phi\\ \sin\delta\end{pmatrix} \tag{T1.2}
$$

- $\hat{\mathbf e}_\phi$: along the strike (horizontal, azimuth $\phi$).
- $\hat{\mathbf e}_\delta$: down the dip. Its horizontal part has the azimuth $\phi + 90°$, that is $(\cos(\phi + 90°), \sin(\phi + 90°)) = (-\sin\phi, \cos\phi)$, with the length $\cos\delta$; its downward part is $\sin\delta$.
- Both have length one and $\hat{\mathbf e}_\phi\cdot\hat{\mathbf e}_\delta = -\cos\delta\sin\phi\cos\phi + \cos\delta\cos\phi\sin\phi = 0$.

**T1.4 Normal of the plane.** A unit vector perpendicular to the plane is the cross product of the two vectors of (T1.2). Component by component:

$$
\hat{\mathbf e}_\phi \times \hat{\mathbf e}_\delta = \begin{pmatrix}
\sin\phi\,\sin\delta - 0\\
0 - \cos\phi\,\sin\delta\\
\cos\phi\,\cos\delta\cos\phi + \sin\phi\,\cos\delta\sin\phi
\end{pmatrix}
= \begin{pmatrix}\sin\delta\,\sin\phi\\ -\sin\delta\,\cos\phi\\ \cos\delta\end{pmatrix}
$$

Its down component $\cos\delta$ is not negative, so it points down, into the foot wall (the block below the plane). The normal used here points the other way, from the foot wall into the hanging wall:

$$
\hat{\mathbf n} = -\,\hat{\mathbf e}_\phi \times \hat{\mathbf e}_\delta = \begin{pmatrix}-\sin\delta\,\sin\phi\\ \ \ \sin\delta\,\cos\phi\\ -\cos\delta\end{pmatrix} \tag{T1.3}
$$

- The sign of $\hat{\mathbf n}$ together with the sign of $\hat{\mathbf s}$ below does not matter for the result (T1.5): changing both changes nothing. (T1.3) and (T1.4) are the pair of Aki and Richards.

**T1.5 Slip vector.** The hanging wall moves by the rake angle from the strike direction toward the up-dip direction $-\hat{\mathbf e}_\delta$:

$$
\hat{\mathbf s} = \cos\lambda\,\hat{\mathbf e}_\phi - \sin\lambda\,\hat{\mathbf e}_\delta
= \begin{pmatrix}
\cos\lambda\cos\phi + \cos\delta\,\sin\lambda\,\sin\phi\\
\cos\lambda\sin\phi - \cos\delta\,\sin\lambda\,\cos\phi\\
-\sin\lambda\,\sin\delta
\end{pmatrix} \tag{T1.4}
$$

- $\hat{\mathbf s}$ has length one and lies in the plane: $\hat{\mathbf s}\cdot\hat{\mathbf n} = 0$, because $\hat{\mathbf n}$ is perpendicular to $\hat{\mathbf e}_\phi$ and $\hat{\mathbf e}_\delta$.
- Example: rake $90°$ (thrust) gives $\hat{\mathbf s} = -\hat{\mathbf e}_\delta$, whose down component $-\sin\delta$ is negative: the hanging wall moves up.

**T1.6 Moment tensor of a shear source.** Slip in the direction $\hat{\mathbf s}$ on a plane with the normal $\hat{\mathbf n}$ in an isotropic medium is equivalent to the symmetric tensor (Aki and Richards 2002, equation 3.21 with 3.20)

$$
\boxed{\mathbf M^{\rm NED} = M_0\left(\hat{\mathbf s}\,\hat{\mathbf n}^{T} + \hat{\mathbf n}\,\hat{\mathbf s}^{T}\right)}, \qquad M^{\rm NED}_{ij} = M_0\,(s_i n_j + n_i s_j) \tag{T1.5}
$$

- Unit: N m. Symmetric by construction.
- Trace: $M_{ii} = 2M_0\,\hat{\mathbf s}\cdot\hat{\mathbf n} = 0$: a shear source changes no volume.
- **Assumption S1:** the source is a pure shear dislocation (a double couple) when it is given by strike, dip and rake. A general symmetric tensor (six numbers) is also accepted as input, see T1.8; nothing after T1 assumes zero trace.
- (T1.5) does not change when $\hat{\mathbf s}$ and $\hat{\mathbf n}$ are exchanged. A point source cannot tell the fault plane from the plane perpendicular to the slip (the auxiliary plane); either set of angles from a catalogue gives the same waves.

**T1.7 The six components.** Insert (T1.3) and (T1.4) into (T1.5). One component is written out; the others follow in the same way.

- $M_{zz} = 2M_0\,s_z n_z = 2M_0\,(-\sin\lambda\sin\delta)(-\cos\delta) = M_0\,\sin 2\delta\,\sin\lambda$, with $2\sin\delta\cos\delta = \sin 2\delta$.

$$
\begin{aligned}
M_{xx} &= -M_0\,(\sin\delta\cos\lambda\sin2\phi + \sin2\delta\sin\lambda\sin^2\phi), &
M_{xy} &= M_0\,(\sin\delta\cos\lambda\cos2\phi + \tfrac12\sin2\delta\sin\lambda\sin2\phi),\\
M_{yy} &= M_0\,(\sin\delta\cos\lambda\sin2\phi - \sin2\delta\sin\lambda\cos^2\phi), &
M_{xz} &= -M_0\,(\cos\delta\cos\lambda\cos\phi + \cos2\delta\sin\lambda\sin\phi),\\
M_{zz} &= M_0\,\sin2\delta\sin\lambda, &
M_{yz} &= -M_0\,(\cos\delta\cos\lambda\sin\phi - \cos2\delta\sin\lambda\cos\phi)
\end{aligned} \tag{T1.6}
$$

- (T1.6) is the list of Aki and Richards (2002, box 4.4). It is a second form of (T1.5), typed independently, and the two are compared as a test.
- Worked example: a vertical plane striking north with left-lateral slip has $\phi = 0$, $\delta = 90°$, $\lambda = 0$. Then $\hat{\mathbf n} = (0, 1, 0)$ (east), $\hat{\mathbf s} = (1, 0, 0)$ (north), and the only components that are not zero are $M_{xy} = M_{yx} = M_0$. (T1.6) gives the same: $M_{xy} = M_0 \sin 90° \cos 0 \cos 0 = M_0$.

**T1.8 A catalogue tensor as input.** Catalogues publish the six components in the frame up, south, east, written $(r, \theta, \varphi)$. The unit vectors are related to NED by $\hat{\mathbf r} = -\hat{\mathbf z}$, $\hat{\boldsymbol\theta} = -\hat{\mathbf x}$, $\hat{\boldsymbol\varphi} = \hat{\mathbf y}$. A tensor component changes sign once for each of its two indices that belongs to a flipped axis ($x$ and $z$ flip, $y$ does not):

$$
M_{xx} = M_{\theta\theta},\quad M_{yy} = M_{\varphi\varphi},\quad M_{zz} = M_{rr},\quad M_{xy} = -M_{\theta\varphi},\quad M_{xz} = M_{r\theta},\quad M_{yz} = -M_{r\varphi} \tag{T1.7}
$$

- For such an input the scalar moment is $M_0 = \sqrt{\tfrac12 M_{ij}M_{ij}}$; for (T1.5) this gives back $M_0$, because $M_{ij}M_{ij} = M_0^2\,(s_i n_j + n_i s_j)(s_i n_j + n_i s_j) = M_0^2\,(1 + 0 + 0 + 1) = 2M_0^2$ with $\hat{\mathbf s}\cdot\hat{\mathbf n} = 0$.

## T2. Into the mesh frame

**T2.1 The mesh frame.** The mesh has the axes east, north, up (ENU), in metres, on a flat map. From NED to ENU the first two components change places and the third changes sign:

$$
\mathbf R = \begin{pmatrix} 0&1&0\\ 1&0&0\\ 0&0&-1 \end{pmatrix} \tag{T2.1}
$$

- $\mathbf R$ is orthogonal ($\mathbf R\mathbf R^T = \mathbf I$) with determinant $+1$: both frames are right-handed.

**T2.2 Grid north is not true north.** The Earth's surface is mapped to the plane by a map projection (a transverse Mercator projection, UTM). On such a map the mesh axis "north" (grid north) differs from the direction to the pole (true north) by the grid convergence $\gamma$:

$$
\text{grid azimuth} = \text{true azimuth} - \gamma \tag{T2.2}
$$

- $\gamma$ is measured from the projection itself: project the epicentre and a point a small step to the true north of it; the grid azimuth of the step is $-\gamma$ by (T2.2) with true azimuth zero.
- A closed form, to first order, for a transverse Mercator projection with the central meridian $\Lambda_0$, at the longitude $\Lambda$ and the latitude $\Phi$, serves as a check of the measured value: $\tan\gamma = \tan(\Lambda - \Lambda_0)\,\sin\Phi$.
- Worked number: UTM zone 11 has $\Lambda_0 = -117°$. At $\Lambda = -120°$, $\Phi = 34°$: $\tan\gamma = \tan(-3°)\sin 34° = -0.0524 \times 0.5592 = -0.0293$, $\gamma = -1.68°$. A strike of $40°$ becomes a grid azimuth of $41.68°$.

**T2.3 The rotation.** A horizontal direction with the true azimuth $\alpha$ has the NED components $(\cos\alpha, \sin\alpha, 0)$. By (T2.2) it must get the components $(\cos(\alpha - \gamma), \sin(\alpha - \gamma), 0)$ along grid north, grid east, down. The rotation about the vertical that does this is

$$
\mathbf G(\gamma) = \begin{pmatrix} \cos\gamma&\sin\gamma&0\\ -\sin\gamma&\cos\gamma&0\\ 0&0&1 \end{pmatrix} \tag{T2.3}
$$

- Check: $\mathbf G(\gamma)\,(\cos\alpha, \sin\alpha, 0)^T = (\cos\alpha\cos\gamma + \sin\alpha\sin\gamma,\ -\cos\alpha\sin\gamma + \sin\alpha\cos\gamma,\ 0)^T = (\cos(\alpha - \gamma), \sin(\alpha - \gamma), 0)^T$.
- **Assumption S2:** the map is treated as a rigid rotation at the source: the change of scale of the projection (at most 0.04 % at the central meridian of a UTM zone and 0.1 % at its edge) and the curvature of the Earth are left out.

**T2.4 The tensor in the mesh frame.** A vector $\mathbf a$ in NED becomes $\mathbf Q\,\mathbf a$ in the mesh frame, with $\mathbf Q = \mathbf R\,\mathbf G(\gamma)$ (first to grid north, then the change of axes). A tensor built from products of vectors, as (T1.5), transforms with $\mathbf Q$ on each side:

$$
\boxed{\mathbf M = \mathbf Q\,\mathbf M^{\rm NED}\,\mathbf Q^{T}, \qquad \mathbf Q = \mathbf R\,\mathbf G(\gamma)} \tag{T2.4}
$$

- Because $\mathbf Q\,(\hat{\mathbf s}\hat{\mathbf n}^T)\,\mathbf Q^T = (\mathbf Q\hat{\mathbf s})(\mathbf Q\hat{\mathbf n})^T$.
- From here on $\mathbf M$ and all vectors are in the mesh frame, with the components $1, 2, 3$ = east, north, up.

**T2.5 The position.** The same projection gives the easting $E$ and the northing $N$ (m) of the epicentre. With the mesh origin $(E_0, N_0)$ and the depth $d$ (m, positive down, measured from the plane $z = 0$ of the mesh):

$$
\mathbf x_s = (E - E_0,\ N - N_0,\ -d) \tag{T2.5}
$$

- **Assumption S2b:** the free surface of the mesh is the flat plane $z = 0$, and catalogue depths are taken as depths below it. A catalogue depth is in fact below sea level or below the local ground; with a flat mesh the two are not told apart. A mesh with topography needs a stated datum and is not part of this phase.

## T3. The time function

![The Brune moment-rate function and its spectrum](../figures/fig7_brune.png)

**T3.1 Moment in time.** The moment is released over a finite time. The tensor is its final value times a function without unit that rises from 0 to 1 and starts at the origin time $t_0$ (s):

$$
\mathbf M(t) = \mathbf M\; s(t - t_0), \qquad s(\tau) = 0 \ \text{for}\ \tau \le 0, \qquad s(\tau) \to 1 \ \text{for}\ \tau \to \infty \tag{T3.1}
$$

- **Assumption S3:** every component of the tensor has the same time function (the mechanism does not change during the rupture).

**T3.2 The Brune function.** The shape is that of Brune (1970). Its rate, for $\tau > 0$, with the corner frequency $f_c$ (Hz) and $\omega_c = 2\pi f_c$ (rad/s):

$$
\dot s(\tau) = \omega_c^2\,\tau\,e^{-\omega_c\tau} \tag{T3.2}
$$

Integrate from 0 to $\tau$, by parts with $u = \omega_c\tau'$ and $dv = \omega_c e^{-\omega_c\tau'}d\tau'$, so $v = -e^{-\omega_c\tau'}$:

$$
s(\tau) = \int_0^\tau \omega_c^2\,\tau' e^{-\omega_c\tau'}\,d\tau'
= \left[-\omega_c\tau' e^{-\omega_c\tau'}\right]_0^\tau + \int_0^\tau \omega_c e^{-\omega_c\tau'}\,d\tau'
= -\omega_c\tau\,e^{-\omega_c\tau} + 1 - e^{-\omega_c\tau}
$$

$$
\boxed{s(\tau) = 1 - (1 + \omega_c\tau)\,e^{-\omega_c\tau}\quad (\tau > 0), \qquad s(\tau) = 0 \quad (\tau \le 0)} \tag{T3.3}
$$

- $s(0) = 0$ and $\dot s(0) = 0$: the run starts from rest without a jump in the load or in its rate. $s \to 1$: the run ends with the full moment (T1.1).
- The rate is largest at $\tau = 1/\omega_c$ (set the derivative of (T3.2), $\omega_c^2 (1 - \omega_c\tau) e^{-\omega_c\tau}$, to zero).
- $s$ reaches 0.99 at $\omega_c\tau = 6.64$ (solve $(1 + x)e^{-x} = 0.01$), that is at $\tau = 1.06/f_c$.

**T3.3 The spectrum.** The Fourier transform of the moment rate $M_0\,\dot s$, with $\int_0^\infty \tau\,e^{-(\omega_c + i\omega)\tau}d\tau = 1/(\omega_c + i\omega)^2$ and $\omega = 2\pi f$:

$$
\left|\int_0^\infty M_0\,\dot s(\tau)\,e^{-i\omega\tau}\,d\tau\right| = \frac{M_0\,\omega_c^2}{|\omega_c + i\omega|^2} = \frac{M_0}{1 + (f/f_c)^2} \tag{T3.4}
$$

- Flat at $M_0$ below $f_c$, falling as $f^{-2}$ above. At $f = f_c$ it is $M_0/2$.
- The source radiates above the highest frequency the mesh carries when $f_c$ is near or above that frequency. Those waves are not resolved; the plan keeps the physical source and low-passes the outputs at the mesh limit afterwards (plan rev7, section 2.4; the surface output of its section 5.5, phase W4, is labelled as unfiltered).

**T3.4 The corner frequency.** From the moment and a stress drop $\Delta\sigma$ (Pa), with $\beta$ (m/s) the shear speed at the source (Brune 1970; the constant 0.49 is the one in common use in SI units):

$$
f_c = 0.49\,\beta\left(\frac{\Delta\sigma}{M_0}\right)^{1/3} \tag{T3.5}
$$

- Unit: $\Delta\sigma/M_0$ is Pa/(N m) = 1/m³, its cube root 1/m, times m/s gives 1/s.
- Worked number, $M_w = 5$, $\Delta\sigma = 3$ MPa, $\beta = 3500$ m/s: $\Delta\sigma/M_0 = 3 \times 10^6 / 3.981 \times 10^{16} = 7.536 \times 10^{-11}$ m⁻³, cube root $4.224 \times 10^{-4}$ m⁻¹, $f_c = 0.49 \times 3500 \times 4.224 \times 10^{-4} = 0.724$ Hz.
- **Assumption S4:** the stress drop is an input, not a measured property of the earthquake. $f_c$ can also be typed directly.

## T4. The source in the weak form

**T4.1 A stress the elastic law does not carry.** A moment tensor acts on the medium as a stress concentrated at the point $\mathbf x_s$ that Hooke's law does not account for (the stress glut of Backus and Mulcahy 1976; Aki and Richards 2002, section 3.4). Hooke's law of the wave driver, (T1.2) there, $\boldsymbol\sigma(\mathbf u) = \lambda(\nabla\cdot\mathbf u)\mathbf I + 2\mu\,\boldsymbol\varepsilon(\mathbf u)$, is replaced by

$$
\boldsymbol\sigma^{\rm tot} = \boldsymbol\sigma(\mathbf u) - \mathbf m, \qquad \mathbf m(\mathbf x, t) = \mathbf M(t)\,\delta(\mathbf x - \mathbf x_s) \tag{T4.1}
$$

- $\mathbf u$: displacement (m). $\boldsymbol\sigma(\mathbf u)$: the elastic stress (Pa). $\lambda$, $\mu$ here are the Lamé moduli (Pa), not the rake and not a wavelength.
- $\delta(\mathbf x - \mathbf x_s)$: the Dirac delta in three dimensions (1/m³), defined by $\int_V g(\mathbf x)\,\delta(\mathbf x - \mathbf x_s)\,dV = g(\mathbf x_s)$ for a smooth $g$ and a volume $V$ with $\mathbf x_s$ inside. $\mathbf m$ is then N m / m³ = Pa.
- The equation of motion, (T1.1) of the wave driver, holds with the total stress:

$$
\rho\,\ddot{\mathbf u} = \nabla\cdot\boldsymbol\sigma^{\rm tot} \tag{T4.2}
$$

**T4.2 The same thing as a body force.** Insert (T4.1) into (T4.2):

$$
\rho\,\ddot u_i = \partial_j\sigma_{ij}(\mathbf u) + f_i, \qquad f_i = -M_{ij}(t)\,\partial_j\delta(\mathbf x - \mathbf x_s) \tag{T4.3}
$$

- $\partial_j$: derivative with respect to $x_j$; a repeated index is summed.
- The derivative of a delta is a pair of opposite forces an infinitesimal distance apart. $M_{12}$ is a pair of forces along axis 1 separated along axis 2, and $M_{21}$ the pair along 2 separated along 1, which cancels the torque of the first. That is the double couple.

**T4.3 Weak form on one element.** Multiply (T4.2) by a test function $\mathbf w$ (a polynomial on the element, as in T2.2 of the wave driver), integrate over one tetrahedron $e$ and integrate by parts, with $\mathbf n_e$ its outward unit normal:

$$
\int_e \rho\,\ddot{\mathbf u}\cdot\mathbf w\,dV + \int_e \boldsymbol\sigma^{\rm tot} : \nabla\mathbf w\,dV - \int_{\partial e} (\boldsymbol\sigma^{\rm tot}\,\mathbf n_e)\cdot\mathbf w\,dA = 0 \tag{T4.4}
$$

- $\mathbf A : \mathbf B = A_{ij}B_{ij}$. $(\nabla\mathbf w)_{ij} = \partial_j w_i$.

**Assumption S0 (dimension):** the wave driver is three-dimensional and its elements are tetrahedra; it refuses any other mesh (implementation doc of the wave driver). T4 to T6 are written for a tetrahedron. They hold in the same way for a triangle in two dimensions; the triangle forms are listed in T5.4 so that the derivation is complete, but no code of this phase uses them.

**Assumption S5 (for this derivation):** the source point lies strictly inside one element $e_s$. The case of a point on a face, an edge or a vertex is treated in T5.3.

- Face integrals: $\mathbf m = 0$ on every face, so $\boldsymbol\sigma^{\rm tot} = \boldsymbol\sigma(\mathbf u)$ there. The face terms of the scheme (mean traction, penalty, free surface, absorbing wall) are those of the wave driver, unchanged.
- Volume integral of every element but $e_s$: $\mathbf m = 0$, unchanged.
- Volume integral of $e_s$: insert (T4.1) and use the definition of the delta with $g = \mathbf M(t) : \nabla\mathbf w$:

$$
\int_{e_s} \boldsymbol\sigma^{\rm tot} : \nabla\mathbf w\,dV = \int_{e_s} \boldsymbol\sigma(\mathbf u) : \nabla\mathbf w\,dV - \mathbf M(t) : \nabla\mathbf w(\mathbf x_s) \tag{T4.5}
$$

**T4.4 Result.** Move the last term of (T4.5) to the right side of (T4.4). The source adds one term to the right side of the weak form and changes nothing else:

$$
\boxed{\ell(\mathbf w; t) = \mathbf M(t) : \nabla\mathbf w(\mathbf x_s) = M_{ij}(t)\,\partial_j w_i(\mathbf x_s)} \tag{T4.6}
$$

- Unit: N m × 1/m × (unit of $\mathbf w$) = N × (unit of $\mathbf w$): a force paired with the test function, like the other terms.
- The semi-discrete system of the wave driver, (T2.1) there, $M\ddot U + C\dot U + KU = 0$, becomes

$$
M\,\ddot U + C\,\dot U + K\,U = F(t) \tag{T4.7}
$$

- $M$, $C$, $K$: mass, absorbing-wall and stiffness matrices of the wave driver. (In this equation $M$ without indices is the mass matrix; the moment tensor is always bold or carries indices.) $F(t)$: the load vector made from (T4.6), next section.

## T5. The load on the nodes

![The nodal forces of a point moment tensor](../figures/fig6_nodal_load.png)

**T5.1 Shape functions.** On the element $e_s$ each component of the displacement is $u_i(\mathbf x) = \sum_a U_{a,i}\,\psi_a(\mathbf x)$.

- $\psi_a$, $a = 1, \dots, n_p$: the nodal shape functions of degree $p$ of the element, $n_p = (p+1)(p+2)(p+3)/6$ of them; $\psi_a$ is one at node $a$ and zero at the other nodes. $U_{a,i}$: the unknown at node $a$, component $i$.

**T5.2 The load vector.** Take the test function $\mathbf w = \psi_a\,\hat{\mathbf e}_i$ (shape function $a$ in the direction $i$) in (T4.6): $\partial_j w_k = \delta_{ki}\,\partial_j\psi_a$, so $\ell = M_{kj}\,\delta_{ki}\,\partial_j\psi_a = M_{ij}\,\partial_j\psi_a$. The entry of $F(t)$ for node $a$, component $i$ is $s(t - t_0)\,b_{a,i}$ with

$$
\boxed{b_{a,i} = M_{ij}\,\partial_j\psi_a(\mathbf x_s), \qquad \mathbf b_a = \mathbf M\,\nabla\psi_a(\mathbf x_s)} \tag{T5.1}
$$

- Unit: N. $\mathbf b_a$ is the force on node $a$ at full moment. $\mathbf b$ is zero on every other element.
- The gradient is the physical one. With the reference tetrahedron (coordinates $\boldsymbol\xi$), the map $\mathbf x = \mathbf x_0 + \mathbf J\,\boldsymbol\xi$ of the straight-sided element ($\mathbf J$ its constant 3 by 3 Jacobian, $J_{kl} = \partial x_k/\partial\xi_l$) and the reference shape functions $\hat\psi_a(\boldsymbol\xi) = \psi_a(\mathbf x)$, the chain rule $\partial\hat\psi_a/\partial\xi_l = (\partial\psi_a/\partial x_k)\,J_{kl}$ gives

$$
\nabla\psi_a(\mathbf x_s) = \mathbf J^{-T}\,\hat\nabla\hat\psi_a(\boldsymbol\xi_s), \qquad \boldsymbol\xi_s = \mathbf J^{-1}(\mathbf x_s - \mathbf x_0) \tag{T5.2}
$$

- **Assumption S6:** straight-sided tetrahedra (constant $\mathbf J$), as everywhere in the wave driver.
- For $p = 1$ the gradients are constant on the element and the load does not depend on where in the element the source is. For $p \ge 2$ it does: the load vector changes when the source moves inside the element (the checks of T6 hold at every position).
- **No smoothing in space:** the delta is used as it is. It is not replaced by a Gaussian or spread over neighbouring elements. The polynomial test functions are smooth inside the element, so (T4.6) is exact for the discrete weak form; what the mesh cannot carry of the point load shows as short waves near the source, at frequencies above the resolved band.

**T5.3 A point on a face, an edge or a vertex.** The discrete displacement is discontinuous between elements, so the gradient at such a point has one value per element that contains it. The derivation of T4 does not cover this case (assumption S5). The load is defined as the mean over the $n_c$ elements that contain the point, each called a copy:

$$
\mathbf b_a^{(c)} = \frac{1}{n_c}\,\mathbf M\,\nabla\psi_a^{(c)}(\mathbf x_s), \qquad c = 1, \dots, n_c \tag{T5.3}
$$

- $\psi_a^{(c)}$: the shape functions of the element of copy $c$. $n_c = 1$ inside an element, 2 on a face between two elements, more on an edge or a vertex; it counts elements of the whole mesh, on all ranks of a parallel run.
- This is a definition, not a derived result. Its reasons: the total moment is kept (T6.3), the result does not depend on how the mesh is cut into ranks or on the order of the elements, and on a face it is the average of the two one-sided limits (the load of a source that approaches the face from one side, and from the other). Whether an element "contains" the point is decided with a tolerance; the implementation doc states it.
- **Assumption S7:** the source lies inside the mesh ($n_c \ge 1$) and not on the boundary of the body or on a material jump. On the boundary the mean over existing elements is still formed, but half of the source would lie outside the body; the source of a run is kept away from boundaries.

**T5.4 The same on a triangle (two dimensions, plane strain; not coded in this phase).** Every step of T4 and T5 uses only the definition of the delta, integration by parts and the chain rule, none of which depends on the dimension. With indices running over $1, 2$:

- The tensor is 2 by 2, $M_{ij}$ in N m per metre of thickness (N), and the delta is 1/m².
- (T4.6) and (T5.1) are unchanged: $b_{a,i} = M_{ij}\,\partial_j\psi_a(\mathbf x_s)$, now in N/m, with $n_p = (p+1)(p+2)/2$ shape functions.
- (T5.2) is unchanged with the 2 by 2 Jacobian of the straight-sided triangle.
- Copies (T5.3): $n_c = 2$ on an edge, more at a vertex.
- The checks of T6 hold as written (they use only (T6.1)).
- The figure at the top of this section is drawn on a triangle: it shows this two-dimensional form.

## T6. Two exact checks

Two properties of the shape functions, for every order $p \ge 1$ and every point $\mathbf x$ of the element:

$$
\sum_a \psi_a(\mathbf x) = 1, \qquad \sum_a x_{a,k}\,\psi_a(\mathbf x) = x_k \tag{T6.1}
$$

- $x_{a,k}$: coordinate $k$ of node $a$. (T6.1) says that the nodal interpolation reproduces the constant function 1 and the linear function $x_k$ exactly, which holds because both are polynomials of degree $\le p$.

**T6.1 Net force.** Sum (T5.1) over the nodes and use the first of (T6.1):

$$
\sum_a b_{a,i} = M_{ij}\,\partial_j\Big(\sum_a\psi_a\Big)(\mathbf x_s) = M_{ij}\,\partial_j(1) = 0 \tag{T6.2}
$$

**T6.2 First moment.** Multiply (T5.1) by the node coordinate, sum, and use the second of (T6.1):

$$
\sum_a x_{a,k}\,b_{a,i} = M_{ij}\,\partial_j\Big(\sum_a x_{a,k}\,\psi_a\Big)(\mathbf x_s) = M_{ij}\,\partial_j x_k = M_{ij}\,\delta_{jk} = M_{ik} \tag{T6.3}
$$

$$
\boxed{\sum_a \mathbf b_a = \mathbf 0, \qquad \sum_a \mathbf b_a\,\mathbf x_a^{T} = \mathbf M}
$$

- The nodal forces have no net force, and their first moment is the moment tensor exactly, on any element shape, at any order, wherever the point is in the element. Because $\mathbf M$ is symmetric, the net torque $\sum_a \mathbf x_a \times \mathbf b_a$ (the antisymmetric part of the first moment) is zero as well.
- With copies (T5.3): each copy satisfies (T6.2), and each copy gives $\mathbf M/n_c$ in (T6.3), so the sum over the copies gives $\mathbf M$.
- Why these are good tests: (T6.3) fails if the gradient is taken in reference coordinates, if the tensor is applied to the wrong index, if a sign is lost, or if the copies are not weighted by $1/n_c$. Neither needs a wave solution.
- In floating point the sums are zero or $\mathbf M$ up to rounding of size $\varepsilon\,|\mathbf M|/h$ for (T6.2) ($h$ the element size, $\varepsilon \approx 10^{-16}$) and $\varepsilon\,|\mathbf M|\,|\mathbf x_a|/h$ for (T6.3); the test of (T6.3) therefore takes the coordinates relative to the source point, which is allowed because of (T6.2): $\sum_a (x_{a,k} - x_{s,k})\,b_{a,i} = M_{ik} - x_{s,k}\cdot 0$.

## T7. The source in the time step

**T7.1 Several sources.** With $N_s$ point sources, source $k$ having the tensor $\mathbf M_k$, the point $\mathbf x_{s,k}$, the origin time $t_{0,k}$, the time function $s_k$ (T3.3) with its own corner frequency, and the load vector $\mathbf b_k$ of (T5.1) or (T5.3) (zero outside its elements), the load of (T4.7) is

$$
F(t) = \sum_{k=1}^{N_s} s_k(t - t_{0,k})\;\mathbf b_k \tag{T7.1}
$$

- The equations are linear, so the loads add (**assumption S8**: the sources do not interact).
- The $\mathbf b_k$ do not depend on time and are computed once.

**T7.2 The step.** The step of the wave driver (its T3.2 to T3.5) computes the new acceleration from the equation of motion at the new time. With (T4.7) in place of (T2.1), its equation (T3.5), $(M + \tfrac12\Delta t\,C)A^{n+1} = -KU^{n+1} - CV^\ast$, becomes

$$
\boxed{\left(M + \tfrac12\Delta t\,C\right) A^{n+1} = F(t_{n+1}) - K\,U^{n+1} - C\,V^\ast} \tag{T7.2}
$$

- $U^n$, $V^n$, $A^n$: displacement, velocity, acceleration vectors at $t_n = n\,\Delta t$; $V^\ast = V^n + \tfrac12\Delta t A^n$; $\Delta t$ the step. The derivation is that of T3.3 of the wave driver with $F(t_{n+1})$ carried along on the right side: $M A^{n+1} + C(V^\ast + \tfrac12\Delta t A^{n+1}) + K U^{n+1} = F(t_{n+1})$.
- The first acceleration, (T3.6) there, becomes $M A^0 = F(0) - K U^0 - C V^0$. The run starts at $t = 0$ (the first acceleration is formed with the time set to zero; the implementation doc says where). With $t_{0,k} \ge 0$, $F(0) = 0$ by (T3.3), so the first acceleration is that of a run without a source.
- The load is evaluated at the time of the new acceleration, $t_{n+1}$, exactly; no time integration of $s$ is involved, so the scheme keeps its second order as long as $s$ is smooth enough: (T3.3) has a continuous first derivative, and its second derivative jumps by $\omega_c^2$ at $\tau = 0$.
- Cost per step: one evaluation of (T3.3) per source and $3 n_p n_c$ additions per source.
- With the optional Kelvin-Voigt damping (T2.4 of the wave driver) the load is unchanged: the damping acts on the elastic stress only.

**T7.3 Step size.** The source does not change $M$, $C$ or $K$, so the stable step (T4.1 of the wave driver) is unchanged. Accuracy needs the time function resolved: $\Delta t \ll 1/\omega_c$. For the wave runs the stable step is far below that: the plan (rev7, deck sketch of section 5.9) expects $2 \times 10^{-4}$ s at order 2, and (T4.1) of the wave driver scales it by $C(5)\,2^2/(C(2)\,5^2) = 0.367 \times 4/(0.212 \times 25) = 0.277$ to about $5.5 \times 10^{-5}$ s at order 5 on the same mesh (estimate; the mesh of the wave run does not exist yet). $1/\omega_c \ge 0.1$ s for $f_c \le 1.6$ Hz, so the stable step is the smaller one by three orders of magnitude.

## T8. When one point is enough

A point is a good model of a rupture that is small against the shortest wave the mesh carries, $\lambda_{\min} = c_s/f_{\max}$ ($c_s$ the lowest shear speed near the source, $f_{\max}$ the highest resolved frequency). The rupture area $A$ (km²) grows with the magnitude (Hanks and Bakun 2002):

$$
A = 10^{\,M_w - 3.98}\quad (M_w \le 6.71), \qquad A = 10^{\,0.75\,(M_w - 3.07)}\quad \text{above} \tag{T8.1}
$$

- Worked numbers: $M_w = 5$: $A = 10^{1.02} = 10.5$ km², size $\sqrt A = 3.2$ km. $M_w = 6$: $10^{2.02} = 105$ km², $10$ km.
- Rule of thumb, not a derived bound: one point is adequate while $\sqrt A < \lambda_{\min}/2$. At $f_{\max} = 0.5$ Hz and $c_s = 3.5$ km/s, $\lambda_{\min}/2 = 3.5$ km, which is $A = 12.25$ km², $M_w = 3.98 + \log_{10} 12.25 = 5.07$. At 1 Hz: $1.75$ km, $A = 3.06$ km², $M_w = 4.47$.
- Above the limit a rupture is a sum of points (T7.1) on the fault plane with delayed origin times; that is not part of this phase.

## References

- Aki, K. and Richards, P. G., *Quantitative Seismology*, 2nd ed., University Science Books, 2002: sections 3.2 to 3.4 (moment tensor, stress glut), section 4.2 and box 4.4 (strike, dip, rake and the components).
- Backus, G. and Mulcahy, M., "Moment tensors and other phenomenological descriptions of seismic sources I", *Geophys. J. R. Astr. Soc.* 46, 1976.
- Brune, J. N., "Tectonic stress and the spectra of seismic shear waves from earthquakes", *J. Geophys. Res.* 75, 1970 (and correction, 76, 1971).
- Hanks, T. C. and Kanamori, H., "A moment magnitude scale", *J. Geophys. Res.* 84, 1979.
- IASPEI, "Summary of Magnitude Working Group recommendations on standard procedures for determining earthquake magnitudes from digital data", 2005 (updated 2013): the constant 9.1 of the moment magnitude.
- Hanks, T. C. and Bakun, W. H., "A bilinear source-scaling model for M-log A observations of continental earthquakes", *Bull. Seism. Soc. Am.* 92, 2002.
- Wave plan rev7, `/mnt/project-files/cvmsi-wave-propagation/wave-source-plan-rev7.pdf`, sections 2.1 to 2.9 and phase W2.
