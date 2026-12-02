---
title: "C1 inputs (event, source, receivers): theory"
feature: coulomb-stress
kind: theory
branch: coulomb-stress
doc_revision: 1
updated: 2026-12-02
---

# C1 inputs (event, source, receivers): theory

Part of the [Coulomb stress feature](../README.md). How it is coded: [implementation doc](../implementation/c1-inputs.md). Decisions: [decisions.md](../decisions.md).

**What this explains:** the Coulomb stress change on a receiver fault needs three geometric inputs, in one Cartesian frame: the source patches with their slip vectors, the receiver patches with their normals and slip directions, and a check that the dislocation kernel moves the side we think it moves. This doc derives each one from what the input files list: strike, dip, rake, depth, slip or moment, and fault traces. Every symbol is defined where it first appears, and equations used again later are repeated there. The stress computation itself (plan eqs. 5 to 7 for traction and ΔCFS, eqs. 13 and 14 for strain and stress) is part C2 and is not covered here.

**Contents:** T1 frame and fault vectors · T2 source from a finite-fault model · T3 source from a moment tensor only · T4 receiver patches · T5 datum · T6 slip sign of the kernel

## T1. Frame and fault vectors

![Fault frame: strike a, down dip d, normal n, slip s; rectangle split into T1 and T2](../figures/fig2_fault_frame.png)

**T1.1 Frame.** All positions are in UTM zone 11N on WGS84, in metres: $x$ east, $y$ north, $z$ up, with $z = 0$ at sea level. A depth $h$ (km, positive down) is $z = -1000\,h$. Longitude and latitude go to $(x, y)$ through the transverse Mercator projection. It uses the Krüger series to fourth order in the third flattening (Karney 2011), which is accurate to below a millimetre inside the zone.

**T1.2 Angles.** These follow the Aki–Richards convention:

- strike $\phi$: clockwise from north, with the fault dipping to the right when you look along strike;
- dip $\delta \in [0°, 90°]$: angle below horizontal;
- rake $\lambda$: angle in the fault plane, measured from the strike direction, of the slip of the hanging wall relative to the footwall. $\lambda = 0°$ is left-lateral, $90°$ reverse, $180°$ right-lateral and $-90°$ normal.

**T1.3 Strike and down-dip vectors.** The horizontal unit vector at azimuth $\phi$ is $(\sin\phi, \cos\phi, 0)$. Turning it by $90°$ clockwise gives the horizontal dip direction $(\cos\phi, -\sin\phi, 0)$. Tilting that down by $\delta$ gives the down-dip vector:

$$
a = (\sin\phi,\ \cos\phi,\ 0), \qquad d = (\cos\phi\cos\delta,\ -\sin\phi\cos\delta,\ -\sin\delta). \tag{T1.1}
$$

**T1.4 Normal.** Define $n = d \times a$. Expanding the cross product with (T1.1):

- $n_x = d_y a_z - d_z a_y = 0 + \sin\delta\cos\phi$;
- $n_y = d_z a_x - d_x a_z = -\sin\delta\sin\phi$;
- $n_z = d_x a_y - d_y a_x = \cos\phi\cos\delta\cos\phi + \sin\phi\cos\delta\sin\phi = \cos\delta$.

$$
n = (\cos\phi\sin\delta,\ -\sin\phi\sin\delta,\ \cos\delta). \tag{T1.2}
$$

Here $n_z = \cos\delta \ge 0$, and the horizontal part of $n$ points in the dip direction. So $n$ points from the footwall into the hanging wall, the block that lies above the dipping plane.

**T1.5 Slip direction.** The rake is measured from $a$ toward up-dip, and up-dip is $-d$. So:

$$
\boxed{s = \cos\lambda\, a - \sin\lambda\, d} \tag{T1.3}
$$

Check: $\lambda = 90°$ gives $s = -d$, so the hanging wall moves up-dip, which is reverse slip. $\lambda = 0$ gives $s = a$: the hanging wall moves along strike. Seen from the hanging wall, with the footwall on the far side, that is left-lateral.

**T1.6 Inverse.** Given a unit normal $n$ that points into the hanging wall, (T1.2) gives $n_z = \cos\delta$ and $n_x / (-n_y) = \cos\phi / \sin\phi$:

$$
\boxed{\delta = \arccos n_z, \qquad \phi = \operatorname{atan2}(-n_y,\ n_x)} \tag{T1.4}
$$

This needs $\sin\delta > 0$. For a horizontal plane the strike is undefined. T4.2 says how receiver normals are oriented before (T1.4) is applied.

## T2. Source from a finite-fault model

**T2.1 Subfault rectangle.** A finite-fault model (FFM) lists subfaults: a point (longitude, latitude, depth), strike $\phi$, dip $\delta$, rake $\lambda$, slip $D$, and the patch size $\Delta x$ along strike and $\Delta z$ down dip. With $a, d$ from (T1.1),

$$
a = (\sin\phi,\ \cos\phi,\ 0), \qquad d = (\cos\phi\cos\delta,\ -\sin\phi\cos\delta,\ -\sin\delta), \tag{T1.1}
$$

and $c_0$ the top centre of the patch, the corners are:

$$
P_1 = c_0 - \tfrac{\Delta x}{2} a,\quad P_2 = c_0 + \tfrac{\Delta x}{2} a,\quad P_3 = P_2 + \Delta z\, d,\quad P_4 = P_1 + \Delta z\, d. \tag{T2.1}
$$

**T2.2 Which point is listed.** Files differ: the listed point is either the top centre or the patch centre. If it is the centre $c$, then $c_0 = c - \tfrac{\Delta z}{2} d$. The vertical height of a patch is $\Delta z \sin\delta$. So, for each segment, the shallowest listed depth $h_{\min}$ is compared with the segment's top depth $h_{\text{top}}$:

- top centres: $h_{\min} = h_{\text{top}}$;
- centres: $h_{\min} = h_{\text{top}} + \tfrac{1}{2}\Delta z \sin\delta$.

Each match is accepted within a quarter of the patch height. If neither matches, the reader stops and asks for the reference point; it does not guess.

**T2.3 Triangles.** The kernel works on triangles. Each rectangle is split along the diagonal $P_1 P_3$:

$$
T_1 = (P_1, P_2, P_3), \qquad T_2 = (P_1, P_3, P_4). \tag{T2.2}
$$

Both triangles keep the vertex order $P_1 \to P_2 \to P_3$, so their normals point the same way.

**T2.4 Slip vector.** With $s$ from (T1.3),

$$
s = \cos\lambda\, a - \sin\lambda\, d, \tag{T1.3}
$$

the displacement of the hanging wall relative to the footwall on patch $k$ is:

$$
\boxed{\Delta u_k = D_k\, s_k} \tag{T2.3}
$$

**T2.5 Moment.** For patch $k$ with area $A_k = \Delta x\,\Delta z$ and rigidity $\mu_k$, the moment is $\mu_k A_k D_k$, and the total is:

$$
M_0 = \sum_k \mu_k A_k D_k. \tag{T2.4}
$$

Two different checks follow from (T2.4).

- **Listed moments (USGS `.param`).** When the file lists each patch's moment $m_k$, the implied rigidity is $\mu_k = m_k / (A_k D_k)$, and (T2.4) returns $\sum m_k$ exactly. So the moment sum alone cannot detect a unit error in the slip or the area. The check that can is that every implied $\mu_k$ is physical: $10 \le \mu_k \le 80$ GPa. Slip read in metres instead of centimetres, for example, moves it by a factor of 100.
- **Layered model (SRCMOD `.fsp`).** The file gives a velocity–density table. Each patch takes $\mu_k = \rho V_s^2$ of the layer that holds its centre, and (T2.4) must come within 5 % of the moment stated in the header.

## T3. Source from a moment tensor only

When an event has no FFM, the fault plane and the slip distribution are unknown. Only the moment tensor's two nodal planes and its scalar moment are available.

**T3.1 Magnitude and moment.** Hanks and Kanamori, with $M_0$ in N m:

$$
M_0 = 10^{1.5 M_w + 9.1}, \qquad M_w = \frac{\log_{10} M_0 - 9.1}{1.5}. \tag{T3.1}
$$

Each solution's own $M_0$ is used. If a solution lists none, its $M_w$ is used, and failing that, the event magnitude.

**T3.2 Rupture size.** Wells and Coppersmith (1994) give regressions over all slip types for the rupture area $R_A$ (km²) and the down-dip width $R_W$ (km). The rectangle's width is $W = R_W$ and its length is $L = R_A / R_W$:

$$
\log_{10} R_A = -3.49 + 0.91 M_w, \qquad \log_{10} R_W = -1.01 + 0.32 M_w, \qquad L = R_A / R_W. \tag{T3.2}
$$

At $M_w = 5.0$ this gives $R_A = 10^{1.06} = 11.48$ km², $W = 10^{0.59} = 3.89$ km and $L = 2.95$ km (recomputed in the C1b r3 review).

**T3.3 Uniform slip.** One rectangle, $L \times W$, with uniform slip $D$ and an assumed rigidity $\mu$ (30 GPa). From (T2.4) with a single patch:

$$
\boxed{D = \frac{M_0}{\mu L W}} \tag{T3.3}
$$

**T3.4 Placement.** The rectangle is centred on the hypocentre $c$. Its top centre is $c_0 = c - \tfrac{W}{2} d$. If $c_{0,z} > 0$, so the top would be above ground, the rectangle is moved down dip by $-t$, with $t = c_{0,z} / d_z < 0$ (note $d_z < 0$). The new top centre is $c_0 - t\,d$, which has $z = 0$. Its size, and therefore its moment, is unchanged. The corners then follow (T2.1) with $\Delta x = L$, $\Delta z = W$.

**T3.5 Ensemble.** Each solution has two nodal planes, and the data cannot say which one slipped. Each plane of each solution therefore becomes one source. The receiver selection (T4.4) uses the union of all of them. How the members are combined in the stress result is decision D-09.

## T4. Receiver patches

**T4.1 Patch geometry.** Each triangle $(V_1, V_2, V_3)$ of a fault surface becomes one receiver patch. Its centroid is $x_r = (V_1 + V_2 + V_3)/3$. Let $c = (V_2 - V_1) \times (V_3 - V_1)$. Then the area is $A = \tfrac12 \lVert c \rVert$, and a unit normal is $\hat n = c / (2A)$. The sign of $\hat n$ depends on the vertex order in the file, which is arbitrary.

**T4.2 Orientation.** $\hat n$ is flipped so that it points into the hanging wall, which (T1.4) requires. If $\lVert \hat n_h \rVert \ge 0.1$, where $\hat n_h$ is its horizontal part, the rule is $\hat n \cdot (\sin\beta, \cos\beta, 0) > 0$, with $\beta$ the dip direction of the matched section (T4.3). Otherwise the patch is within about $6°$ of horizontal, or it has no section, and the rule is $\hat n_z > 0$. Strike and dip then come from the inverse (T1.4):

$$
\delta = \arccos n_z, \qquad \phi = \operatorname{atan2}(-n_y,\ n_x). \tag{T1.4}
$$

**T4.3 Rake from the nearest section.** A fault surface does not carry a rake. Each patch takes the rake $\lambda$, dip direction $\beta$ and long-term slip rate of the nearest fault section. A section is a trace polyline $p_0, p_1, \dots$, swept down dip:

![Rake match by 3-D distance to the swept section surface](../figures/fig3_receiver_match.png)

- For trace piece $j$, of length $\ell_j = \lVert p_{j+1} - p_j \rVert$ and direction $e = (p_{j+1} - p_j)/\ell_j$, the section's down-dip vector is $d_s = (\sin\beta\cos\delta_s,\ \cos\beta\cos\delta_s,\ -\sin\delta_s)$. Its part orthogonal to the piece is $d_2 = \bigl(d_s - (d_s\cdot e)e\bigr) / \lVert\cdot\rVert$.
- The nearest point of that strip to a centroid $x$ is $q = p_j + u\,e + v\,d_2$, with $u = \operatorname{clip}((x - p_j)\cdot e,\ 0,\ \ell_j)$ and $v = \max((x - p_j)\cdot d_2,\ 0)$. The distance is $\lVert x - q \rVert$, minimised over pieces and sections.
- There is no lower limit on $v$. Surfaces can reach deeper than the section's lower depth, and they must still match.
- If the minimum is above 5 km, the rake is left undefined and the patch is flagged; it is never filled in.

Distance in 3-D is used, not distance from the trace in map view, because the down-dip part of a dipping surface lies far from its trace in map view. Measured from the trace in map view, a centroid at depth $h$ on a surface dipping at $\delta$ lies about $h/\tan\delta$ from its trace: 17 km at $h = 10$ km and $\delta = 30°$, far beyond the 5 km tolerance, so the deep triangles of dipping faults would go unmatched. This is reasoning, used from the first C1 code; it was not a measurement on the CFM files (D-04).

The slip direction is then (T1.3) with the patch's own $\phi, \delta$ and the matched $\lambda$:

$$
s = \cos\lambda\, a - \sin\lambda\, d. \tag{T1.3}
$$

**T4.4 Selection.** A receiver is kept when its centroid lies within $R$ of any source corner or centroid. The approved rule is $R = 100$ km (D-01); the Manhattan Beach C1 run used $R = 50$ km, a thread choice that is open (D-10). It must also sit on a section that slips at least 1 mm/yr. These are coarse rules for picking which faults to evaluate. They are not part of the stress calculation.

## T5. Datum

CFM 7.0 gives its vertices in UTM zone 11N on the NAD27 datum (EPSG:26711). The plan frame (T1.1) is on WGS84. In southern California the two differ by about 200 m horizontally; 212.5 m was measured near Ridgecrest. That is not negligible next to the sizes of patches and sources (T3.2 gives about 3 km at $M_w$ 5).

- The conversion is NAD27 → WGS84, applied to $(x, y)$ only. Depth is not changed.
- The transformation is the one PROJ ranks first for the area that holds the data. Without that area, the first-ranked operation can belong to another region; it was a Canadian one, 8.7 m off (C1b review M1, `/mnt/project-files/reviews/coulomb-c1b-sections-xml-datum-review-2026-11-29.md`).
- Where the NADCON grid is installed, PROJ uses it. Without it, PROJ uses "NAD27 to WGS 84 (6)", with a stated accuracy of 7 m. Every output records which one was used.

## T6. Slip sign of the kernel

**T6.1 What must hold.** For a dislocation with slip $\Delta u$, the displacement jumps by $\Delta u$ across the patch, from footwall to hanging wall. Take a patch centroid $c$, the normal $n$ into the hanging wall (T1.2), and a step $\varepsilon$ that is small next to the patch. Then:

$$
u(c + \varepsilon n) - u(c - \varepsilon n) \to \Delta u = D\, s \quad (\varepsilon \to 0). \tag{T6.1}
$$

Projecting on $s$ and dividing by $D$:

$$
\boxed{r = \frac{\bigl(u(c+\varepsilon n) - u(c-\varepsilon n)\bigr)\cdot s}{D} \approx 1} \tag{T6.2}
$$

If the kernel moved the other side, $r \approx -1$.

**T6.2 Kernel frame.** The triangular dislocation kernel (Nikkhoo and Walter 2015, as coded in cutde) takes slip as three components in its own frame for each triangle:

- $n' = \widehat{(V_2 - V_1)\times(V_3 - V_1)}$;
- $t'_s = \widehat{e_z \times n'}$, or $(0,\ n'_z,\ 0)$ when $n'$ is vertical;
- $t'_d = n' \times t'_s$.

The components are $\sigma\,(\Delta u\cdot t'_s,\ \Delta u\cdot t'_d,\ \Delta u\cdot n')$. Which side the kernel moves is the sign $\sigma = \pm 1$, and it is not assumed. It is measured with (T6.2): with $\sigma = -1$, $|r - 1| < 0.02$ on vertical, dipping, oblique and horizontal synthetic sources and $\sigma = +1$ fails (unit test `test_jump_test_measures_cutde_sign`); on the real sources of the C1 Mac run (11-29, `a7b91696`) $r$ = 0.9991 to 0.9994 (Ridgecrest) and 0.9991 to 0.9993 (Manhattan Beach), recorded in `/mnt/project-files/coulomb-stress/c1-review/c1-mac-gates-2026-11-29.md`. The observation point is the centroid of $T_1$, not the rectangle centre. The rectangle centre lies on the edge $P_1 P_3$ shared by $T_1$ and $T_2$, where the kernel is singular.

## References

- Aki, K., and P. G. Richards (2002), *Quantitative Seismology*, 2nd ed., Box 4.4 (strike, dip, rake).
- Hanks, T. C., and H. Kanamori (1979), A moment magnitude scale, *JGR* 84, 2348–2350.
- Karney, C. F. F. (2011), Transverse Mercator with an accuracy of a few nanometers, *J. Geodesy* 85, 475–485.
- Nikkhoo, M., and T. R. Walter (2015), Triangular dislocation: an analytical, artefact-free solution, *GJI* 201, 1119–1141.
- Wells, D. L., and K. J. Coppersmith (1994), New empirical relationships among magnitude, rupture length, rupture width, rupture area, and surface displacement, *BSSA* 84, 974–1002.
- SCEC Community Fault Model 7.0 (2024 release README: UTM 11N, NAD27).
- Plan: Coulomb stress plan rev4, `/mnt/project-files/coulomb-stress/coulomb-stress-plan-rev4.pdf`, eqs. 1–4 and 8–11 (eqs. 5–7 and 12–14 belong to part C2).
