# Is there a limiting drive for superflow past a hard corner?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions. Research note for review, 28 December 2026.

## Abstract

We isolate a stationary problem motivated by vortex nucleation at the $270^\circ$ fluid corner of a rectangular obstacle. In a sector of radius $R$ impose an outer phase with ideal speed $a r^{-1/3}$ and follow the zero-current state while it stays vortex-free and strictly stable for the energy. Does the first threshold $a_c(R)$ have a finite nonzero limit in healing-length units?

Our bounds for review are
$$
 c\le a_c(R)\le C R^{1/3}\qquad (R\ge R_0).
$$
The lower bound uses a cubic phase correction and a current compatible with the depleted wall layers. The upper bound uses zeros generated near a rapidly driven outer arc. It does not locate the actual instability. We also show that at each fixed large radius the phase speed is already unbounded at the apex for sufficiently weak positive drives on this stable branch. A pointwise maximum speed is therefore problematic even before the first instability.

## 1. A stationary corner question

Set $\nu=2/3$. Let $W$ be the sector $0<\theta<3\pi/2$, $0<r<\infty$ and $W_R=W\cap\{r<R\}$. The straight rays are hard Dirichlet walls. Use the Gross–Pitaevskii energy at chemical potential one,
$$
 E_R(u)=\frac12\int_{W_R}\big(|\nabla u|^2+(1-|u|^2)^2\big),\qquad
 -\Delta u=2(1-|u|^2)u .
 \tag{1}
$$
This is the stationary equation after removing the temporal factor $e^{-it}$ in the units of Frisch, Josserand and Rica [1, Eq. (6)]. The order parameter is complex. The density is $|u|^2$ and the velocity off its zeros is $\nabla\arg u$.

Let $U$ be the pointwise increasing exhaustion limit of positive real solutions of (1) on $W_L$ with zero trace on the whole boundary, starting at sufficiently large $L$. At drive $a\ge0$, keep the wall values zero and prescribe on the circular arc
$$
 u=U\exp(i a F),\qquad
 F(r,\theta)=r^\nu\cos(\nu\theta)/\nu.
 \tag{2}
$$
This uses the resting profile at the arc so no artificial zero-density layer is imposed there. $F$ is harmonic with zero normal derivative on both walls and $|\nabla F|=r^{-1/3}$. No profile at infinity needs to be postulated for nonzero drive.

Call a stationary solution admissible if

* the quotient $u/U$ extends continuously and without zeros to $\overline W_R$, including the apex;
* the real Hessian with fixed trace is strictly positive, meaning its lowest Dirichlet eigenvalue is positive. Its form on complex $v\in H^1_0(W_R)$ is
$$
 Q_u(v)=\int_{W_R} |\nabla v|^2+
     2(|u|^2-1)|v|^2+4(\Re(\overline u v))^2 .
 \tag{3}
$$

The quotient convention monitors loss of the leading wall or corner coefficient as well as interior vortex formation. Define $a_c(R)$ as the supremum of $A$ admitting a continuous path $a\mapsto u_a$ in $H^1(W_R)$, $0\le a\le A$, of admissible weak solutions of (1)–(2) with $u_0=U|_{W_R}$. The fixed-trace Hessian tests **all** perturbations, not just symmetric ones. By the implicit function theorem these paths agree where both exist. We ask whether
$$
                    \lim_{R\to\infty} a_c(R)\in(0,\infty)
 \tag{4}
$$
exists and, if so, what fixes it.

This is our formulation, distinct from defining a threshold by observing a vortex during a finite-time ramp. The radius is in healing lengths; the coefficient $a$ is not the speed at $R$. In the small-upstream-speed transonic rule of [1, Eq. (15)], a putative cutoff $\alpha$ would correspond to $a\alpha^{-1/3}=\sqrt{2/3}$. This is a way to compare conventions, not a theorem identifying two experiments or two thresholds.

### Results for review

We prove a positive radius-independent lower bound (Sections 2–6), unbounded speed at weak drive for fixed $R$ (Section 7), and an upper bound of order $R^{1/3}$ (Section 8). These estimates leave open whether increasing the radius produces a finite limiting threshold. In particular the upper bound rules out arbitrarily large **arc speeds** but not arbitrarily large corner coefficients.

## 2. The resting profile

We record the needed estimates with their proofs. Use $d$ for distance to the boundary rays, including their common endpoint. Constants in spatial estimates below can be chosen for all large $R$.

For large truncations the first Dirichlet eigenvalue is below 2 by scaling. Minimizing the energy at zero trace gives a positive real solution by truncation, the first eigenfunction test and the maximum principle, and it is bounded by one. Positive solutions are ordered by domain inclusion. One useful comparison proof for a nonnegative subsolution $u$ and positive supersolution $v$ with ordered boundary values is to use $w=(u-v)_+$. On $\{w>0\}$,
$$
 -\Delta w\le 2(1-v^2)w-2u(u+v)w.
$$
But the quadratic form of $-\Delta-2(1-v^2)$ is nonnegative on zero-trace functions, by testing with a compactly supported square divided by $v$ and using density. Thus $w=0$. This proves uniqueness too. Monotone exhaustion and local regularity give $U$, with $0<U<1$ inside. The same comparisons allow exhaustion by other nested bounded subdomains.

### Three spatial regions

In the bulk
$$
 1-U\le C e^{-c d}.
 \tag{5}
$$
Indeed comparison with the positive solution on a fixed large ball centered at each point of sufficient clearance gives $U\ge c_1>0$ there. Then $\Delta(1-U)=2U(1+U)(1-U)$ has coefficient bounded below. In an axis-aligned square of half side $d/4$ centered at the point of large clearance, bound $1-U$ above by the sum of two hyperbolic cosines in the centered coordinates divided by $\cosh(\sqrt{c_2}d/4)$, where $c_2$ is a positive lower bound for the coefficient. This proves (5).

Along either ray use coordinates $(s,y)$ measuring distance along the ray and inward normal distance, for $s\ge1$. With $q(y)=\tanh y$,
$$
 q(y)\le U(s,y)\le q(y)+C e^{-(s-1)}q(y).
 \tag{6}
$$
Each full inward half-plane is contained in $W$. Its zero-trace positive exhaustion solution is invariant under translations along the line (compare translated exhaustions by inclusion), tends to one by (5) on the half-plane, and equals $q$ by the one-dimensional ODE. This proves the lower estimate. For the other direction set $\zeta=q+yq'$. Direct differentiation gives
$$
 q\le\zeta\le2q,\qquad
 (-\partial_y^2+6q^2-2)\zeta=4q .
$$
Thus $q+C(e^{1-s}+e^{s-L})\zeta$ is a supersolution on $1<s<L,\ y>0$. The quadratic and higher Taylor terms of the cubic nonlinearity in the operator $-\Delta+2(u^3-u)$ are nonnegative here. Choose $C$ uniformly large at the vertical ends using boundedness and the uniform wall derivative bound away from the apex by odd reflection. At sufficiently large $y$ for fixed $L$ the supersolution exceeds one. Use the bounded-domain comparison and let $L$ increase.

Near the apex make the conformal change $w=X+iY=(x_1+i x_2)^\nu$, choosing the argument in the sector. The upper half-disk equation is
$$
             -\Delta_w u=\tfrac92 |w|(1-|u|^2)u .
 \tag{7}
$$
This follows since the inverse Jacobian factor is $(9/4)|w|$. Odd reflection in $Y$ gives local $C^{2,\alpha}$ estimates for $0<\alpha<1$ by elliptic regularity. One may remove the origin in the weak equation by a two-dimensional logarithmic cutoff and finite Dirichlet integral. For $U$ the needed local integrals are bounded on exhaustion by the cutoff energy estimate, testing the resting equation with a cutoff squared times the solution. By the Hopf lemma, $U/Y$ in these coordinates extends positively to the line and is bounded above and below on a smaller half-disk.

### A uniform amplitude estimate

For a real test $p$ vanishing on the arc define
$$
 \|p\|_M^2=\int U^2|\nabla p|^2+U^4 p^2,\qquad
 \|\chi\|_P^2=\int U^2|\nabla\chi|^2.
$$
Integrals without a domain are over $W_R$. We will use
$$
                  \|Up\|_{H^1}\le C\|p\|_M .
 \tag{8}
$$
The ground-state identity is
$$
 \int|\nabla(Up)|^2=\int U^2|\nabla p|^2+2(1-U^2)(Up)^2.
 \tag{9}
$$
It follows by integration by parts in (1), initially on compact interior tests and also for bounded quotients of finite weighted energy with zero arc trace, by testing with $Up^2$. For $v=Up$ of zero trace,
$$
 \int_{\{d<\delta\}}|v|^2\le C\delta^2\int|\nabla v|^2 .
$$
Indeed extend $v$ by zero past the arc. In perpendicular strips based on the rays integrate from the ray; in the disk at the endpoint integrate in angle using the zero trace on the rays. Outside this set $U$ is bounded below by a positive constant depending on $\delta$ by (5)–(7) and interior positivity. Absorb the small strip term into (9) for fixed small $\delta$ to prove (8). For the phase we also have, for fixed $R$,
$$
                   \|U\chi\|_{H^1}\le C_R\|\chi\|_P .
 \tag{10}
$$
Indeed $-\Delta-2(1-U^2)$ on $H^1_0(W_R)$ is nonnegative by (9) and density. Equality implies the ratio to $U$ is constant on each compact interior set by local lower semicontinuity and approximation. That constant is zero by the outer trace. Dirichlet compactness gives a positive first eigenvalue. In particular the resting state has positive Hessian in both real and imaginary directions.

## 3. A reference flow with a small residual

Write the physical field as $u=U m e^{i\phi}$ with $m>0$. Use a real phase lift with $\phi=a F$ on the arc. In this simply connected domain a continuous nonzero quotient allows the lift. Fix $m=1$ on the arc. The energy difference from rest, by the resting equation, is
$$
 \mathcal J(m,\phi)=\frac12\int
 U^2\big(|\nabla m|^2+m^2|\nabla\phi|^2\big)
 +U^4(m^2-1)^2 .
 \tag{11}
$$
For this identity one tests against $U(m^2-1)$; hence no outer boundary term. Its first variation against real $(p,\chi)$ vanishing on the arc is
$$
 \begin{aligned}
 \mathcal J'(p,\chi)=\int &U^2\nabla m\cdot\nabla p+
 2 U^4(m^2-1)m p+ U^2 m p|\nabla\phi|^2\\
 &+U^2 m^2\nabla\phi\cdot\nabla\chi .
 \end{aligned}
 \tag{12}
$$
The field variations for such tests are $U e^{i\phi}(p+i m\chi)$. Below we use (12) for bounded tests of finite weighted energy giving zero-trace variations. For actual solutions near rest these properties also follow from the regularity explained in Section 5.

### The far-field correction

With $p_0=r^{-2/3}$ set
$$
 G=\frac{\cos(\nu\theta)}{2\nu},\qquad
 v_1=\nabla F,\qquad
 v_3=\nabla G-\tfrac12 p_0\nabla F
        =-\frac{\cos(\nu\theta)}{2r} e_r .
 \tag{13}
$$
Both $v_j$ are divergence free off the origin and tangent to the walls. The role of $G$ is to remove a borderline nonintegrable current error: $r^{-1}$ is not in $L^2$ at infinity in two dimensions. The respective stream functions, with $\nabla^\perp=(\partial_{x_2},-\partial_{x_1})$, are
$$
 S_1=r^\nu\sin(\nu\theta)/\nu,\qquad
 S_3=-\sin(\nu\theta)/(2\nu).
$$

Take a fixed smooth radial cutoff $\xi$ zero below radius 2 and one above 4, between zero and one. Put
$$
 \begin{aligned}
 m_0^2 &= 1-\tfrac12 a^2\,\xi p_0\,\lambda_R,\\
 \phi_0&=a\xi F+a^3\xi\eta_R G .
 \end{aligned}
 \tag{14}
$$
Here $\lambda_R$ equals one up to $R-1$ and zero at $R$ with bounded derivative, and $\eta_R$ equals one up to $R/2$, zero at $R$, with derivative $O(1/R)$. Both take values in $[0,1]$. Use the positive square root. In particular $\|\nabla\phi_0\|_\infty\le C a$ for $a\le1$. All constants hereafter apply to large $R$.

**Residual bound.** At (14),
$$
 |\mathcal J'_{m_0,\phi_0}(p,\chi)|
       \le C (a^2\|p\|_M+a\|\chi\|_P).
 \tag{15}
$$
For the amplitude, $\|U\nabla m_0\|_2\le C a^2$: the radial derivative is $O(a^2 r^{-5/3})$ in the far field, except for a term $O(a^2 R^{-2/3})$ on a strip of area $O(R)$. Also
$$
 \left\|U\left(2U^2(m_0^2-1)+|\nabla\phi_0|^2\right)\right\|_2\le C a^2.
$$
Outside a fixed ball the terms are bounded by constants times
$$
 a^2 (1-U^2) r^{-2/3}
 +a^2 R^{-2/3}{\bf1}_{r>R-1}
 +a^4 r^{-4/3}.
$$
The first is square integrable uniformly by (5): in the wall strips integrate the exponential in normal distance and $r^{-4/3}$ along the walls. Apply (8) for the amplitude test.

### Repairing the two wall currents

With $j=1,3$, we construct divergence-free vectors $J_j$ tangent to the rays such that
$$
 \|(U^2 \xi v_j-J_j)/U\|_2\le C .
 \tag{16}
$$
On a narrow cone along each ray take parallel and inward normal coordinates $(s,y)$ as in (6). Fix an angular cutoff $\chi_0(y/s)$ supported on $0\le y/s<1/3$ and equal to one through $1/6$. Replace $S_j$ by
$$
 \widetilde S_j=\xi(r)\left[
 S_j-\sum_{\rm rays}
  \chi_0(y/s)\,\partial_y S_j(s,0)\,\tanh y\right],
 \qquad J_j=\nabla^\perp\widetilde S_j ,
 \tag{17}
$$
where each correction is used only on its own cone. The derivative here is the inward derivative in the coordinates for that cone. Both the value and first derivatives of the corrected stream function vanish on the rays: $S_j$ has trace zero and $(\tanh)'(0)=1$. This ensures local integrability after division by $U$; the compact transition poses no problem.

To check the far region write $\sigma=\nu$ or $0$ for the homogeneity of $S_j$. On $0\le y/s\le1/6$ with $\xi=1$ compare the gradients of (17) and $U^2\nabla S_j$ before rotation. For the normal component the error is
$$
 (1-U^2-q')\,\partial_y S_j(s,0)
 +(1-U^2)\big(\partial_y S_j(s,y)-\partial_y S_j(s,0)\big).
$$
For the tangential component it is
$$
 (1-U^2)\partial_s S_j(s,y)
             -q\,\partial_s\partial_y S_j(s,0).
$$
Use $q'=1-q^2$, (6), and $|\partial_s S_j(s,y)|\le C y s^{\sigma-2}$ since the trace vanishes. After division by $U\ge q$, the errors are bounded by
$$
 C\left(e^{-c s}s^{\sigma-1}
    + (1+y)e^{-c y}s^{\sigma-2}
    +s^{\sigma-2}\right).
$$
The same bound with an adjusted constant works in the angular transition: there $y\asymp s$, $1-U^2$ is exponentially small, and differentiating the angular cutoff costs $O(1/s)$. The last term is square integrable even with available transverse width of order $s$, since $\sigma<1$. Elsewhere (5) suffices. This proves (16).

We have
$$
 \|(U^2 m_0^2\nabla\phi_0-a J_1-a^3 J_3)/U\|_2\le C a .
$$
Indeed in the far field the terms of orders one and three in $a$ in $m_0^2\nabla\phi_0$ are exactly $v_1,v_3$ except for cutoff errors. The remaining product is $O(a^5 r^{-5/3})$. Cutting off the cubic phase adds $O(a^3/R)$ on area $O(R^2)$, and the density cutoff adds $O(a^3/R)$ on the outer strip. These all satisfy the bound, as do the terms in the fixed inner region. The fields $J_j$ integrate to zero against $\nabla\chi$ by the divergence theorem since $\chi=0$ at the arc. For bounded tests with only weighted gradient control this also follows by cutting off near the walls: the wall-normal component of $J_j$ vanishes there, and the shrinking-strip error tends to zero for fixed $R$. This completes (15).

## 4. Energy control in a tube

Suppose a stationary solution satisfies $|m-1|\le1/10$. In this and subsequent estimates $a$ is sufficiently small, uniformly in $R$. Write $p=m-m_0$, $\chi=\phi-\phi_0$, choosing the phase lift by (2). Subtract first variations and test the difference with $(p,\chi)$.

The amplitude and potential terms control $c\|p\|_M^2$ because the derivative of $2(m^2-1)m$ is $6m^2-2>0$ throughout the tube. In the phase terms put $X=\nabla\phi_0$, $Y=\nabla\chi$. The difference of the integrands after factoring out $U^2$ is exactly
$$
 p^2 |X|^2+(3m+m_0)p X\cdot Y + m(2m-m_0)|Y|^2 .
$$

Since $m(2m-m_0)$ is bounded below by a positive constant and $X=O(a)$, the mixed term is absorbed by (8). Apply (15) to the remaining reference variation. This proves
$$
                  \|p\|_M+\|\chi\|_P\le C a .
 \tag{18}
$$
No supremum bound on the actual phase gradient was used. The fact that the lift can have a large range on a large domain is harmless. The derivative estimate is for the **difference** from the corrected phase.

## 5. Closing the pointwise estimate

Here are regularity and localization details. All lengths of local patches in the physical plane are fixed, independent of $R$, except that we use the $w$ coordinate of (7) close to the apex. We can work on smaller patches inside larger ones, using a finite number of shapes up to uniformly bounded coordinate changes.

**Boundary regularity.** Every weak solution of (1)–(2) has $|u|\le1$ by the maximum principle (or test radially outside the unit disk). Interior and straight-wall derivative estimates follow by local elliptic regularity and odd reflection. The circular boundary can be flattened on fixed neighborhoods with uniformly bounded smooth charts; its trace $U e^{iaF}$ has uniformly bounded derivatives there for bounded $a$, since only the derivatives of $F$ enter. At an endpoint of the arc first reflect oddly across the ray. The circular boundary becomes smooth there, since the ray meets it orthogonally. The resting solution extends oddly and $F$ extends evenly across the ray away from the apex, so the reflected data have the same smooth bounds. At the apex (7) and odd reflection apply. In particular ratios $u/U$ are $C^1$ in wall charts including the conformal apex chart: divide numerator and denominator by the distance coordinate using the integral of the normal derivative. The denominator is bounded away from zero there by (6)–(7), compactness and Hopf's lemma. At the arc endpoints use local coordinates with the reflected wall a coordinate line and the arc transverse, so the division is up to the arc.

These facts also justify the polar tests in Section 4. For each fixed $R$, in the tube the ratio has a bounded continuous lift of its argument on the closed sector with the specified arc value. Its derivatives and those of $m$ are bounded away from the apex, and $O_R(r^{-1/3})$ there. These bounds ensure finite energy for the tests, with constants allowed to depend on the particular solution at this step.

**Local comparison up to a phase.** In any patch of fixed size, (8), (14) and (18) give
$$
 \|U(m-1)\|_2+\|U\nabla\phi\|_2\le C a .
$$
At the apex, for the amplitude error in the conformal chart, use instead $U(m-1)=Up$ there. Its gradient norm is controlled by (8) and conformal invariance, and its $L^2$ norm in the chart follows by Poincaré with zero trace on the diameter. The weighted phase gradient integral is also conformally invariant.

There exists a constant phase $\tau$ on each patch such that
$$
                   \|u-e^{i\tau}U\|_{L^2(\mathrm{patch})}\le C a.
 \tag{19}
$$
In an interior patch use ordinary Poincaré on $\phi$. In a wall patch the weight $U^2$ is comparable to $y^2$ in flattened coordinates with $y$ distance to the wall, including $Y^2$ near the apex. The weighted Poincaré inequality on a half-box follows by lifting the distance variable to the radius in three dimensions and applying ordinary Poincaré on the product of an interval and a three-ball. At a patch meeting the arc take $\tau$ to be $aF$ at a central arc point (the endpoint for a corner patch). The boundary phase differs from this by $O(a)$ on that patch. Integrating along the transverse coordinate from the arc proves the same $L^2$ estimate, with weight comparable to one or the squared wall coordinate. For the latter use polar coordinates with $R-r$ as transverse variable and scaled angular distance along the arc as wall coordinate. Their metric and inverse are uniformly bounded on these fixed patches. The inequality $|e^{i\phi}-e^{i\tau}|\le|\phi-\tau|$ yields (19).

On a smaller patch the difference in (19) has $C^{2,\alpha}$ norm at most $C a$ for some fixed $0<\alpha<1$. Indeed it satisfies a linear system with uniformly Hölder bounded coefficients obtained by integrating the derivative of the cubic between the two bounded fields. The same holds in (7). The trace on the outer arc has $C^{2,\alpha}$ difference $O(a)$ by the chosen phase. Use local $W^{2,2}$ estimates, two-dimensional Sobolev embedding and Schauder estimates after the reflections already described. At the apex all such estimates refer to the conformal coordinate, including the Lipschitz coefficient $|w|$. Dividing by $U$ as above, we obtain uniformly
$$
 |m-1|\le C a,\qquad |\nabla\phi|\le C a(1+r^{-1/3}).
 \tag{20}
$$
Local constant phases need not agree; the modulus and the phase gradient do.

## 6. Stability and continuation

In polar variables the second variation on $(p,\chi)$ is
$$
 \begin{aligned}
 \int &U^2\big[|\nabla p|^2+m^2|\nabla\chi|^2+
       4mp\nabla\phi\cdot\nabla\chi+p^2|\nabla\phi|^2\big]\\
 &\quad +(6m^2-2)U^4 p^2 .
 \end{aligned}
 \tag{21}
$$
At a stationary solution this equals (3) on $v=U e^{i\phi}(p+i m\chi)$, first for compact interior tests. The extra path-acceleration term is a first variation, hence zero.

By (20),
$$
 \|U p\nabla\phi\|_2\le C a\|Up\|_{H^1}
                     \le C' a\|p\|_M .
$$
Indeed $r^{-2/3}$ is square integrable on the unit disk, so use Hölder and the planar $H^1\to L^4$ inequality on the zero extension of $Up$. Thus (21) controls a fixed positive multiple of $\|p\|_M^2+\|\chi\|_P^2$. From (8), (10) and the tube bounds this controls $\|v\|_2^2$ with a positive constant for each fixed $R$. Every compact interior complex test has such a polar decomposition. Density gives the strict Hessian assertion on the whole zero-trace space. This proof does not assert a uniform unweighted spectral gap as $R\to\infty$.

Start at $U$ and take $a_0>0$ small enough that (20) gives $|m-1|\le1/20$ throughout the initial tube and that the preceding absorption works for $0\le a\le a_0$. These choices are independent of large $R$. At each fixed radius use the implicit function theorem on $H^1_0\to H^{-1}$ after lifting the boundary values by $U e^{i a\xi F}$. The cubic map is smooth by planar Sobolev embedding. A positive first eigenvalue and bounded potential make the linearization invertible by coercivity. For this fixed radius the quotient varies continuously in the uniform norm along local branches: convergence in $H^1$ and the local estimates of Section 5 give compact convergence of the ratios, including in the apex chart. Thus the tube is open around the starting state.

There can be no first exit at $1/10$ by the improved bound. Nor can the branch stop inside the tube below $a_0$: on a sequence approaching such an endpoint, uniform local regularity for this fixed radius, reflection and the conformal apex chart give a convergent subsequence in $H^1$ and in the uniform quotient norm. For $H^1$ at the apex use conformal invariance of the gradient integral. The limit still has positive Hessian by (20)–(21) and is in the smaller tube. A local implicit solution at the limit agrees with the branch through nearby points and continues it. Local uniqueness and continuity imply agreement on their whole connected overlap. Hence
$$
                       a_c(R)\ge a_0 .
$$

## 7. What happens to the local velocity?

Fix $R$ large. By uniqueness and reflection across the bisector combined with complex conjugation, on this branch the real part is even and the imaginary part odd across that line. At zero drive the first derivative of $u$ is purely imaginary by conjugation under $a\mapsto-a$. Its imaginary part $V$ solves
$$
 (-\Delta-2(1-U^2))V=0,\qquad
 V=U F\ \text{on the arc},\qquad V=0\ \text{on the rays}.
 \tag{22}
$$
Derivatives in the local charts follow by applying the estimates in Section 5 to difference quotients, with convergence in $H^1$ from the implicit function theorem. In the apex chart the $L^2$ estimate for the quotients follows from their gradient estimate and zero diameter trace.

On the half-sector where $F>0$, $V$ is positive. Test the equation with its negative part, using the strict ground-state inequality in (10) on the extension by zero across the bisector. Interior positivity then follows from the strong maximum principle. In the $w$ chart this half-sector is a quadrant. The function vanishes on both axes. It is superharmonic there by (7) linearized in the imaginary direction. Comparing on a small quarter-disk with the harmonic function with the same trace gives
$$
 V(X,Y)\ge c_R XY
$$
near zero in that quadrant. Indeed the first sine coefficient on the circular part is positive, and the first term of the harmonic extension is a positive multiple of $XY$; higher terms are smaller uniformly relative to $XY$, using $|\sin(n t)|\le n\sin t$ on $[0,\pi]$.

Since $V$ is $C^2$ after odd reflections, $\partial_X\partial_Y V(0,0)>0$. As $U_Y(0,0)>0$, this yields $\partial_X(V/U)(0,0)>0$. Thus the $X$ derivative of the lifted phase in the $w$ plane at the apex is nonzero for all sufficiently small positive $a$ at this fixed radius. The conformal derivative has modulus $\nu r^{-1/3}$, so
$$
 |\nabla\arg u_a|\sim c(a,R)\,r^{-1/3},\qquad c(a,R)>0 .
 \tag{23}
$$
This is a statement on the fluid side, not a value assigned to phase at zero density. The mass current $|u_a|^2\nabla\arg u_a$ actually tends to zero there by the apex chart. A finite energy and energetic stability are compatible with an unbounded local velocity. We do not infer vortex emission from this divergence.

## 8. An upper bound from a rapidly driven outer arc

Here we prove $a_c(R)\le C R^{1/3}$ for large $R$. Suppose instead there are radii tending to infinity and stable zero-free solutions with
$$
                         M=a/R^{1/3}\longrightarrow\infty .
$$
This suffices: failure of an eventual uniform upper bound gives just such a sequence by the path definition. We only use nonnegative Hessian and absence of interior zeros.

Work in a fixed physical-size neighborhood of the middle of the outer arc. There are conformal coordinates $(s,t)$ mapping it to a neighborhood of a straight line with $t>0$ in the fluid, such that the phase on the line equals $M s$. For example put
$$
 \zeta=R\big(\theta-3\pi/4+i\log(R/r)\big),\qquad
 s+it=\overline{-\tfrac R\nu\sin(\nu\zeta/R)} .
$$
This uses a reflection, immaterial for the Laplacian; on the arc $s=R\cos(\nu\theta)/\nu$. On any fixed half-disk in these coordinates the metrics converge smoothly to the Euclidean one. The chart size can be any fixed large constant for all sufficiently large $R$. By (5) and interior elliptic estimates the boundary amplitude $p(s)=U|_{r=R}$ tends to one smoothly on compact intervals.

Remove the oscillations locally by subtracting
$$
 H(s,t)=\big(p(s)+it p'(s)\big)e^{iM(s+it)}.
$$
The first-order term is useful:
$$
 \Delta H=\big[p''+it p'''-2Mt p''\big]e^{iM(s+it)}
$$
is uniformly bounded, whereas extending the variable boundary amplitude constantly without the linear repair would leave a term of order $M$. Thus $v=u-H$ is uniformly bounded, has bounded Laplacian by (1) in the chart, and has zero trace on $t=0$. Local boundary estimates give compactness in $C^1$ on smaller closed half-disks.

Pass to a limit $v_*$ locally on the closed half-plane. Away from the boundary $H$ goes to zero. Hence $v_*$ solves (1) with zero trace on the line and has nonnegative Hessian against every compact interior test by passage to the limit. In particular it is not identically zero: at zero the form is $\int |\nabla v|^2-2|v|^2$, negative on a sufficiently dilated bump. Odd reflection and analytic elliptic regularity for the polynomial equation imply that $\partial_t v_*(s_0,0)=d\ne0$ at some point. Otherwise zero Cauchy data give the zero solution by analytic uniqueness. Equivalently, the reflected solution has all derivatives zero on the line by the equation.

Choose $s_M$ within $\pi/M$ of $s_0$ with $e^{i M s_M}=-d/|d|$. There is a unique $t_M>0$ with
$$
 e^{-M t_M}=|d| t_M,\qquad t_M\to0,\qquad M t_M\to\infty .
$$
Zoom to $s=s_M+x/M$, $t=t_M+y/M$. Local $C^1$ convergence of $v$ and the boundary value zero imply $v/(d t_M)\to1$ uniformly for bounded $(x,y)$. The explicit $H$ gives
$$
          \frac{u}{d t_M}\ \longrightarrow\ 1-e^{ix-y}.
$$
The right side has a simple zero at the origin and winding number of modulus one on a small circle about it. The circle and its interior are strictly inside the fluid for large $M$. Uniform convergence on the circle forces an interior zero for $u$, a contradiction. This proves the upper bound.

The argument rules out one way for the parameter to escape; it could still grow more slowly than $R^{1/3}$. Nor does the proof imply the first obstruction actually develops near the outer arc.

## 9. Scope of the comparison

A solution of (4) must address both an upper bound on the **coefficient** and convergence. For example, convergence of a few finite-domain eigenvalues on one branch segment would leave open loss of continuation at a different drive. Even at small drive the phase part need not have a uniform positive lower spectral bound on expanding domains. Trial perturbations supported far from all walls can be soft. Conversely a zero of a component of $u$ does not by itself identify a vortex, and arbitrary stationary solutions with vortices are outside the path definition.

### Two sufficient exclusions for proposed fields

A spatial density certificate can sometimes exclude stability without resolving the smallest Hessian eigenvalue. If $|u|^2\le d$ on an interior square of side $l$, test (3) with the first real Dirichlet eigenfunction on that square, extended by zero, and with its imaginary multiple. The average of their Rayleigh quotients is at most
$$
                         2\pi^2/l^2+4d-2 .
$$
A negative value excludes stability. The bundled script uses $\pi<22/7$ and exact rational input. In particular $l=4,d=0.19$ suffices.

Another certificate uses a topological test like Section 8. On the radius-$1/2$ circle in $(x,y)$ the field $1-e^{ix-y}$ differs from $y-ix$ by at most $e^{1/2}-1-1/2$. Thus any continuously defined normalized field on the disk with uniform boundary error less than $2-e^{1/2}$ from the exponential model has a zero inside. Normalization here must be by a nonzero constant and a chart mapping the whole closed disk into the interior. The script rounds the error margin down using the Taylor bound $e^{1/2}\le1+1/2+1/8+1/42$. Neither test supplies the required spatial estimates for the user.

## 10. Numerical checks

These are diagnostics of some initial branch segments, not a computation of (4). We used two polar grids. For the first, in the conformal half-disk use $\rho=|w|$, angle $\vartheta=\nu\theta$, and $T=R^\nu$. Multiply (7) by $\rho$ and discretize the radial flux with midpoint weights and the angular second derivative by centered differences. The cubic has weight $(9/2)\rho^2$. Use $n$ radial and $m$ angular intervals, omitting Dirichlet nodes, and approximate the resting trace by a positive solution on a half-disk of radius $2T$, computed by Newton iteration from one at interior nodes. Then solve the complex stationary equation in real and imaginary parts, predicting the next phase by (2) and correcting by Newton steps. The Hessian test below uses the signs of elimination pivots in floating point under simultaneous row and column permutation, without a symmetry restriction on the physical perturbations. It is only a discrete check.

The first diagnostic is the minimum of $|u|/U$ on interior grid nodes at drive 0.7. The second estimates $\partial_X(V/U)$ at the apex in Section 7 by the ratio of the second sine coefficient of $V$ to the first of $U$ at $\rho=T/n$, multiplied by $2/\rho$. This follows from $XY=(\rho^2/2)\sin(2\vartheta)$.

| $R$ | Grid | Minimum ratio | Linear apex estimate |
|:--:|:--:|--:|--:|
| 8 | 18 by 24 | 0.58462 | 1.87351 |
| 8 | 36 by 48 | 0.58255 | 1.87380 |
| 16 | 24 by 48 | 0.52998 | 1.88695 |
| 16 | 48 by 96 | 0.51732 | 1.90418 |
| 32 | 48 by 96 | 0.46705 | 1.91497 |
| 32 | 64 by 128 | 0.45923 | 1.92283 |

The displayed samples had positive pivots and maximum absolute algebraic residuals below $10^{-9}$. Changing the resting truncation to $3T$ at $R=16$ on the finer grid did not change the displayed digits. With steps no larger than 0.04 and at most twelve Newton corrections, attempts beyond the displayed samples stopped at 0.76 for $R=16$ and 0.74 for $R=32$. Failure of an iteration is **not** a critical drive, and the finite sample does not establish stability between tested parameters.

We also recomputed in the physical sector, using the radial first and second derivatives separately and linearizing in a field and its complex conjugate. At the bisector point $r=R/8$, drive 0.7, the values were:

| $R$ | Grid | Physical | Conformal | Absolute difference |
|:--:|:--:|--:|--:|--:|
| 8 | 32 by 40 | 0.65924 | 0.66471 | 0.00546 |
| 8 | 64 by 80 | 0.66353 | 0.66589 | 0.00236 |
| 16 | 48 by 64 | 0.82496 | 0.82837 | 0.00341 |
| 16 | 64 by 96 | 0.82662 | 0.82905 | 0.00242 |

The second method uses a resting sector of radius $2R$, not $2^{1/\nu}R$, so this probes both discretization and far truncation. A separate symbolic calculation checks the wall supersolution, cubic current, polar second variation, first-variation subtraction and rapidly oscillating extension. These checks do not certify mesh error or verify the analytic compactness steps.

## 11. Literature and motivation

The starting point was a different, explicitly open issue in Frisch, Josserand and Rica [1, preprint p. 14]: determining a fitted corner parameter $\alpha$. Their numerical flow is accelerated after relaxation and a vortex-shedding threshold is inferred; see Section III, Eqs. (26)–(32) and Table I. The velocity singularity of the outer potential flow has exponent $-1/3$ because of the fluid angle $3\pi/2$. One way to ask whether this region supplies a scale of its own is to impose that outer phase on arcs receding in healing-length units. We keep a hard wall and pose a branch question, not a numerical fit. Equation (23) cautions against interpreting a cutoff as an actual point of maximum phase speed.

In particular (4) is **not** stated by [1]. Even a proof would leave the matching to a complete obstacle and the relation between loss of local energy stability and time-dependent shedding to be justified. Lin and Wei [2] use a smooth bounded obstacle and a Neumann condition. Kokubo, Takeuchi and Kasamatsu [3] discuss an effectively thin plate with a different outer exponent. Geracitano, Viola and Citro [4] distinguish stationary wakes and shedding for a smooth potential; existence of arbitrary stationary solutions is not the criterion here.

We searched arXiv, OpenAlex and the Physics Commons catalogue and issues for corner flow, critical velocities, Gross–Pitaevskii obstacle problems, stationary wakes, vortex nucleation and the source identifiers. As of 28 December 2026 we found no statement or resolution of (4). The primary source for the modeling details is the accessible preprint; we checked the journal metadata separately.

[1] T. Frisch, C. Josserand and S. Rica. [Superflows around corners](https://doi.org/10.1103/77hn-2hqf). Phys. Rev. Fluids 11 (2026), 054703. [Preprint](https://arxiv.org/abs/2602.18876v1).

[2] F. Lin and J. Wei. [Superfluids passing an obstacle and vortex nucleation](https://doi.org/10.3934/dcds.2019232) (2019). [Preprint](https://arxiv.org/abs/1804.09750v1).

[3] H. Kokubo, H. Takeuchi and K. Kasamatsu. [Critical velocity for wake vortex generation behind a plate in a superflow](https://doi.org/10.1103/PhysRevA.111.043314). Phys. Rev. A 111 (2025), 043314. [Preprint](https://arxiv.org/abs/2412.07368v1).

[4] N. Geracitano, F. Viola and V. Citro. [Stationary superfluid wakes above the critical velocity](https://arxiv.org/abs/2611.37747v1), preprint (2026).
