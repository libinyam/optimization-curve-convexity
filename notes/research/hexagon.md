# A uniform deficit on a regular hexagon

Independent research under the [Newton assumptions](README.md).

**Theorem.** On a plane assume the self-concordance inequality with positive
Hessian. Normalize at zero by $f(0)=0$, $\nabla f(0)=0$, $D^2 f(0)=I$.
Assume the open unit disk is feasible, as for closed functions.
There are absolute constants $c,r_0>0$ such that, for any three
unit vectors $i,j,k$ spaced at angles $2\pi/3$,
$$
 \frac16\sum_{v\in\{i,j,k\}} \big(f(rv)-f(-rv)\big)
 \le r^3/3-c r^4 \qquad(0<r<r_0). \tag{N}
$$
In particular the simultaneous shortfall from the three scalar
logarithmic bounds has a uniform fourth-order term.

**Proof.** We use the notation of [the pointwise argument](point-jets.md). Rotate so $i=(1,0)$, let
$C(x,y)=x^3-3xy^2$, and subtract the polynomial
$P(v)=|v|^2/2+C(v)/3+|v|^4/4$, writing $g=f-P$. Let $F$ be the
average of $g$ over the six orthogonal symmetries of the three
contacts. Do not take the odd part here. Put
$$
 h_+(r)=F(ri),\quad h_-(r)=-F(-ri),\quad
 h=(h_++h_-)/2.
$$
Thus the left side of (N) equals $r^3/3+h(r)$. All estimates below
on a sufficiently small fixed disk are uniform. Indeed the mixed
third derivative bound controls the Hessian along radii by
$(1-|v|)^{-2}I$, hence also gives a uniform Lipschitz bound on
the Hessian. This argument uses no common modulus for the third
derivatives.

## Propagating a small deficit

The scalar upper model in a positive contact direction and lower
model in the opposite one give for each contact $i$
$$
 g(ri),\ -g(-ri)\le r^5/5+O(r^6),\qquad
 D_i g(\pm ri)\le O(r^4).
$$
More precisely the two deficits from the scalar log models are
nonnegative convex functions of $r$ vanishing with their derivatives
at zero. This follows by comparing the radial second derivatives
with $(1-r)^{-2}$ and $(1+r)^{-2}$ respectively.

On the chord $y=\sqrt3 r/2$, $|x|\le r/2$, we have
$$
 D_i^3g-3D_i^2g\le O(r^2),\qquad D_i^3g\le O(r).
$$
These follow by expanding $2(D_i^2 f)^{3/2}$ to first order around
one, since $D_i^2 f=1+O(r)$. They hold also for $F$, since the
rotated and reflected functions satisfy the same bounds before
averaging. The two endpoint derivatives $F_x$ on the chord are
$-h_+'(r)/2$ and $-h_-'(r)/2$, by reflection in the respective
rays. Thus $F_x\ge -O(r^3)$ throughout the chord by the second
inequality and elementary concavity after subtracting a quadratic.
Consequently
$$
 \int_{-r/2}^{r/2}|F_x|\,dx\le2|h(r)|+O(r^4).
$$
Put $K=r^2/4-x^2$. Integration by parts as in (L) gives
$$
 rh'-4h=-\int K F_{xxx}\,dx\ge -3\int K F_{xx}\,dx-O(r^5)
 \ge -C_1 r |h|-C_2 r^5.
$$
The last step integrates once more, using $K=0$ at the ends.
As $h\le O(r^5)$ we may therefore write
$(h/r^4)'\ge C_1 h/r^4-C_3$.

If (N) fails, take a sequence of such functions and radii
$r_n\downarrow0$ with $h_n(r_n)\ge-\eta_n r_n^4$, $\eta_n\downarrow0$.
Integration gives $h_n(r)\ge-C_4(\eta_n+r)r^4$ at all larger
small radii. Choose $R_n\downarrow0$ with
$(r_n+\eta_n)/R_n\to0$. Suppress the index and write $R=R_n$.
For each fixed $0<d<D<\infty$ and $dR\le r\le DR$, all six
individual scalar deficits are now $O(R^5)$, since they are
nonnegative and their sum is $O(R^5)$. Their derivatives are
$O(R^4)$ by convexity, using the same bound at $2r$.
In particular $h_\pm=O(R^5)$ and $h_\pm'=O(R^4)$.

## Compactness and the chord interior

We claim that $D^2g=o(R)$ on $|v|\le DR$ for every such $D$.
Take a subsequential limit $G$ of $g(Rv)/R^3$ in $C^2$ on compact
sets, using the uniform Lipschitz bound on its Hessian and the
zero lower jets. The limit vanishes on all three contact lines.
On every parallel to $i$, $D_iG$ is concave by $D_i^3g\le O(R)$
on bounded rescaled sets. The same holds for $j,k$. We next show that the gradient of $G$ vanishes
on each contact line. At a point $si$, $0\le s\le DR$, put
$a=D_i^2 f(si)$ and $b=D_i D_w f(si)$ for a unit perpendicular
$w$. The deficit $\Delta=(1-s)^{-2}-a$ is nonnegative and
$\Delta'\ge 2a^{3/2}-D_i^3 f(si)\ge0$. Its integral against
$(2DR-s)$ up to $2DR$ is $O(R^5)$, hence
$\Delta(DR)=O(R^3)$. Orthogonalizing $w$ against $i$ for the
local Hessian and using the mixed derivative contraction gives
$$
 |b'|\le C_5 |b| + C_5\sqrt{2a^{3/2}-D_i^3f(si)}.
$$
Indeed the covector $D^3f[i,i,\cdot]/2$ has dual norm at most $a$,
and its component along the normalized $i$ is $D_i^3 f/(2\sqrt a)$.
Integration and Cauchy--Schwarz give $b=O(R^2)$, so the mixed
Hessian of $G$ vanishes along the positive $i$ ray. The same argument
works on the negative ray with $a=D_i^2 f(-si)$ and
$\Delta=a-(1+s)^{-2}$. Now
$\Delta'\ge 2a^{3/2}-D_i^3 f(-si)-C_6\Delta$, so
$e^{C_6s}\Delta$ is nondecreasing and integration gives the same
bounds. The radial derivative is already zero in the limit.
Hence $\nabla G$ vanishes on all three lines. On each chord
$D_iG$ is concave, zero at both ends and has zero integral. It
vanishes, so $G$ vanishes on every chord. The three rotations
and their negatives cover the plane. This proves the claim.

On the chords of radii $dR\le r\le DR$ one also has the stronger
averaged estimate $F_x=O(R^4)$. In the coordinate
$s=(e^{3x}-1)/3$ the second derivative of $F_x$ is
$e^{-6x}(F_{xxx}-3F_{xx})\le O(R^2)$. Subtract a quadratic of
size $O(R^4)$ to get a concave function. Its endpoint values
are $O(R^4)$ and its integral in $x$ is $O(R^5)$ in absolute
value. A concave function lies above its endpoint chord, and
above the two chords to its maximum. Since $ds/dx$ stays between
fixed positive constants, these facts give the asserted bound.

## The tilted test in weak form

Apply the cubic inequality at $(x,y)$ in direction $(1,y)$ as in
[the pointwise argument](point-jets.md). For each transformed function we have $D^2g=o(R)$ and
uniformly bounded third derivatives. Thus expanding the right
side through second order and averaging gives
$$
 F_{xxx}+3y F_{xxy}+3y^2 F_{xyy}
 \le 12x^2-6y^2+3F_{xx}+o(R^2).
$$
Integrate against $K\psi(r/R)$ over the chords with measure
$dx\,dr$, where $\psi$ is smooth, nonnegative and compactly
supported in $(d,D)$. Terms other than $F_{xxx}$ and the explicit
quadratic give $o(R^6)$ in this integral. For $F_{xx}$ integrate
in $x$ once and use $F_x=O(R^4)$. For $yF_{xxy}$ first integrate
in $y$ (a constant multiple of $r$), then in $x$, using the same
bound including on the two edges. The initial weight vanishes at
the edges, and after the first integration the weight is $O(R^2)$
with $x$ derivative $O(R)$. For $y^2F_{xyy}$ integrate once in $y$
and use $F_{xy}=o(R)$. The resulting weight is $O(R^3)$ on a
region of area $O(R^2)$.

The chord identity and the explicit integral of the quadratic now give
$$
 \int \psi(r/R)(rh'-4h)\,dr
 \ge \frac{13}{20}\int \psi(r/R) r^5\,dr+o(R^6).
$$
On compact subintervals of $(0,\infty)$ the functions $h(Rt)/R^5$
are uniformly bounded and equicontinuous by the individual deficit
bounds. Pass to a locally uniform limit $H(t)$. It satisfies
$-C_4 t^5\le H(t)\le t^5/5$ by propagation and the scalar estimates.
After rescaling the integral by $R^6$ we have
$tH'-4H\ge 13t^5/20$ distributionally. Thus $(H/t^4)'\ge13/20$,
and $H/t^4\to0$ at zero. This contradicts $H\le t^5/5$ and proves
(N).
