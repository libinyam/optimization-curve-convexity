# Sharp transverse bounds at a fixed axial reciprocal change

Let $X+s n$, $0\le s\le R$, be a feasible chord with initial
unit tangent $n$. Use the moving orthonormal frame and cubic
notation of [the diagonal estimate](diagonal-interpolation.md).
In particular $p=H[n,n]^{-1/2}$, $p(0)=1$, $u=-p'$,
and $(\log B)'=c_3/p$, where $c_3$ is the component $T[e,w,w]$
of the normalized half third derivative. The Schur radius
$B$ has initial value one. No closedness is required.

## The sharp pointwise slab

For $0\le d\le2$ define $\eta(d)\in[0,1/2]$ by
$6\eta(d)^2+4\eta(d)^3=d$. Then the exact feasible range
of $c_3$ at fixed $u\in[-1,1]$, allowing the other two
cubic entries to vary, is
$$
 -\frac12-\eta(1+u)\ \le c_3\ \le\ \frac12+\eta(1-u).          \tag{1}
$$
Indeed average the cubic evaluations at $(v,w)$ and $(v,-w)$
to remove the odd transverse terms. For $v\in[0,1]$ the
remaining cubic is $3c_3 v+(u-3c_3)v^3$. If $c_3=k\ge1/2$,
its maximum on this interval is $2k\sqrt{k/(3k-u)}$,
attained at $v=\sqrt{k/(3k-u)}$. This point is in $[0,1]$
since $u\le1\le2k$. Its square is at most one exactly when
$u\le3k-4k^3$. For $k=1/2+\eta$ this is
$1-u\ge6\eta^2+4\eta^3$. The minimum on the interval is
$\min(0,u)$, so the bound is attained by taking the odd
transverse entries zero. Negate the cubic for the lower
bound. The feasible set is convex, so every intermediate
value is allowed as well. This proves (1) with both endpoints.

## Sharp bounds at fixed intrinsic length and reciprocal

Put $L=\int_0^R ds/p(s)$ and $P=p(R)$. The function $\eta$
is increasing and strictly concave, as the inverse of the
strictly increasing and strictly convex polynomial on
$[0,1/2]$. Averaging (1) in intrinsic length gives
$$
 -L\left[\frac12+\eta\left(1-\frac{\log P}{L}\right)\right]
 \le \log B(R)\le
 L\left[\frac12+\eta\left(1+\frac{\log P}{L}\right)\right].    \tag{2}
$$
The arguments belong to $[0,2]$, since $|p'|\le1$.
For either extremum and $|\log P|<L$, put
$\sigma=\log P/L$, take $p(s)=1+\sigma s$, and choose
the affine length $R=(P-1)/\sigma$ (use $R=L$ for
$\sigma=0$). With $u=-\sigma$, $b=d_{\rm cubic}=0$
and $c_3$ at the corresponding endpoint of (1), both
averaging inequalities are equalities. Multiplying just
$c_3$ by $1-\varepsilon$ gives a strict smooth cubic, since
it interpolates toward the strict cubic $u v^3$.
Integrate the frame equations and use the smooth strict
[tube realization](local-control.md). This gives (2) as
the sharp bounds among local chords at fixed $(L,P)$
when the affine length may vary. The two endpoint cases
$|\log P|=L$ have constant $p'=\pm1$ and satisfy (2)
by direct integration. No realization assertion for a
closed objective is needed for either inequality.

## A uniform bound near the two-ended axial envelope

Fix the same chord and use $p_*=\min(1+s,P+R-s)$, its
switch $c$, its maximum $M=1+c$, and the common curvature
surplus $\mathcal A=\int_0^R(p^{-2}-p_*^{-2})$.
Let $\Delta=M\mathcal A/2$ and $D_*=\sqrt{M^3\mathcal A}$.
When $D_*<M$, put
$$
 L_*=\log(M/P),\qquad
 J_*=\Delta+\log\frac{M}{M-D_*}.
$$
Then along the entire chord
$$
 \log B(s)\le \log M+\frac12 L_*+\Delta+
                   \sqrt{(L_*+\Delta)J_*/6}.                 \tag{3}
$$
At zero common surplus the right side is
$\log(M^{3/2}/\sqrt P)$. Direct integration of the
unrestricted logarithmic derivative bound would instead give
$\log(M^2/P)$.

To prove (3), let $E=1-p_*'p'$ and
$d_c=M-p(c)$. Each half of the chord has total $E$ equal to
$d_c$, with $0\le E\le2$. Packing the density at height two
closest to the switch shows that on each half
$\int |s-c|E\,ds\ge d_c^2/4$. The linearized curvature
budget gives $\int|s-c|E\le M^3\mathcal A/2$, hence
$d_c\le D_*$. Independently,
$$
 \int_0^R (p^{-1}-p_*^{-1})\,ds\le\Delta
$$
since $p^{-1}+p_*^{-1}\ge2/M$. On the left use $c_3\le1$.
On the right use $c_3\le1/2+\sqrt{E/6}$, which follows
from (1). The intrinsic length of the right half is at most
$L_*+\Delta$ and its intrinsic integral of $E$ is at most
$L_*+\Delta+\log(P/p(c))\le J_*$. Cauchy--Schwarz on that
half bounds the integral of $\sqrt E$ by
$\sqrt{(L_*+\Delta)J_*}$. Bounding any prefix by the total
of these nonnegative upper integrands proves (3).
If a half has length zero, its integrals vanish. When
$D_*\ge M$ one may keep the original $\exp(L)$ bound.

For rational enclosures one can replace
$\log(M/(M-D_*))$ by $D_* /(M-D_*)$ and take outward
enclosures of the other logarithms and square roots. The older
centered transport estimate uses the smaller of (3) and the
plain forward bound. Its independent two-end exponential bound
continues to use the full intrinsic length cap.

For (2), replacing $L$ by an upper cap is safe at fixed
$\log P$. By concavity, for $L'\ge L$ and
$h(z)=1/2+\eta(1+z)$,
$L'h(b/L')\ge Lh(b/L)+(L'-L)h(0)$.
Use $b=\log P$ or $-\log P$, respectively, rounding $b$
up and enforcing the valid range $[-L',L']$.

Every bound holds for every initially transverse unit vector.
Equivalently (2) bounds the terminal Schur complement in
Loewner order relative to the initial transverse Hessian.
The local sharpness construction works in any dimension:
take the cubic $u v^3+3c_3 v\|w\|^2$, which has the same
norm as the binary cubic, and use the scalar Schur radius
on the full transverse space in the tube construction.

## A closed-class symmetric Dikin bound

For a closed objective, write $F=D_f(Y,X)$ for the forward
Bregman divergence, $A=(g_Y-g_X)^\top n$ for axial change,
and $B=B(R)$. For any $s,w$ satisfying $s^2+w^2<1$,
$$
 \omega\left(\sqrt{(R-s)^2/P^2+B^2 w^2}\right)
 \le -F+A(R-s)+\omega_*(\sqrt{s^2+w^2}).                       \tag{4}
$$
To see this, compare the starting upper model with the
terminal lower model at the two feasible points
$X+s n\pm w m$, with $m$ initially transverse unit.
The affine parts have difference
$-F+A(R-s)\mp G w$. The squared terminal norms are
$(R-s\mp k w)^2/P^2+B^2w^2$, with the same terminal shear $k$.
Average the two inequalities, canceling $G$. The map
$x\mapsto\omega(\sqrt{x^2+B^2w^2})$ is convex, by
convexity and monotonicity of $\omega$. Hence the average
of the two costs is at least the cost at their mean first
coordinate. This proves (4) without an estimate of $k$.
Reversing the chord bounds the corresponding reverse
Schur radius $1/B$. Thus the trials on both ends give a
certified interval for $B$ before intersecting the
common terminal Gram intervals.

As a quantitative consequence, suppose the diagonal saturates
the forward scalar lower model, $F=\omega(R)$. Then necessarily
$p(s)=1+s$ on the chord and $A=R/(1+R)$, $P=1+R$. Taking
$(s,w)=(0,1/2)$ in (4) gives
$$
 \omega(B/2)\le\log P-1+1/P+\log 2-1/2 .
$$
Since $\log(1+z)\le z/2+\log 2-1/2$ for $z\ge0$ by the
tangent at one, this implies
$$
 B\le4(\log P-1+1/P+2\log 2-1)
   \le 4\log P+8/5 .
$$
Keeping $s=0$ and using $w=1-1/\log P$ for $P\ge e^2$
gives the sharper asymptotic bound
$$
 B\le \log P+2\log\log P+8 .
$$
Indeed, writing $x=\log P$, the right side of (4) is at
most $x+\log x$. Since $2\log x\le x$ for $x\ge2$,
$\omega(x+2\log x+2)\ge x+\log x$ follows from
$1+x+2\log x+2\le e^2 x$. Divide the resulting upper bound
on $Bw$ by $1-1/x$ and use
$(x+2\log x+2)/(x-1)\le6$.
For $P=4$ the rational trial $(s,w)=(23/100,5/8)$ gives
$B<3$ by exact arithmetic. Apply the same comparison after
normalizing any subchord that multiplies its reciprocal
curvature by four. The segment remains saturated on every
subchord. The Schur radius ratios multiply under the change of
initial transverse frame. On the remaining fractional factor
use $B_{\rm end}/B_{\rm start}\le P_{\rm end}/P_{\rm start}$.
This proves independently
$B(R)\le P(3/4)^{\lfloor\log_4 P\rfloor}$.
The logarithmic bound is stronger asymptotically. In the
local class the ratio can tend to $P$, by (2) at the edge of
its feasible data. To approach at fixed $R$, let constant
$p'$ increase to one from below and use strict upper cubics.
No logarithmic sharpness claim is made for closed functions.

    python3 checks/check_schur_rigidity.py
    python3 checks/check_terminal_moments.py
