# Common interpolation bounds for the diagonal of two Newton rays

Let $X,Y$ be the endpoints of a feasible segment of a standard
self-concordant objective with positive Hessian. Normalize its direction
$n$ to have unit initial norm and write the segment as $X+t n$,
$0\le t\le R$. Put $p(t)=D^2f(X+t n)[n,n]^{-1/2}$, so $p(0)=1$,
$p>0$ and $|p'|\le1$. No closed-domain hypothesis is required.

The scalar envelope is the pointwise Lipschitz interpolation
specialization of the univariate framework used in the repository.
The estimates below integrate it on a longer chord and retain the
mixed cubic and the two endpoint metrics.
[Rubbens et al., Performance Estimation of second-order optimization methods on classes of univariate functions](https://arxiv.org/abs/2506.22764)

## Exact curvature loss at an interior point

Write $\epsilon=D_f(Y,X)-\omega(R)$ for the forward lower-model loss,
where $D_f(Y,X)=f(Y)-f(X)-\nabla f(X)^\top(Y-X)$. Fix $t\in[0,R]$ and
put $h=(1+t-p(t))/(1+t)$, $r=(R-t)/(1+t)$. Then $0\le h<1$ and
$$
 \epsilon\ \ge\ \ell(h)+\frac{r h^2}{(1-h)(2-h)}
             +\omega\!\left(\frac r{1-h}\right)-\omega(r),
 \qquad \ell(h)=-\log(1-h)-\frac{h}{1-h/2}.                     \tag{1}
$$
This is the exact minimum in the closure of normalized scalar chord
data with that prescribed value of $p(t)$.

Indeed $p(s)\le p_*(s)=\min(1+s,p(t)+|s-t|)$. This envelope is
positive and 1-Lipschitz, has the required value at zero since
$1+t-p(t)\le2t$, and attains the minimum pointwise for inverse
squared curvature. On the prefix its difference from $1+s$
is supported on the last interval of width $(1+t)h/2$.
Set $x=(t-s)/(1+t)$ there. The normalized excess prefix loss is
$\int_0^{h/2}x[(1-h+x)^{-2}-(1-x)^{-2}]dx=\ell(h)$.
The excess prefix curvature integral is
$h^2/[(1+t)(1-h)(2-h)]$. Multiply by $R-t$ to account for the
longer chord. On the tail set $x=(s-t)/(1+t)$; the excess is
$\int_0^r(r-x)[(1-h+x)^{-2}-(1+x)^{-2}]dx$, giving the two
omega terms in (1). Smooth approximations give sharpness in the
closure. If $0<h<2t/(1+t)$, smoothing can preserve $p(0)$ and
$p(t)$ by changing the switch before $t$ slightly. Boundary data
with corners are interpreted in the closure of the full scalar data.

The power series coefficients of $\ell(h)$ are
$1/j-2^{1-j}$, positive for $j\ge3$. Together with convexity of
$(1+x-h)^{-2}$ in $h$, this gives the rational lower bound
$$
 \epsilon\ \ge\ \frac{h^3}{12}+\frac{h^4}{8}+\frac{11h^5}{80}
      +\frac{r h^2}{(1-h)(2-h)}+\frac{h r^2}{1+r}.             \tag{2}
$$
The last term is obtained by integrating the tangent
$2h(1+x)^{-3}$. The exact prefix envelope yields the quartic
coefficient $1/8$. Using the linearized curvature excess and the
minimum weighted second moment gives the coefficient $1/16$.

### Applying (2) to the stationarity loss

Retain the notation of [the diagonal chord gap](chord-gap.md).
Use $u=s(1+R)/(R(1+s))$, the normalized mass coordinate of
$(1+s)^{-2}ds$; then $r=R(1-u)$. On a node interval ending at
$u_j$, invert the rational bound (2) at $r=R(1-u_j)$ and
round up. This yields a nondecreasing piecewise bound $\eta_j$
on the relative curvature defect whenever $\epsilon\le\epsilon_0$.
Let $\eta$ be the last value. The Fubini estimate in the chord-gap
proof gives $B(s)\le(1+s)e^\sigma$ with
$\sigma=\sqrt{\epsilon_0\eta}/(1-\eta)$.

The ratio $I(s)/I_0(s)$ in the transport identity is bounded by
the tail average of $(1-\eta_j)^{-2}$ on $[u,1]$.
This average increases with $u$. In a node interval take its
right endpoint value, with the last value understood by continuity.
Write $C_j$ for these averages, and $s_j=Ru_j/(1+R(1-u_j))$.
The resulting squared transverse gradient bound is
$$
 \frac{8\epsilon_0e^{2\sigma}}{3(1+R)}
           \sum_j C_j^2[(1+s_j)^3-(1+s_{j-1})^3].              \tag{3}
$$
This follows from the weighted Cauchy–Schwarz proof:
$I_0^2/W=1/(1+R)$ and the factor multiplying $ds$ is
$(1+s)^2 C_j^2$. For a length interval $[R_-,R_+]$, use
$R_-$ in the inversions and the factor $1/(1+R)$, and $R_+$
in the bracket. The latter bracket increases with $R$ for
fixed nodes since its integral is proportional to
$R(1+R)^3/[1+R(1-u)]^4$, whose logarithmic derivative is
at least $1/R-1/(1+R)>0$. This gives an outward rational
version of (3), using $e^{2\sigma}\le(1-2\sigma)^{-1}$ when
$2\sigma<1$.

For the stationary second search, let $K$ be the stationary
projection and $\Gamma=(R^2-TU)/(TV)\ge0$ as in the original
chord-gap proof. If the actual loss is at most $\epsilon_0$,
the interval $[K,K+\Gamma H]$ must intersect the symmetric
interval whose radius is the square root of (3), with
$H=(1+(1+R)^{-1})\sqrt{\epsilon_0\eta}/(1-\eta)^3$.
Indeed the axial excess is bounded by $H$ by integration of
$2(1+s-p)/( (1-\eta)^3(1+s)^3 )$ and Cauchy–Schwarz against
the weight $W$. This yields the signed test in both directions.

## A common endpoint budget for both directions

Now fix the terminal reciprocal $P=p(R)$, with $|P-1|\le R$.
Put $c=(R+P-1)/2$ and $M=1+c$. The envelope
$p_*(s)=\min(1+s,P+R-s)$ maximizes the reciprocal curvature with
both endpoints fixed. It simultaneously minimizes both directed
Bregman divergences. Let $D_+$ and $D_-$ be the actual forward
and reverse divergences minus the respective values of this same
envelope. Both are nonnegative. Using the reverse unit coordinate
gives length $R/P$, so $D_-$ is equivalently the excess reverse
lower-model loss after subtracting the unavoidable envelope loss.
The total envelope curvature and its two directed moments are
$$
 A_*=1+P^{-1}-2/M,\qquad
 F_*=R-2-\log P+2P/M,\qquad
 R A_*-F_*=R/P-2+\log P+2/M.
$$
These follow by integrating the slopes $+1,-1$ on the two pieces.
Define
$$
 \mathcal A=\int_0^R(p^{-2}-p_*^{-2})\,ds=(D_++D_-)/R.
$$
The associated transverse components use the same curvature budget.
In a fixed initial unit frame $n,m$, let
$k=H[n,m]/H[n,n]$ and let $B(s)$ be the positive Schur radius
of $m$ at $s$, as in the chord-gap derivation. Put
$A=\int_0^R p^{-2}$, $I(s)=\int_s^R p^{-2}$, $J(s)=A-I(s)$,
and $G=(\nabla f(Y)-\nabla f(X))^\top m$. Then
$$
 k(R)=2\int_0^R bB,\quad
 G=2\int_0^R bBI,\quad
 k(R)A-G=2\int_0^R bBJ.                                        \tag{4}
$$
A unit transverse vector at $Y$ is $(m-k(R)n)/B(R)$, so the
last expression relates the transverse gradient to the opposite
metric, up to division by $B(R)$ and sign.

Set $E=1-p_*'p'$, with the value at the switch immaterial. For
$s<c$ the deficit $p_*-p$ is $\int_0^s E$, and for $s>c$
it is $\int_s^R E$. Exchanging integrals gives
$$
 \int_0^R |s-c|\,b(s)^2\,ds \le M^3\mathcal A .
$$
Indeed $b^2\le2E$, while $p^{-2}-p_*^{-2}\ge 2(p_*-p)/M^3$.
For any bounded real weight $W$, (4) can use the common inequality
$$
 \left|\int W b\right|\le
 \int_{|s-c|<d}|W(s)|ds+
 \sqrt{M^3\mathcal A\int_{|s-c|\ge d}\frac{W(s)^2}{|s-c|}\,ds}
 \quad(0<d<R).                                                \tag{5}
$$
Each expression in (4) is therefore
$O(\sqrt{\mathcal A\log(1/\mathcal A)})$ as $\mathcal A\downarrow0$
at fixed geometry and with bounded state factors. Use $d=\sqrt{\mathcal A}$
for sufficiently small positive loss, and bound the outer integral
of $1/|s-c|$ by $2\log(R/d)$. At zero loss the profile is exactly the
envelope and $b=0$. If the switch is an endpoint, the Lipschitz
condition forces the entire scalar profile.

For an interior switch the order in (5) is sharp for local isolated
chords. Choose a fixed small neighborhood symmetric about the
switch, and a smooth even $b\ge0$ equal to
$\tau/|s-c|$ for $2\tau\le |s-c|\le d_0$, vanishing outside that
neighborhood, and equal to one at $c$. Use an odd smooth angle
about $c$ so the harmonic cubic has $u=-p'$,
$c_{\rm cubic}=-u$, $d_{\rm cubic}=-b$, and $p'^2+b^2=1$, with
$p'>0$ on the left. The angle extends smoothly from the
outer arcs of the unit semicircle and near the center has
$p'$ odd and $b=\sqrt{1-p'^2}$. Multiply the cubic by
$1-\tau^3$ for strictness. Before scaling move the switch to
that of the envelope with terminal value $1+(P-1)/(1-\tau^3)$.
The antisymmetric modification has zero integral relative to
that envelope, so scaling restores $P$ exactly. The shift is
$O(\tau^3)$ and the reciprocal curvature remains uniformly
positive. On the middle annuli, $1-|p'|$ is comparable to
$\tau^2/|s-c|^2$. The weighted curvature surplus is
$\mathcal A\asymp\tau^2\log(1/\tau)$. In (4), $B,I,J$
are bounded below by positive constants on the support, so
each transport is of order $\tau\log(1/\tau)$.
The smooth compatible jets have a standard self-concordant
realization on an open convex tube by the
[local construction](local-control.md). This sharp order concerns
isolated chords with fixed endpoint axial curvature.

    python3 checks/check_diagonal_interpolation.py
