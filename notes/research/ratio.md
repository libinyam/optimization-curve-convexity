# The sharp fourth-order ratio of consecutive decreases

Independent research under the [Newton assumptions](README.md).

**Theorem.** For dimension at least two, let $R_{\rm att}(\lambda)$ and
$R_{\rm cl}(\lambda)$ be the suprema of $\delta_1/\delta_0$ for
exact Newton search at prescribed initial decrement $\lambda$,
with an attained minimum and all searches attained, respectively
without and with the closedness requirement. Then
$$
 \begin{aligned}
 R_{\rm att}(\lambda)
 &=\lambda^2+\left(\frac5{24}+\frac14\log\frac43\right)\lambda^4
     +o(\lambda^4),\\
 R_{\rm cl}(\lambda)&=\lambda^2-\Theta(\lambda^3)
 \qquad(\lambda\downarrow0).
 \end{aligned}
$$
For the upper estimates only two searches are needed, with
closedness still imposed for the closed upper estimate. In particular a bound
on the next decrement alone would miss part of the fourth-order
calculation for attained searches. Under the global minimum
assumption the corresponding supremum of $r_1/r_0$ has the same
closed estimate. For attained searches it equals
$\lambda^2+(5/24+\log(4/3)/4-1)\lambda^4+o(\lambda^4)$.

**Proof.** Use [the decrement estimates](decrement-order.md) and [the parabolic comparison](attained-order.md), retaining the notation of (O) and (P).
Write $q=\delta_0$, $z=z_{\rm end}$ and $l=\log(1/\lambda)$.
The arc integral for the first decrease gives
$$
 q=\int_0^\lambda\frac{a}{1+ua}\,da
 =\lambda^2/2+O(\lambda^2\sqrt N),
 \qquad \delta_1=z^2/2+O(\lambda^6),
$$
by Cauchy--Schwarz and the scalar bounds. Using
$z\le\lambda^2-N+O(\lambda^4 l)$, it suffices for the attained
upper bound to consider $N=O(\lambda^4 l)$. Indeed if
$\delta_1\ge\lambda^2q$, then
$\lambda^2-z\le O(\lambda^2\sqrt N+\lambda^4)$, which gives this
estimate and $z=\lambda^2+O(\lambda^4 l)$.

For closed objectives we have $N\ge c_0\lambda^3$ and
$z\le\lambda^2-N/2$ for small $\lambda$. Hence
$\lambda^2 q-\delta_1\ge \lambda^2 N/4-O(\lambda^4\sqrt N+\lambda^6)$
which is at least a positive constant times $\lambda^5$.
The matching order follows from the closed construction in [the decrement estimates](decrement-order.md)
with $N=O(\lambda^3)$.

## A family of feasible parabolas

Use initial coordinates as in [the parabolic comparison](attained-order.md). Put $H_{xx}(x,0)=1+h(x)$.
Then $h(0)=0$, $h=O(\lambda^2 l)$, and exactly
$$
 \lambda=L+\int_0^L h\,dx,\qquad
 q=L^2/2+\int_0^L x h\,dx. \tag{Q}
$$
The vertical depth $v=V/B$ of the second endpoint $Y$ is
$L^2+O(\lambda^4 l)$ since
$z/(1+z)\le V\le z/(1-z)$ by integrating the scalar curvature
bounds to stationarity. Its horizontal coordinate is
$L+2L^3+O(\lambda^4 l)$. Fix
$$
 b_* = \sqrt3/2,\quad x_*=(1-b_*)L,\quad
 S(x)=\frac{\kappa p}{2 b_*^2}(x-x_*)_+^2,
 \quad 0\le p\le2,\quad \kappa=1-C\lambda^2 l.
$$
Use uniform averaging in $p$, denoted by brackets. For a sufficiently
large absolute $C$ all $(x,-S(x))$ with $0\le x\le L$ belong to
the triangle: $S(x)/x$ increases to at most $\kappa L$, below the
absolute slope of the edge from zero to $Y$. Write
$K=S'$, $J=S''$, taking piecewise derivatives, and
$D=(1,-K)$, $W=(0,1)$. Define $A=H[D,D]$ and $g=f_y$ along the
curve. These functions now depend on $p$.

Integrating vertically at $x=L$ and then correcting to $Y$ yields
$$
 \delta_1=\kappa L^2\langle g(L)\rangle+2L^6+o(L^6). \tag{R}
$$
In fact at $(L,-\kappa L^2)$ the horizontal derivative is
$-2L^3+O(\lambda^4 l)$ by integration of $H_{xy}$ and the vertical
one is $O(\lambda^4 l)$. Taylor expansion to $Y$ adds
$2L^6+o(L^6)$ to the decrease, since the horizontal displacement
is $2L^3+O(\lambda^4 l)$ and the Hessian is $I+O(\lambda)$.
Only the feasible connecting segment is used.

## Hessian estimates averaged over the curves

In the next two displays $\simeq$ means that the average over $p$
of the integral of the absolute error over $0\le x\le L$ is
$o(L^3)$. We claim
$$
 \begin{aligned}
 H_{xx}(x,-S)&\simeq 1+h-2S,\\
 H_{yy}(x,-S)&\simeq 1+4x^2-h+2S,\\
 A&\simeq 1+h-2S-4Kx+K^2.
 \end{aligned} \tag{SH}
$$
First, on the original line
$\log\det H=2\int (u+c)\,d\ell$ from the initial point.
Its absolute integral in $x$ is $O(N)$ by interchanging the
integrals: remaining horizontal length is bounded by a constant
times $a$, and $|u+c|\le2n$. This gives the second formula at depth
zero using $H_{xy}=2x+O(\lambda^2 l)$. For the shift, along each
curve
$$
 \frac{d}{dx} H_{xy}(x,-S)=2T_{xxy}-2K T_{xyy}.
$$
Integrating and using $H_{xy}(L,-S(L))=2L+O(\lambda^2 l)$ gives
$\int_0^L T_{xxy}\,dx=L+O(\lambda^2 l)$ uniformly in $p$.
The fixed-coordinate bound $T_{xxy}\le1+O(\lambda)$ implies
$\int_0^L |1-T_{xxy}|\,dx=o(L)$. Also
$\int_0^L |1+T_{yyy}|\,dx=o(L)$ uniformly. Indeed the Hessians
converge uniformly to $I$, the tensors are bounded, and any limiting
admissible tensor with $T_{xxy}=1$ has
$T_{xxx}=T_{xyy}=0$ by contraction, then $T_{yyy}=-1$ by the
saturated completion in [the saturation theorem](saturated-arc.md). Compactness away from this unique
value proves the integral statement. Integrating both estimates in
$p$ bounds the errors of the vertical Hessian integrals by
$o(L)O(L^2)$. This proves (SH). We also have
$H[D,W]=2x-K+O(\lambda^2 l)$ uniformly.

## A linear estimate along each parabola

For any real scalar $v_0$ the same square as in (P) now gives
$$
 g''\le A^2+(1-J)H_{yy}
 -2v_0\big(A'/2+(J-1)H[D,W]\big)+A v_0^2. \tag{T}
$$
In fact the parenthesis is $(T[D,D,\cdot]-HW)[D]$.
Let $t=(L-x)/L$ and define
$$
 F(t)=\begin{cases}
 4/\sqrt3-3t,&0\le t\le b_*,\\
 1/(2t)-t,& b_*\le t\le1.
 \end{cases}
 \qquad U=L F(t),\qquad v_0=U-2x-2K.
$$
The test is continuous and piecewise smooth, with $v_0=O(L)$ and
$v_0'=O(1)$. Integrate (T) against $L-x$ to bound $g(L)$, using
$g(0)=g'(0)=0$. Under this integration and averaging, (SH) may be
used also in the term containing $A'$: integrate by parts against
$(L-x)v_0$ whose derivative is $O(L)$, with no boundary contribution
from the error since $A(0)=1$. Thus the resulting error is $o(L^4)$.
The replacement of $H[D,W]$ incurs $O(L^5 l)$ in the integral,
since $(L-x)v_0=O(L^2)$, $J$ is bounded and the integration
interval has length $L$. Products of two $O(L^2 l)$ perturbations
of unit quantities incur at most $O(L^6 l^2)$ under the weight
$L-x$. Both are $o(L^4)$. In particular the parenthesis in (T) becomes
$h'/2-2x-2K$ under this test. The integrand on the right simplifies to
$$
 \begin{aligned}
 &2-J-2(1+J)S-16Kx-2K^2-4Jx^2\\
 &\qquad +(1+J)h+2(x+K)h'+U^2-Uh'.
 \end{aligned} \tag{U}
$$

The mean integral of $2-J$ against $L-x$ is
$L^2-\kappa L^2/2$. Multiplying by $\kappa L^2$ in (R)
gives $L^4/2+o(L^6)$, since the error is quadratic in $1-\kappa$.
Elsewhere we may set $\kappa=1$ in the averaged formula, with
$o(L^6)$ error in (R). For $h'$ this follows by integration by
parts as above. From (Q),
$$
 \lambda^2 q=L^4/2+L^2\int_0^L(L+x)h(x)\,dx+o(L^6).
$$
Upon subtraction the entire $h,h'$ contribution cancels. Indeed
$$
 \begin{aligned}
 &(L-x)\big[2(x+\langle K\rangle)-U\big]\\
 &\quad+\int_x^L\big[(L-y)(1+\langle J(y)\rangle)-(L+y)\big]dy=0
 \end{aligned}
$$
on each piece. This is how the two pieces of $F$ arise.
Finally the constant terms in (U) beyond $2-J$, with the horizontal
correction in (R), give
$$
 2L^4+\int_0^L (L-x)\langle-2(1+J)S-16Kx-2K^2-4Jx^2\rangle dx
 =\frac{3b_*^2-4}{12}L^4.
$$
Combining the estimates gives
$$
 \begin{aligned}
 \frac{\delta_1-\lambda^2 q}{L^6}
 &\le \frac{3b_*^2-4}{12}+\int_0^1 t F(t)^2\,dt+o(1)\\
 &=\frac5{48}+\frac18\log(4/3)+o(1).
 \end{aligned}
$$
This proves the required upper bound since $q\sim L^2/2$.
The cancellations and integrals are checked symbolically in [the checker](../../checks/check_decrease_ratio.py).

## Matching examples on thin convex domains

Extend $F$ just beyond $[0,1]$ by the same formulas and convolve with
a smooth approximate identity. Fix a sufficiently narrow smoothing
and call the result $F_0$. Thus $F_0'\ge-3$ and the smooth profiles
converge uniformly to $F$. On the first segment use the control
$$
 u=\lambda F_0(a/\lambda),\quad
 b=\sqrt{(1-\lambda^{5/2})^2-u^2},\quad c=-u,\quad d=-b.
$$
Use the transverse quartic extension of [the parabolic comparison](attained-order.md).
We verify its strictness on the rectangle
$$
 -4\lambda^2<x<L+4\lambda^2,\qquad -4\lambda^2<y<\lambda^3.
$$
On the line put $k=-F_0'(a/\lambda)\le3$.
As before the derivatives of the moving entries in forward arc
length are $(k,0,-k,0)+O(\lambda)$. Thus in fixed coordinates
the five entries of $Q=D^4 f/2$ in order from horizontal to vertical
are $(k,0,4-k,0,3)+O(\lambda)$, since the frame differs from the
identity by $O(\lambda)$. The vertical derivative of the gap
$T[v^3]-H[v^2]^{3/2}$ at a positive harmonic maximum of unit line
norm equals
$$
 3(3-k)v_x^2v_y+O(\lambda).
$$
In the limiting orientation the three maxima are
$(0,-1)$ and $(\pm\sqrt3/2,1/2)$, so this derivative is bounded
below by $-O(\lambda)$. This one-sided bound suffices on the deeper,
negative side of the rectangle. At distance $d_0$ from a maximum
use $-O(\lambda+d_0)$, while on the positive side a bounded
derivative suffices.

For clarity, derivatives of the smoothed profile need not stay
uniformly bounded in the physical line parameter. At fixed smoothing,
the line tensor and Hessian have derivatives of order $j\ge1$
bounded by $O(\lambda^{1-j})$ for each needed order. This follows
by rescaling the horizontal coordinate by $\lambda$ in the line
equations: the rescaled $a/\lambda$ has bounded derivatives and the
frame, Hessian and cubic differ from their limiting constants by
$O(\lambda)$ with the same bounds after any fixed positive number
of rescaled derivatives. Differentiating the transverse polynomial
therefore gives fifth derivatives $O(1/\lambda)$ in this rectangle.
Indeed the line coefficients through order three are compatible
jets, and each extra factor of $y$ is $O(\lambda^2)$.
Thus the second-order error of the vertical test is $O(\lambda^3)$.
The line slack $\lambda^{5/2}+c_0 d_0^2$ dominates all errors, as
in [the parabolic comparison](attained-order.md). Positive Hessian holds throughout. The sublevel of
$E$ is compact inside this rectangle: on the positive side use the
positive vertical gradient at $E$ and convexity, and on the three
other edges use the same quadratic lower bound as for the circle
in [the parabolic comparison](attained-order.md). Hence the trajectory and minimum exist.

The next ray is asymptotically vertical downwards, so its normalized
half third derivative tends uniformly to $1$ in the forward direction
over the step of length $O(\lambda^2)$. Consequently
$\delta_1=z^2/2-z^3/3+o(\lambda^6)$ by Taylor expansion at the
stationary ray length $z+O(z^2)$. Equations (O) and (Q), or the
clock integral for $q$, give
$$
 \frac{\delta_1-\lambda^2 q}{\lambda^6}
 =\int_0^1\big[(1-2t^2)F_0(t)-t F_0(t)^2\big]dt-1/3+o(1).
$$
First take $\lambda\downarrow0$, then let the smoothing width
decrease to zero. At $F_0=F$ the expression without the remainder
equals $5/48+\log(4/3)/8$, matching the upper bound.

Finally $\lambda_1=O(\lambda^2)$ and $\lambda_2=O(\lambda^4)$
uniformly by the one-step estimate. Thus $r_2=O(\lambda^8)$, and
with $R=\delta_1/\delta_0$ we have
$r_1/r_0=R/(1+R)+O(\lambda^6)$. The transformation is increasing,
so it passes to the supremum with the same uniform error.
