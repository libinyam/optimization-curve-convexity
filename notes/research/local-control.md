# A strict gap between local control and closed objectives

Independent research under the [Newton assumptions](README.md).

**Theorem.** Fix $0<\lambda<1$. Compare two suprema of the next Newton
decrement at initial decrement $\lambda$, in any dimension at least
two or over all such dimensions. The local class requires only a
convex $C^3$ objective satisfying the self-concordance inequality
with positive Hessian on an open
convex neighborhood of the step segment. For exact search it requires
an attained stationary endpoint on the ray. No global minimizer or
later searches or boundary blow-up are required in this local class. The closed class
imposes boundary blow-up and an attained minimum.

For exact search the closed supremum is strictly below the local
supremum. For the prescribed step $X_+=X+\gamma d(X)$,
$0<\gamma\le1$, write $l=\gamma\lambda$ and
$P=1-(1-\lambda)(1+l)$. Either both suprema are $P$, or the closed
supremum is strictly below the local one. The strict gap holds in
particular when
$$
 C_0=(1+\lambda)(1-l)<1,\qquad 3+C_0-4\sqrt{C_0}\ge P,
$$
including every full Newton step $\gamma=1$ in this range of initial
decrements. The local values are sharp suprema of the control
problems below. The gaps are qualitative.

**Proof.** The prescribed-step control uses the cubic set of [Hildebrand, Sections 2 and 3](https://arxiv.org/pdf/2003.08650).
We distinguish its value for local objectives from its use as an
upper bound with boundary blow-up. Our proof does not rely on
a numerical solution or on a proposed global optimal synthesis.

## Reduction and realization

Restrict to the plane of the step direction and the Newton direction
at its endpoint, adding an arbitrary second axis if necessary.
Both decrements and the first step are unchanged. For closed functions
the slice has compact sublevels. Conversely quadratic lifting preserves
both data. Normalize the initial Hessian to the identity and take
the first coordinate along the Newton direction. In the moving frame
use the signed quantities $a=-g^\top e$, $z=g^\top w$. The control
$K=(u,b,c,d)$ belongs to the compact convex set
$$
 \mathcal P=\{K: |uv^3+3bv^2s+3cvs^2+ds^3|
 \le(v^2+s^2)^{3/2}\quad\text{for all }v,s\}.
$$
Here $d$ inside $K$ denotes the last cubic entry. Start at
$(a,z)=(\lambda,0)$. With arc length as time the dynamics are
$\dot a=-1-ua$, $\dot z=2ab-cz$. For exact search use time
$\tau=\lambda-a$ up to $\lambda$ and divide these velocities by
$1+ua$. For a prescribed step write $r$ for the remaining displacement
in the current metric. Then $\dot r=-1+ur$. Use time $\tau=l-r$
up to $l$ and divide by $1-ur$. The denominators are positive,
bounded away from zero. Maximize $z$ at the end in the exact case
by choice of transverse orientation, and $(a^2+z^2)/2$ in the
prescribed case, taking the square root of twice that value for the
decrement.

Allow all measurable controls in $\mathcal P$. Let $m$ be the
reciprocal denominator and $k=mK$. At each time the constraints
are $k\in m\mathcal P$, $m>0$ and either $m+a k_u=1$ for
exact search or $m-r k_u=1$ for prescribed steps. In these constraints
$a$ or $r$, respectively, is prescribed by time. Thus the lifted
controls range over uniformly bounded closed convex sets, with $m$
bounded below. The equations are linear in the lifted controls. They
include the frame, position and jet equations
$$
 \dot e=-ue,\quad \dot w=-2be-cw,\quad
 \dot X=e,\quad \dot g=He,\quad \dot f=-a
$$
before multiplying by $m$. The Hessian is given by orthonormality
of the two frame columns. It satisfies $\dot H=2T[e,\cdot,\cdot]$.
Fix the initial additive constant to zero.

These systems are compact in the following sense. Frame and inverse
frame satisfy linear equations with bounded coefficients, giving
uniform bounds and equicontinuity on the fixed interval. The other
variables then have the same properties. Pass to a subsequence with
uniformly converging states and weak-star converging lifted controls
in $L^\infty$. The constraints pass to the limit by the linear
equalities and the supporting half-spaces of $\mathcal P$ (a countable
dense set of directions suffices). The integral equations pass by
uniform convergence of the state factors. This proves existence of
a maximizing control. The first Euclidean coordinate has derivative
bounded above and away from zero, so convergence of line data holds
also in that coordinate on compact interior intervals.

For the converse approximate any control in $L^1$ by smooth controls
strictly inside $\mathcal P$, by extension by zero, convolution and
multiplication by factors tending to one from below. The denominators
stay bounded away from zero and the trajectories converge uniformly
by the integral equations and Gronwall's inequality. For each smooth
control the frame construction supplies smooth compatible jets on
the horizontal segment. In the prescribed case the identity of $r$
with remaining distance follows also by differentiating $X+re$,
which is constant. Extend the data slightly beyond the endpoints.
With $x$ the horizontal coordinate, a realizing function is
$$
 f_0(x)+g_y(x)y+\tfrac12 H_{yy}(x)y^2+\tfrac13 T_{yyy}(x)y^3.
$$
The equations ensure the correct mixed derivatives through order
three. Strictness and compactness give a convex open tube with positive
Hessian and strict self-concordance. In the exact case the zero
longitudinal derivative makes the endpoint the unique ray minimizer.
This proves equality of the local supremum with the control value.

## Why a transverse optimum leaves a strict gap

For exact search the optimum is positive, for example by taking a
small positive constant $b$ with $u=c=0$ and $d=-b$.
For prescribed steps first suppose every maximizing control ends with
$z\ne0$. Choose signs so the terminal transverse adjoint is positive.
In either case, on writing the state as $(a,z)$ for prescribed steps
and $z$ alone for exact search, let $p$ be the adjoint for the
maximized terminal objective. Thus $p'=-F_y^\top p$ for state
velocity $F$ and state $y$, with terminal value the objective gradient.
The transverse component $p_2$ is strictly positive throughout since
$p_2'=mc p_2$. Almost everywhere the control maximizes
$$
 \frac{p_1(-1-ua)+p_2(2ab-cz)}{1-ur}
 \quad\text{or}\quad
 \frac{p_2(2ab-cz)}{1+ua}
$$
for prescribed or exact steps respectively. For completeness,
interpolate the lifted control towards any other feasible one,
differentiate the state equation at zero interpolation weight and
integrate against $p$. The terminal variation is the integral of
the difference of the two Hamiltonians and is nonpositive.
Taking variations on arbitrary measurable sets towards a countable
dense family of constant original controls gives the assertion.

At any time subtract the maximizing value times the denominator
from the numerator. Maximization is now linear in the symmetric
contraction with entries $(u,b,c)$. Its coefficient matrix initially
has off-diagonal entry $\lambda p_2\ne0$ and lower right entry zero.
It is therefore indefinite and remains so on a nontrivial initial
interval by continuity of the maximized value. For an indefinite
matrix the unique maximizer over symmetric contractions is its sign
matrix, a trace-zero reflection, as is seen in its eigenbasis.
This reflection belongs to the projected cubic set, by taking $d=-b$,
and that completion is unique. Hence it also maximizes over
$\mathcal P$. This maximizing control has a smooth representative
on a shorter interval. Indeed the sign matrix is smooth there and
the equation setting the maximized numerator minus value times
denominator to zero has strictly negative derivative in the value
(the negative optimal denominator). The implicit function theorem and
the state and adjoint equations give smoothness.

If closed objectives approached the local value, the compactness
argument would give a maximizing control whose line data on this
interval are uniform limits of closed jets. Those data have a smooth
saturated cubic, forbidden by [the saturated-arc obstruction](saturated-arc.md). This proves strictness whenever
the optimizer must be transverse, including exact search.

## A transverse improvement over a scalar switch

For prescribed steps the longitudinal evolution is independent of
$z$. Its velocity has derivative $-(a+r)/(1-ur)^2$ in $u$.
Thus the greatest terminal $a$ is $P$, using $u=-1$ throughout.
Indeed $(1-a)(1+r)$ stays constant and $a$ stays positive.
This value is attained on the closed scalar function
$(1-\lambda)x-\log(1+x)$ at start zero, with a quadratic lift.
Consequently if the local value exceeds $P$ it remains to check
that no longitudinal maximizer with negative endpoint can achieve it.

The least terminal $a$ uses $u=1$ while $a+r>0$, then $u=-1$
after crossing zero in $a+r$, by scalar comparison. On the first
piece $(1+a)(1-r)=C_0$. If $C_0\ge1$ the endpoint is nonnegative.
Otherwise the switch occurs at $r_s=1-\sqrt{C_0}>0$ and the
terminal value is $-(2r_s+r_s^2)$. These are the scalar branches
in [Hildebrand, Sections 2 and 3](https://arxiv.org/pdf/2003.08650).

There is always a strict transverse improvement on the magnitude
of this switched negative endpoint. Measure time $t$ after the switch
in the prescribed clock. On $\epsilon\le t\le R$ in a fixed short
post-switch interval take
$$
 b=\epsilon/t,\quad u=-\sqrt{1-b^2},\quad c=-u,\quad d=-b.
$$
Use the original scalar controls elsewhere, with $b=0$.
The longitudinal trajectory changes at the end by at most
$O(\int_\epsilon^R t b^2 dt)=O(\epsilon^2\log(R/\epsilon))$.
Indeed on the original arc $|a+r|=O(t)$, $1+u\le b^2$ on the
modified interval, and the dependence on $a$ is uniformly Lipschitz,
so the derivative formula and Gronwall give this estimate uniformly.
On a sufficiently short such interval $a$ stays below $-r_s/2$.
Integrating the linear equation for $z$ then gives a terminal magnitude
at least $c_1\epsilon\log(R/\epsilon)$ with $c_1>0$ independent of
$\epsilon$. The gain in its square dominates the longitudinal loss.
Thus if the switched magnitude is at least $P$, every optimizer is
transverse. For a full step the switched magnitude exceeds $P=\lambda^2$
by $2(1-\sqrt{1-\lambda^2})^2$. This proves the claims.

The one-step local class here is larger than the class requiring an
attained global minimum and a complete trajectory. This comparison
does not identify the latter class's optimal next decrement or the
optimal threshold for monotone decreases.
