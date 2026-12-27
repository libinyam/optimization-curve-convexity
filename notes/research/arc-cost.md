# Sharp ray lengths and curvature ratio at a fixed ray cost

Consider a remaining exact Newton ray segment with local axial
decrement $0<a<1$. In its initial unit axial coordinate let $T$ be the
endpoint, $h$ the line curvature with $h(0)=1$, and
$\rho=h(T)^{-1/2}$. Write $L=\int_0^T\sqrt h$ and let
$$
 Q=\int_0^T t h(t)\,dt,\qquad
 \Delta=Q-\omega(a),\qquad
 D(x)=\log\frac{1+x}{1-x}-2x.
$$
Here $Q$ is the remaining objective decrease. Then
$0\le\Delta\le D(a)$. Define $\xi,\zeta\in[0,a]$ by
$D(\xi)=\Delta$ and $D(a)-D(\zeta)=\Delta$. The following triples
are the simultaneous sharp lower and upper limits:
$$
 \begin{aligned}
 T_{\min}&=\frac{a-2\zeta^2/(1+\zeta)}{1-a},
 & T_{\max}&=\frac{a+2\xi^2/(1-\xi)}{1+a},\\
 L_{\min}&=\log\frac{(1+a)(1-\zeta^2)}{1-a^2},
 &\rho_{\min}&=\frac{1-\zeta}{(1-a)(1+\zeta)},\\
 L_{\max}&=\log\frac{1+a}{1-\xi^2},
 &\rho_{\max}&=\frac{1+\xi}{(1+a)(1-\xi)}.
 \end{aligned}
$$
Sharpness holds in the closure of the data from closed $C^3$
one-dimensional objectives with attained exact searches. The necessary
bounds also apply on open restrictions containing the complete ray.

## Proof and joint support function

Use $s\in[0,a]$ for the axial decrement, decreasing to zero along
the actual search. With $u=\tfrac12 D^3f[e,e,e]$ in the unit frame,
$|u|\le1$ and the intrinsic length derivative in the backward clock
is $1/(1+s u)$. Set
$$
 B(s)=\frac{1}{1+s u(s)}-\frac{1}{1+s},\qquad
 0\le B(s)\le W(s):=\frac{2s}{1-s^2}.
$$
The remaining decrease, intrinsic length and terminal tangent scale
have identities
$$
 \Delta=\int_0^a s B(s)\,ds,\qquad
 L-\log(1+a)=\int_0^a B(s)\,ds,\qquad
 \log[(1+a)\rho]=\int_0^a\frac{B(s)}s\,ds .
$$
The third identity follows by integrating
$(\log p)'_s=u/(1+s u)$ from $a$ to zero, where the reciprocal square
root curvature is normalized by $p(a)=1$. The weights $1/s$
and $1/s^2$ relative to the cost measure $sB(s)\,ds$ both decrease.
With the cost fixed, they maximize at $B=W$ on $[0,\xi]$ and
minimize at $B=W$ on $[\zeta,a]$, with $B=0$ elsewhere. For example,
subtract the value of the weight at the switch. The difference
between the competing controls has the opposite sign on both
intervals, proving the comparison. Integrating gives the formulas.

The maximizing control has $u=1$ before the switch in forward
motion and $u=-1$ after it, so the reciprocal curvature in
affine coordinates has slopes $-1,+1$. In the backward clock
its affine speed is $1/(1+a)$ for $s\ge\xi$ and
$(1+\xi)/((1+a)(1-\xi))$ for $s\le\xi$. The minimizing control
has reversed slopes and speeds $1/(1-a)$ and
$(1-\zeta)/((1-a)(1+\zeta))$ on $s\ge\zeta$ and $s\le\zeta$.
This gives the two formulas for $T$.

To bound $T$ at fixed cost, hold an arbitrary feasible $T$ fixed.
It lies in $[a/(1+a),a/(1-a)]$, and each of the two
parametrizations covers that interval. Against the first
comparator of the same $T$, the actual reciprocal is above the
initial piece $1-t$, and its difference from the final piece of
slope $+1$ is nonincreasing. The curvature difference crosses
from negative to positive at most once. The integrals of both
curvatures equal $a$, so the first moment of the actual curvature
is at least the first comparator's. Against the other comparator
the initial inequality and crossing are reversed, giving an
upper bound on that moment. Inverting the monotone comparisons
gives the displayed interval for $T$ at fixed cost. At either fixed-$T$
comparison, if $t_c$ separates the crossing signs, the absolute
first-moment difference equals $\int |t-t_c|\,|p^{-2}-p_*^{-2}|\,dt$
by equality of the gradient integrals. Therefore equality forces
identical continuous profiles, including when a piece has zero
length. See also the [bounds at fixed terminal scale](conditional-arc.md).

More generally the complete closed set of possible pairs
$(L-\log(1+a),\log[(1+a)\rho])$ is the linear image of
$0\le B\le W$, $\int sB=\Delta$. This follows from weak-star
compactness of $0\le\theta=B/W\le1$ and continuity of the three
integrals against integrable weights. In a support direction $(c,d)$
the maximizer is $W$ on
$$
 \{s\in(0,a): c/s+d/s^2>\nu\}
$$
and zero elsewhere. Choose $\nu$ to give cost $\Delta$. For a
nonzero support direction the level sets have zero measure, so
the weighted volume changes continuously from all the cost to zero.
The two trivial costs use $B=0$ and $B=W$. The support set is a
quadratic sign condition, giving at most two intervals and explicit
integrals across their endpoints.

For attainability of the closure write $B=W\theta$, where
$0\le\theta\le1$. Approximate $\theta$ in $L^1$ by smooth
$[0,1]$-valued controls. The three weights $sW,W,W/s$ are bounded
for the fixed $a<1$. If the cost is interior, mixing an approximation
with $\theta=0$ or $\theta=1$ by a factor tending to zero restores
the exact cost. The extreme costs already have constant controls.
The resulting
$$
 u(s)=\frac{1-2\theta(s)-s}{1+(2\theta(s)-1)s}
$$
is smooth on $[0,a]$. Solve $p'_s=p u/(1+s u)$, $p(a)=1$,
and use the affine coordinate defined by $dt/ds=-p/(1+s u)$ and
$t(a)=0$. It gives $p'_t=-u$, $f''=p^{-2}>0$ and
$f'_t=-s/p$, so the prescribed search endpoint is stationary.
Extend $p$ affinely from both endpoints with their existing
first derivatives on the maximal interval where $p>0$. This is
$C^1$ and $1$-Lipschitz. Integrating $p^{-2}$ gives a $C^3$
standard self-concordant objective, and any finite domain
endpoint, where the affine extension reaches zero, has logarithmic
blow-up. Strict convexity gives the global and ray minimum at the
stationary point. The moments converge to the chosen control.

## A rational comparison for the reverse ray

For any $b\in[0,a]$ with $D(b)\ge\Delta$, the formulas give
$e^L\le (1+a)/(1-b^2)$,
$\rho\le (1+b)/((1+a)(1-b))$ and
$T\le[a+2b^2/(1-b)]/(1+a)$. In particular a first-comparison
failure in a band $q\le q_h$ satisfies
$\Delta\le q_h-\omega(\lambda)$ since the accumulated decrease
is at least $\omega(\lambda)-\omega(a)$. Rational upper $b$
values follow from one-sided logarithm bounds. Replace
$(1-a)^{-1}$ by $(1+a)/(1-b^2)$ in the bounds for $V_1/V$ and
$(1+R)/(1+V_1)$ whenever $b\le a$. This retains the full ray
geometry and can be used in either Dikin comparison.

There is also a cost-weighted signed gradient bound. In the
same backward clock, let $V(s)$ be the transverse radius and
$z(s)$ the transverse gradient. Then
$$
 |z_1 V_1-zV|^2\le 8\Delta\int_0^a V(s)^2\,ds .
$$
Indeed signed gradient transport has integral
$2\int_0^a s b(s)V(s)/(1+s u(s))\,ds$, where here $b(s)$
is the mixed cubic coefficient. Cauchy--Schwarz uses
$\Delta=\int s^2(1-u)/((1+s)(1+s u))$ and
$b^2\le (1-u)(1+u)$. The second factor is bounded by
$\int V(s)^2(1+s)(1+u)/(1+s u)\,ds\le2\int V(s)^2\,ds$.

## Displacement in a small-defect motion box

Write $\tau=a/(1+a)$, $F=1-u$, and $A=(1+a)^2\Delta$.
The defect identity gives $\int_0^a s^2F\,ds\le A$. Put
$f=(12A)^{1/3}$, $m=\sqrt{fA}$ and $b_*=(11A)^{1/3}$.
Then
$$
 \int F\le f,\qquad \int sF\le m,\qquad \int |b|\le b_* .
$$
For the first inequality, at fixed mass the least second moment
of a density in $[0,2]$ fills an interval from zero. Cauchy--Schwarz
gives the second. For the third apply the half-line disk support
inequality of the [axial shear proof](axial-shear.md) with
$y=s^2/d_0^2$ and $E=F$. Optimizing $A/d_0^2+Cd_0$ gives
$(\int|b|)^3\le(27/4)C^2 A<11A$ if $A>0$.

In the backward decrement clock, set $S=(U-T)/V$. The frame
equations give
$$
 S'=\frac{(c-u)S+2b}{1+s u},\qquad
 (T-\tau)'=\frac{-u(T-\tau)}{1+s u}
      +\frac{(s+\tau)F}{(1+s)(1+s u)},
$$
where in the ODE $\tau=s/(1+s)$. Both differences start at zero.
The upper bounds $c-u\le F$ and $-u\le F$ give an integrating
factor at most $\exp(f/(1-a))$. Also
$$
 (1+s u)^{-1}\le1+\frac{sF}{1-a^2},\qquad
 \frac{(s+\tau)F}{(1+s)(1+s u)}\le\frac{2sF}{1-a}.
$$
So when $f<1-a$, rational exclusions may use
$$
 |S|\le\frac{2(b_*+m/(1-a^2))}{1-f/(1-a)},\qquad
 0\le T-\tau\le\frac{2m/(1-a)}{1-f/(1-a)}.
$$
There is an unconditional alternative. In intrinsic length,
$|\dot S|\le2\sqrt{1+S^2}$ by matrix contraction, since
$((u-c)/2)^2+b^2\le1$. Thus $|S|\le\sinh(2L)$.
For an upper bound $B_*\ge e^L$ this gives the rational multiplier
$(B_*^2-B_*^{-2})/2$ in the $U-T$ corridor.

A motion box with a failed first comparison has
$J>2q$ and $J=D_{\rm accrued}+aU+zV-\omega(R)$. This gives
a second upper bound on the defect:
$$
 \Delta< aU+Z(a)V-\omega(R)-q_{\rm lo}-\omega(a)
$$
where $Z$ bounds $z$ and the cost band has lower endpoint $q_{\rm lo}$.
The code takes the smaller of this bound and $q_h-\omega(\lambda)$.
It applies the small-defect test only where its hypotheses hold.
