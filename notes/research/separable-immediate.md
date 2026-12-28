# A finite scalar profile reduction for an immediate failure

Assume the function is affinely separable with positive
coordinate curvatures, on an open convex domain on which
the two exact Newton steps in question attain their minima.
Normalize each coordinate independently so the start is zero,
its curvature is one and its gradient is $-a_i\le0$.
Coordinates with $a_i=0$ remain stationary for both steps.

**Theorem.** An immediate increase of the exact Newton
decreases in the attained affinely separable class gives a
closed, smooth, affinely separable counterexample at the
same initial decrement. The same assertion holds for
a sum of an affine function and finitely many scalar
standard self-concordant functions of linear forms, with the
same forms in the replacement. More precisely, before smoothing,
one can decrease the first search loss and increase the
second loss at every fixed trial time while preserving the
first endpoint and both Newton directions. The replacement
in each coordinate has only three reciprocal-curvature
pieces between the two first-iterate coordinates, with
slopes $-1,+1,-1$. It uses least scalar curvature on the two
unvisited exterior portions through the second trial point.
Thus the infimum decrement admitting an immediate failure
is the same for the attained and the closed classes, separately
for each choice of the affine forms.

## The first segment

In one coordinate let $T=s_1 a>0$ be its first displacement,
where $s_1>0$ is the common first time. Put
$p=f_i''{}^{-1/2}$, $p(0)=1$, $P=p(T)$ and
$M=\int_0^T p(u)^{-2}du$. The endpoint envelopes are
$$
 L(s)=\max(1-s,P-T+s),\qquad U(s)=\min(1+s,P+T-s).
$$
Clip $s+k$ to $[L(s),U(s)]$, with $k\in[P-T,1]$. This
produces a nondecreasing family in $k$, from the lower
envelope to the upper envelope. Choose $k$ with the same
positive curvature mass $M$. If the lower envelope has a
nonpositive part, use only the positive members of the
family. The first nonpositive limit has infinite mass, by
the Lipschitz bound at a zero and Fatou's lemma. The
intermediate value argument is unchanged. If the envelopes
coincide, use that affine profile directly.

The clipped profile has breakpoints $(1-k)/2$ and
$(P+T-k)/2$ and successive slopes $-1,+1,-1$, with zero
length pieces allowed. Indeed $P-T+s\le s+k\le1+s$
and $1-s\le P+T-s$. Denote the clipped curvature by $H_c$
and the original by $H$. Since $p(s)-(s+k)$ is
nonincreasing, $H-H_c$ is nonpositive before a single
sign crossing and nonnegative after it. Equal total mass
then gives every prefix inequality
$$
 \int_0^u H_c(s)\,ds\ \ge\ \int_0^u H(s)\,ds,\qquad 0\le u\le T .
$$
The argument is the clipped scalar interpolation from
[the earlier cost bound](reverse-domain.md), an instance
of the scalar extremal interpolation framework of
[Rubbens et al.](https://arxiv.org/abs/2506.22764). Here the same
prefix order controls both ray losses. In fact first loss
is $aT-\int_0^T(T-u)H(u)\,du$, so this loss decreases.
Both $g_1=M-a$ and the first-endpoint curvature $P^{-2}$
are preserved.

## The second ray

For a second trial coordinate $Y\in[0,T]$ the nonlinear
remainder based at $T$ is $\int_Y^T(u-Y)H(u)\,du$.
The weight $(u-Y)_+$ increases, so this remainder decreases
under the prefix order. For $Y<0$ the same argument applies
on $[0,T]$, while on the left use $p_c(u)=1-u$, the maximal
allowed reciprocal from the start. For $Y>T$ use
$p_c(u)=P+u-T$, the maximal reciprocal from the first
endpoint. They minimize the additional nonnegative
curvature remainder outside the original first segment.
The linear change based at $T$ is fixed since $g_1$ is
fixed. Thus the second trial decrease increases in all
three cases.

Doing this in every coordinate preserves the two Newton
directions. It preserves the first minimizing time because
its stationarity equation is $\sum_i a_i g_{1,i}=0$.
Use the original second minimizing time as a trial. Its
strict margin is preserved or improved.

## Closing and smoothing

On either exterior ray cap the reciprocal curvature by a
large constant beyond the coordinate values needed for the
two steps. The profile remains positive, Lipschitz, bounded
above and bounded away from zero. Smooth by convolution on
the line, subtract its new value at zero minus one, and
integrate twice with the original starting derivative.
The positive lower bound survives for sufficiently small
smoothing. The smoothed reciprocals are at most 1-Lipschitz
and bounded above, so each function is standard self-concordant,
has curvature bounded below by a positive constant, and is
coercive. The sum is standard self-concordant because the
sum of the $3/2$ powers of nonnegative curvatures is bounded
by the $3/2$ power of their sum. The whole domain is
$\mathbb R^d$. All global and ray minima are attained.

On compact sets the smoothed functions, gradients and
Hessians converge to the piecewise profiles. The first
exact minimizing time converges to the unsmoothed
stationary time by its strict one-dimensional curvature
and opposite derivative signs at any surrounding times.
The second Newton direction and the value at the fixed
second trial therefore converge too. Consequently a strict
violation transfers to the smooth closed function. The
normalization preserves the initial decrement exactly.
This reduction concerns immediate comparisons and does
not assume that a later search preserves the initial
decrement.

## Arbitrary affine slices

Write the objective as an affine term plus $\sum_i f_i(\ell_i(x))$
with scalar affine forms $\ell_i$. Use the same normalization on
each scalar interval about $\ell_i(X_0)$, choosing its sign so
the first Newton direction has nonnegative coordinate speed
$a_i$. The scalar starting derivative need no longer equal
$-a_i$. Keep it fixed, which preserves the linear term of each
cost comparison. The first displacement is still $s_1a_i$.
If a speed is zero, the first coordinate has not moved.
Use the pointwise least curvature $p(u)=1+|u|$ about that
coordinate for the second trial, preserving the gradient and
curvature at zero. This does not assume its second speed is zero.

Preserving each scalar gradient and Hessian at the start and
first endpoint preserves the full gradient and Hessian there
by summation with the same affine forms. This preserves both
restricted Newton directions, regardless of linear dependencies
among those forms. After smoothing the full Hessian is
uniformly positive definite: its quadratic form is bounded
below by a positive weighted sum of squared linear forms,
which is positive definite because the original Hessian was.
The affine term does not affect strong convexity or the
differential inequality. The closure argument now applies
on the full original variable space. This includes affine
slices of scalar sums, while a general noncommuting matrix
logarithm need not have such a representation on the two
search rays.
