# Exact Newton decrease monotonicity up to 0.95 for affine slices

**Theorem.** Under the attained-minimum and attained exact-search
assumptions, suppose the objective is a finite sum of an affine term
and terms of the three types in [the affine-slice theorem](slices.md).
These are scalar standard self-concordant functions of affine forms,
weighted logarithms of positive definite affine pencils, and weighted
hyperbolic logarithmic barriers. The logarithmic weights are at least
one. Assume a positive definite full Hessian. Then
$$
 \lambda_N\le0.95\quad\Longrightarrow\quad
 \delta_{j+1}\le\delta_j\qquad(j\ge N).
$$
The result is uniform over the number of summands, the dimension,
and the affine forms. It holds on open convex restrictions where the
required minima are attained. It improves the decrease-monotonicity
consequence of the sharp residual-halving theorem. It does not improve
the threshold for residual halving.

## Reducing both rays to one scalar sum

For scalar summands, restrict to the two rays and normalize each
scalar interval at the start. Orient it to have nonnegative
first Newton coordinate speed $p_i$. The first displacement on a
trial at time $s$ is then $s p_i$, and
$\sum_i p_i^2=\lambda^2$. In these normalized coordinates subtract
the scalar starting tangent. The original affine term restores
exactly the restriction of the product objective
$$
 F(u)=\sum_i [\,\phi_i(u_i)-p_i u_i\,],
 \qquad \phi_i(0)=\phi'_i(0)=0,\quad\phi_i''(0)=1.            \tag{1}
$$
Indeed $g_0=-H_0d_0$ and the contributions $p_i\,du_i$ add to
$H_0d_0$. The same identity holds on all directions in the plane.

For a matrix summand, normalize its pencil at the start and
diagonalize its first Newton increment. In that basis keep only the
diagonal entries of the second increment. The scalar diagonal
logarithms give exactly the value, gradient on the plane, and first
Hessian column all along the first ray. The last two follow from
the trace derivative formulas with a diagonal matrix and a diagonal
first increment. By Hadamard's inequality the diagonal objective
is a lower bound on the matrix objective at the second trial.
It preserves the first stationary endpoint. At this endpoint
the original second direction satisfies
$H_1[d_0,d_1]=-g_1[d_0]=0$. The diagonal objective keeps this
mixed entry and the directional derivative along the second ray.
Thus its second trial has at least the original decrease and its
displacement still satisfies precisely that orthogonality.
Different summands may use different diagonalizing bases.

For a hyperbolic logarithm apply the ternary Lax theorem as in
[the affine-slice argument](slices.md), now on the two search rays.
The determinant representation is positive definite along the
segments by continuity from the starting identity. The diagonal
logarithms have normalized curvature profiles satisfying scalar
standard self-concordance since the weight is at least one.
These reductions permit the original second exact iterate as a
trial. No exact minimizer for an intermediate diagonal model is
needed.

Use the three-piece replacement of
[the preceding theorem](separable-immediate.md) between the start
and the actual first endpoint, and use least curvature on the
two exterior portions. The scalar values and Hessians describe a
positive Lipschitz reciprocal curvature on the entire line. The
replacement reduces the first decrease, and improves the second
trial at its old direction, keeping the gradients and Hessians
at both ends of the first segment. The same curvature comparison
applies to a scalar term with zero first speed. In that case use
$1+|u|$ outside the start. It contributes neither to the first
decrease nor to the orthogonality below.

It therefore suffices to rule out a larger second trial decrease
in the resulting product (1), along any displacement $b$ from
$u_1=t p$ satisfying
$$
 h^\top b=0,\qquad h_i=p_i/P_i^2,\qquad
 P_i=\phi_i''(t p_i)^{-1/2}.                                \tag{2}
$$
Here $t$ is the common stationary first time. Every scalar minimum
$u_i^*$ of (1) exists when $\lambda<1$. The exterior reciprocal
curvatures imply that the derivative of $\phi_i$ ranges from $-1$
to at least one. For the right endpoint use
$\int_0^{t p_i}\phi_i''\ge1-1/P_i$. The usual scalar envelopes
give
$$
 \frac{p_i}{1+p_i}\le u_i^*\le\frac{p_i}{1-p_i}.
                                                               \tag{3}
$$

## Charging the effort to three gaps

Write $p=\max_i p_i$, $q=(\lambda^2-p^2)^{1/2}$, and denote by $m$
the scalar optimum coordinate of the largest term. Use $D(s)$
for the product decrease on the first ray at time $s$ and
$r=F(0)-F(u^*)$ for its product residual. Let $s\ge1$ with
$sq<1$ be a comparison time and put $E=A(p,s)+B(q,s)$ in the
notation of [the sharp halving proof](separable.md).

The checked outer and short-search cases use the same scalar
comparisons as that proof. For the only remaining case assume
$m\ge 2sp$, and put $\chi=p-(1-p)m\ge0$. Define
$$
 E_1=\omega_*(\chi),\qquad E_t=2(D(t)-D(s)),\qquad
 E_2=F(t p_{\mathrm{vec}}+b)-F(u^*),
$$
where $p_{\mathrm{vec}}=(p_i)_i$. The largest scalar's bound
by $A(p,s)$ loses at least $E_1$. To see this, keep the model
value at $m$ when replacing its curvature by $(1+u)^{-2}$.
The weight is nonpositive because $m\ge2sp$. The lower
curvature model's maximum minus its value at $m$ is exactly
$-\chi-\log(1-\chi)$. The remaining scalar bounds sum to at
most $B(q,s)$ by convexity in squared magnitude. Thus
$$
 r-2D(t)+E_t+E_1\le E.
$$
Define the small-group comparison loss
$$
 C=B(q,s)-\sum_{i>1}[\,r_i-2D_i(s)\,]\ge0
$$
where $r_i$ is the scalar residual at zero. If the second trial
decreases more than the first exact search, then $E_2<r-2D(t)$,
and retaining $C$ in the smaller group's comparison gives
$$
 E_1+E_t+E_2+C<E.                                           \tag{4}
$$
All three gaps are nonnegative. The remaining check will
contradict (4).

## Relating the three gaps to the same actual time

For $t\ge s$ the curvature along the first ray is bounded below by
$p^2/(1+v p)^2+q^2/(1+v q)^2$ at time $v\ge0$. This uses
$p_i\le q$ in the smaller group. By stationarity at $t$,
$D(t)-D(s)$ is its integral with weight $v-s$ on $[s,t]$.
If an upper trial $u\ge s$ has this lower integral at least
the budget $E_t/2$, the actual time is at most $u$.
This comparison also bounds a time $t<s$. For a parameter
box replace $p,q$ by their lower bounds, since
$x/(1+v x)$ increases in $x$. For a lower speed $p_-$ the
integral is then
$$
 \omega_*\!\left(\frac{(u-s)p_-}{1+u p_-}\right).
$$

The same budget also strengthens the small-group contribution.
Let $w_0$ be the largest speed among the smaller coordinates.
The cubic coefficient of $B(w,s)$ is $(2s^3-1)/3$ and is
at least $\beta=(s^3-1)/3$. Every higher coefficient is
nonnegative. Thus dispersion
alone costs at least $\beta q^2(q-w_0)$ in $C$.
If $J(sw_0)-J(w_0)>C$, with $J(v)=\omega_*(v)-\omega(v)$,
the scalar minimizer for speed $w_0$ lies at or before $s w_0$.
Indeed the comparisons for larger scalar minimizing time lose
at least this amount from $B(w_0,s)$. The difference of the
two $J$ values increases with $w_0$ for fixed $s\ge1$, so a
lower speed bound suffices for the test.

Put $x=s w_0$ and $\rho=\phi_{w_0}''(x)^{-1/2}=1-x+d$
where $d\in[0,2x]$. In the comparison with upper curvature on
$[0,x]$, the weight is
$2(x-v)-(m_{w_0}-v)_+\ge x-v$. On the last $d/2$ of this
segment, the actual reciprocal is at least $\rho-(x-v)$.
Linearizing the difference of inverse squares from these
two reciprocal bounds gives
$$
 C\ge\int_0^{d/2}\frac{2z(d-2z)}{(1-x+d)^3}\,dz
   =\frac{d^3}{12(1-x+d)^3}.
$$
Consequently $\rho\le(1-x)/(1-(12C)^{1/3})$ when $12C<1$.
After the comparison point, its curvature along the first
ray at time $v$ is at least $w_0^2/(\rho+(v-s)w_0)^2$.
Use the larger of its weighted lower integral and the old
whole-group lower integral. This improvement needs only the
remaining budget on $C$ from (4).

To bound $E_2$, the stationarity constraint (2) forces the
residual displacement from $u^*$ to have projection magnitude
$|h^\top(u^*-t p_{\mathrm{vec}})|$. Assume $u q<1$.
Let $\chi_+$ bound $\chi$ from its budget $E_1$, and define
$$
 B_0=\frac{p-\chi_+}{1-p}-up,\quad h_0=\frac{p}{(1+up)^2},
 \quad K=\frac{q^2(u-1/(1+q))_+}{(1-uq)^2}.
$$
The largest coordinate's projection is at least $h_1B_0$
when $B_0\ge0$, with $h_1\ge h_0$. The other coordinates'
negative projection is at most $K$. This follows from (3),
$P_i\ge1-t p_i$, and summing $p_i^2$ over that group.

The dual norm of $h$ at the product minimizer is bounded by
$$
 \|h\|_{u^*,*}\le
 \sqrt{(h_1/(1-p))^2+U^2},\qquad
 U=\max\left\{\frac{q}{(1-uq)^2},\frac{q}{(1-q)^3}\right\}.
$$
For $t\ge1$ each small-coordinate elastic scale at its minimizer
is at most $P_i+|u_i^*-t p_i|$. Dividing by $P_i^2$ and using
(3) bounds this by $(1-t p_i)^{-2}$: the relevant numerators are
$1/(1+p_i)$ and $1/(1-p_i)-2t p_i$, each at most one for
$p_i\le q<1/2$. For $t<1$ use instead
$1/(1-p_i)^3$. These bounds imply the stated norm after
summing squares. The largest coordinate uses the elementary
$\phi_1''(m)^{-1/2}\le 1+m\le1/(1-p)$.

If $B_0-K/h_0>0$, normalizing the orthogonality defect by the
dual norm gives a lower bound on the displacement in the
minimizer's Hessian norm. Replacing $h_1$ by $h_0$ only decreases
this bound. Therefore
$$
 E_2\ \ge\
 \omega\!\left(
 \frac{(B_0-K/h_0)_+}{\sqrt{(1-p)^{-2}+(U/h_0)^2}}
 \right).                                                   \tag{5}
$$
The lower model holds for the Lipschitz reciprocal profiles:
in each scalar variable integrate its reciprocal envelope,
and sum $\omega$ of the coordinate lengths. The sum is at
least $\omega$ of their Euclidean norm since
$\omega(v)/v^2$ is decreasing. This proves (5) even before
smoothing the profiles.

## Exact finite coverage and persistence

The checker uses $\lambda\in[0.94823090,0.95]$; the sharp
halving theorem covers smaller values. The largest coordinate
domain is split at $0.75,0.86,0.90$. For $p\le0.75$ use the
existing common time $0.85$. For $p>0.75$, the cases $m/p\le1.4$
and $1.4\le m/p\le2$ use the existing times $0.7$ and one.
For $m/p\ge2$, all boxes choose $s\ge1$ and verify
$B(q,s)<P(p)$ from the halving proof. This covers $2\le m/p<2s$
by the old truncated trial at $m/(2p)$.

On the remaining boxes, $E$ is bounded above by $M$ using
convexity in squared magnitude at the endpoints of the $p$ interval.
Replacing the smaller norm by its value at $0.95$, or replacing
$B$ by zero if larger, is safe by the same convexity. Negative
or zero $M$ excludes failure by itself. For positive $M$,
subdivide the admissible triangle of $(E_1/M,E_t/M)$ on the
mesh $1/16$. In a cell with lower indices $i,j$, use upper
budgets $(i+1)M/16,(j+1)M/16$ for (5) and test it against
$(16-i-j)M/16$. Use that same latter amount to cap $C$ in
the smaller group's time comparison. Invert positive rational Taylor lower
polynomials for $\omega_*$, and use outward rational roots and
logs in (5). The three $p$ bands use 4, 15, and 4 accepted
boxes, respectively. Only the 15 central boxes need the
projection bound. This proves the first comparison.

The starting residual comparison in
[the affine-slice halving proof](slices.md) shows $r_{N+1}\le0.8$
also at this larger initial decrement. For small largest
coordinates and largest scalar minimizing time at most one,
the short-case halving estimates just checked give the bound
from $r_N<1.6$. Otherwise the same seven first-remainder
time comparisons are rechecked with $0.95$ as the upper
decrement. These first-remainder comparisons use the actual
comparator $x^\star$, as in the cited proof. The low-residual
halving result there applies at every subsequent iterate
and proves the claimed tail. It uses neither (4) nor a new
halving threshold.

    python3 checks/check_slice_immediate.py
