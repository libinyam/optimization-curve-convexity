# Polynomial elimination of a common terminal Gram entry

Use the [shared terminal Hessian](terminal-moments.md) and its
notation. Write $D_0,D_1>0$ for its diagonal Gram entries,
$t$ for the cross entry and $D=D_0D_1$. Positive definiteness
requires $t^2<D$. All statements below retain this requirement.

## A common quadratic minimax test

For a covector pairing row $C_i$ and a positive dual norm cap
$s_i$, put $w_i=C_i/s_i$ and
$$
 S_i=w_{i0}w_{i1},qquad
 K_i=D_1w_{i0}^2+D_0w_{i1}^2-D.
$$
On the positive definite interval the cap holds exactly when
$q_i(t)=t^2-2S_i t+K_i\le0$. Thus the fixed-data decision with
any finite number of rows and an additional closed interval
$J$ reduces to minimizing the common quadratic maximum on
$J$. A zero cap requires $C_i=0$, in which case drop that row.

For nonempty row data the maximum is strictly convex. Its unique
minimizer on $J$ is an endpoint, a single-row vertex $t=S_i$,
or an intersection
$t=(K_i-K_j)/(2(S_i-S_j))$ of distinct affine parts. Parallel
rows with different intercepts never intersect. Identical rows
can be merged. All candidates and values are rational when
the fixed data are rational. If the intersection of $J$ with the
positive definite interval is nonempty, the only newly open endpoints
are singular Gram matrices. A nonpositive infimum on the
closure gives actual feasibility if it is strictly negative
or attained at an admissible $t$. A zero infimum attained
only at a singular endpoint gives no feasible metric. One
can test stationarity and compare an algebraic endpoint
with rational candidates using squared comparisons.

For any nonnegative rational weights $\theta_i$ summing to one,
put $S=\sum_i\theta_i S_i$, $K=\sum_i\theta_i K_i$. Then
$$
 \min_{t\in J}\max_i q_i(t)
 \ge K-S^2+\operatorname{dist}(S,J)^2.                      \tag{1}
$$
In fact the maximum of this lower bound over the weights gives
equality. At the minimizing $t$, the active affine slopes
give a subgradient of their maximum. Choose a convex combination
of those slopes satisfying the scalar constrained optimality
condition. The resulting single quadratic attains the same
minimum. At most two rows are needed because these slopes are
scalars. A weighted witness with strict positive margin can
be rounded to rational weights. For an interval box of external
parameters, bound $S,K$ outward and minimize the resulting
lower quadratic separately for $t\ge0$ and $t\le0$.

The independent two-row review minimizes the norm ratios
themselves with normalized Gram diagonal $(1,1)$. Its single-row
stationary candidate is
$(|w_0+w_1|-|w_0-w_1|)/(|w_0+w_1|+|w_0-w_1|)$.
Either common ratio yields a finite boundary limit only when
both rows have zero component in the singular direction.
The fixed-cap quadratic formulation above keeps a common
denominator out of the feasibility calculation.

## Coupling the initial and terminal dual metrics

Suppose now the objective is closed. For each chord from $X_i$
to $X_2$, the whole chord of gradients is feasible in the
conjugate domain. Let $M$ be the chord's starting dual norm,
$N$ its terminal dual norm and $W=(g_2-g_i)^\top(X_2-X_i)$.
The [two-ended scalar conjugate bound](dual-endpoints.md) gives
$$
 W\ge M+N-\frac{4MN}{M+(1+M)N}.
$$
The starting norm uses data independent of the unknown terminal
entry. Specifically,
$$
 M_0^2=A_d^2+G_d^2,qquad M_1^2=(m/v)^2+G_2^2,qquad
 W_0=R A_d,\quad W_1=m .
$$
For $0<M_-\le M\le M_+$ a rational lower bound for the
required pairing is
$$
 M_-+N-\frac{4M_+N}{M_++(1+M_+)N}.                          	ag{2}
$$
Indeed the fraction increases in $M$. The right side of (2)
increases for $N\ge M_+/(1+M_+)$. Its strict excess over an
upper bound for $W$ at any such rational $N$ rules out that norm
and every larger norm. This gives a stronger cap for the
corresponding Gram row, with rational bisection when needed.
If the cap is unchanged, the original dual-radius comparison
is still available. A zero gradient difference has zero norm
at both ends.

## Keeping the same Schur radius pointwise

Let $L_i$ be the upper factor multiplying $B_{\max}$ in the
centered transport bound, and $E_i$ an upper bound on
$\exp(\sqrt{R_i A_i})$ for the appropriate chord. Once its
terminal Schur radius $B_{i,2}$ is fixed,
$B_{\max}\le(E_i B_{i,2})^{1/2}$. For each chord write the
centered residual $G_i-I_{*,i} k_i$ as $a_i+b_i t$.
The two Schur identities therefore give
$$
 (a_i+b_i t)^4 \le Q_i(D-t^2),                              	ag{3}
$$
where
$$
 Q_0=\frac{L_0^4 E_0^2}{D_0(Ty)^2},\qquad
 Q_1=\frac{L_1^4 E_1^2\rho^2}{D_1T^2}.
$$
These quartic sublevel sets in $t$ are intervals since the
fourth power of an affine function and $Q_i t^2$ are convex.
The fixed-data statement allows $Q_i=0$, which simply
requires a zero centered residual. The endpoint case
$I_{*,i}=0$ gives a constant residual and needs no division.
The uniform forward radius $B_{\max}\le E_i$ also supplies
the earlier constant cap.

On a box of external parameters, replace $Q_i,D$ by outward
upper bounds in (3), using $D-t^2>0$. For any rational
$z$, use $r^4\ge4z^3r-3z^4$ at $r=a_i+b_i t$. This gives a
rational lower quadratic for the quartic residual, with
interval slope. On each of $t\ge0$ and $t\le0$ use the endpoint
of the slope interval that lowers the quadratic and minimize
at its clipped vertex. If both minima are positive, the
entire box is excluded. A convex combination of any such
quadratics and the earlier dual rows is also a valid strict
separation certificate. No division by a small Schur radius
is needed.

**Completeness for a strict fixed-state exclusion.** Include
any of these convex quartic residuals and the Gram quadratics
in one maximum on a compact interval $J$. If its minimum
$m$ is strictly positive, at its minimizer $t_*$ choose
at most two active slopes satisfying the scalar constrained
optimality condition. For an active quartic take the tangent
parameter $z=a_i+b_i t_*$. Its lower quadratic matches both
the value and derivative there. The corresponding convex
combination of the two lower quadratics therefore has
minimum $m$. Approximate its weights and tangent parameters
by rationals, preserving a positive lower minimum by uniform
continuity on $J$. Thus every strict exclusion for fixed
data has a rational certificate using at most two rows,
including pairs consisting of one dual row and one transport
row. The checker verifies such a mixed certificate. Each
constraint in that fixture is individually feasible.
The assertion is for positive margin on the compact interval.
Exclusions relying only on its singular boundary still need
the positive-definiteness test.

## Exact restricted state checks

The older terminal checker leaves two explicit rational boxes
undecided. The new checker excludes the box at $q\approx0.41$
by (2) followed by the common dual intersection. It excludes
the box at $q\approx0.438804$ by (3) on the second chord,
after the older centered-transport iterations. The chart
centers and outward radii appear in the checker. These are
boxes of specified endpoint and ray states. Feasibility in
the older comparison alone does not establish realizability.
The examples certify strict gain in the terminal tests at
two locations within the retained band. Extending their coverage
to its full state space remains open.

    python3 checks/check_gram_elimination.py
    python3 checks/check_terminal_moments.py
