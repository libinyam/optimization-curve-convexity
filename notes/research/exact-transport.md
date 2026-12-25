# A sufficient threshold of 4/5 for exact Newton line search

Independent research supplement. The assumptions and notation are in
[the index](README.md). The computational part uses
[the single-point bound](exact-checkpoint.md) and
[an additional integer check](../../checks/check_exact_transport.py).

**Theorem.** If $\lambda_N\le4/5$, then for every $k\ge N$,
$2r_{k+1}\le r_k$ and $\delta_{k+1}\le\delta_k$. This holds also on
an existing trajectory when closedness is dropped. The conclusion concerns
residuals and decreases. No invariance of the decrement interval is needed.

**Argument.** The theorem already holds for starts at or below $0.79$.
Consider a step with $0.79<\lambda\le0.8$ and write $q=\delta$.
At clock value $a$ of the [moving frame](damped-sharp.md), let $D$
denote decrease so far, $z$ the transverse norm and
$R_a(z)=\omega_*(\sqrt{a^2+z^2})$. The remaining decrease is at least
$\omega(a)$. The residual at that point is at most $R_a(z)$ whenever
$a^2+z^2<1$. The certificate for $Z$ below gives
$R_{0.6}(Z)<0.519$ and $z\le Z$ at $a=0.6$. Consequently

$$
 r_+ < 0.519-\omega(0.6)<0.390<2\omega(0.8).
$$

Suppose, seeking a contradiction, that $r_+>q$. Then
$0.207<\omega(0.79)<q<0.390$. At every point used below,

$$
 D\ge 2q-R_a(z),\qquad q\ge D+\omega(a). \tag{2}
$$

The first follows by subtracting the accumulated decrease from the
starting residual $r>2q$. Here is the useful role of more than one point.
An inequality $D\ge A z-B(q)$ with positive slope can be replaced at
a chosen point by one with a smaller slope. Condition (2) makes up for
the loss when $z$ is small.

### Restart rule

On an interval of possible $q$ let $B$ be affine in $q$. Choose affine
functions $x(q),C(q)$, with $x\ge0$, satisfying

$$
 C\le A x-B,\qquad C\le2q-R_a(x).
$$

It is enough to check the endpoints of the interval. The first constraint
is affine and the second has concave right side. The domain of $R_a$ is
also an interval. For any $0\le m\le A$ we have

$$
 D\ge m(z-x)+C.
$$

For $z\ge x$ use the incoming line. For $z\le x$ use monotonicity of
$R_a$ in (2). This gives a new line of slope $m$, intercept term
$B(q)=m x(q)-C(q)$. It works even when $x$ is outside the range traversed
by the true $z$. In particular the final choice $m=0$ yields a lower
bound on $D$ alone.

### Finite verification

Between restarts use the [single-point transport test (1)](exact-checkpoint.md)
in the clock $-a$. Use $1/5000$ mesh, $Z=B=0$ at $a=0.8$, and the
following three pairs of interval and initial slope.

| Possible $q$ | Initial $A$ |
|---|---:|
| $[0.207,0.317]$ | 0.90 |
| $[0.317,0.340]$ | 1.15 |
| $[0.340,0.390]$ | 1.40 |

The functions $A,Z$ and the increment in $B$ between restarts are
independent of $q$. Until $a=0.6$ the slopes of $B$ are nonnegative so
the affine bound holds also for any admissible actual start below $0.8$.
After this first restart the slopes may have either sign. For
$a=0.60,0.58,\ldots,0.32$, use the following new slopes in order, divided
by $1000$.

    900 690 540 430 340 260 210 160 120 95 74 53 33 15 0

At each restart the code uses bisection only to propose the crossing of
the two incoming lower bounds at each endpoint of the $q$ interval.
It rounds $x$ to a multiple of $10^{-10}$ and rounds $Ax-B$ down on that
grid, subtracting another $10^{-9}$ to obtain $C$. It checks *both*
requirements on $C$ by rational arithmetic. The test for $R_a$ rounds
the norm up and uses the degree-18 exponential lower polynomial, as in
the single-point proof. At the final point every endpoint passes

$$
 C+\omega(0.32)>q.
$$

This extends affinely across each interval, contradicting (2). Therefore
$r_+\le q$. The residual is halved and now lies below $2\omega(0.8)$.
At any later step with $\lambda>0.8$ the decrease exceeds $\omega(0.8)$
and thus also halves the residual. Any entry into $\lambda\le0.79$ is
covered by the earlier theorem. Induction gives the claim, since
$\delta_{k+1}\le r_{k+1}\le\delta_k$.

Run from the repository root with assertions enabled.

    python3 checks/check_exact_checkpoint.py
    python3 checks/check_exact_transport.py

These are ordinary independent proofs with finite arithmetic checks.
They do not change any historical audit status.

## A two-dimensional reduction for the next investigation

For the closed class, the infimum of the initial decrement permitting
a *first-comparison* violation is unchanged by restricting to dimension
two. In fact, restrict the objective to the affine span of the initial
point and its first two Newton directions. At each of the first two
points the full Newton equation still holds against every test direction
in that span. Positive definiteness gives the same Newton direction for
the restriction, hence the same exact ray, decrease and decrement.
Boundary blow-up and compact sublevels pass to the slice, so the
restriction has an attained minimum. A line would terminate in one
step. Conversely the planar class is included, or a planar example may
be lifted by independent quadratic coordinates.

The analogous reduction for the one-step residual halving property uses
the initial Newton direction and the displacement to the minimizer
instead. Neither reduction alone identifies the supremal *tail* threshold
because a later violation can involve additional directions.
