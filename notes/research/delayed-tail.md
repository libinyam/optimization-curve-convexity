# Delayed guarantees for exact search

**Theorem.** Assume an attained global minimum and attained exact
Newton ray minima on an open convex domain. If $\lambda_N\le0.8885$,
then $\delta_{j+1}\le\delta_j$ for every $j\ge N+1$. If
$\lambda_N\le0.932$, then the same conclusion holds for every $j\ge N+2$.
Boundary blow-up is optional.

**Proof.** The [previous delayed result](midpoint.md) covers the first
claim up to $0.875$. Use the [differential comparison (C)](coupled-rays.md)
with $Y=x^\star$, $k=1$ and $m=b_0$. If $r_{N+1}>m$, then
$J>q+m$ and $q-D\ge\omega(a)$ imply the admissible state condition (D).
The terminal angle is unrestricted and the compactified distance
runs over its whole interval. The rational spline tests give the bounds
below, including the decrement endpoints.

| Table | Initial decrement interval | Upper bound on $r_{N+1}$ | Spline intervals | Bernstein boxes |
| --- | --- | ---: | ---: | ---: |
| delay887 | $[0.875,0.887]$ | 0.62 | 17 | 2242 |
| delay8885 | $[0.887,0.8885]$ | 0.62 | 20 | 3993 |
| delay2_932 | $[0.8885,0.932]$ | 0.947 | 17 | 2109 |

A failure requires a starting residual greater than $2(0.31)=0.62$
by the earlier failure-cost bound. The first two rows preclude all
failures from $N+1$ onward. For the last row suppose a failure occurs
at $j\ge N+2$. Both $\lambda_{N+1}$ and $\lambda_{N+2}$ exceed $0.844$,
since entering the unconditional tail regime would settle every
subsequent comparison. The $0.844$ row of the
[two-decrement comparison](horizon.md) gives $\delta_{N+1}>0.327$.
That row uses the scalar transport test and requires only attained
searches. Hence $r_{N+1}=\delta_{N+1}+r_{N+2}>0.327+0.62=0.947$,
a contradiction.

The checker verifies the three tables and the scalar transport row.

    python3 checks/check_delayed_tail.py
