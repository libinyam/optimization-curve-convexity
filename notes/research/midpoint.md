# A midpoint bound and a stronger closed threshold

Independent research under the [Newton assumptions](README.md).

**Theorem.** Consider exact Newton search with attained minima. If
$\lambda_N\le0.875$, the decreases are nonincreasing from $N+1$
onwards. If $\lambda_N\le0.873$ and the open ball of radius
$0.567$ in the initial Hessian norm at $X_N$ lies in the domain,
this holds from $N$ itself. In particular the latter conclusion
holds on closed objectives.

**Proof.** Start at index zero. Apply (C) to $Y=x^\star$,
$k=1$, $m=b_0=0.62$, with a free terminal angle and
$0.87\le\lambda\le0.875$. The table midcap has $n=13$ and
801 terminal boxes. It gives $r_1\le0.62$, precluding every
later failure by the strict cost bound. Smaller initial decrements
are covered by [the earlier trial](closed-rays.md).

## A bound on the distance to the comparator

For any feasible pair $X,Y$ let $R=\|Y-X\|_X$. For $s\in[0,1]$,
the second derivative of $f(X+s(Y-X))$ is at least
$R^2/(1+sR)^2$. Subtracting $\omega(sR)$ therefore gives a convex
function. The chord bound implies
$$
 \log(1+sR)-s\log(1+R)\le (1-s)r(X)+s r(Y).
$$
In particular, suppose the first comparison fails. Take $Y=X_2$
and let $X$ run along the first segment. Then $r(X)\le q+r_1$ and
$r(Y)<r_1-q$. At $s=1/2$ the right side is below $0.62$. The
left side increases in $R>0$ and exceeds $0.62$ at $R=11.5$.
Consequently $t=R/(1+R)<0.92$ everywhere on that first segment.
This argument applies on open restrictions as well.

## The first comparison

Only $0.87\le\lambda\le0.873$ and $0.31<q<0.62$ remain.
Use the forward trial (F) and transport (G), taking
$(\alpha,\beta,\rho,C_0)=(0.38,0.42,0.28,0.31773)$.
The trial has norm less than $0.567$ and the two upper-model
costs sum to at most $C_0$. Use $T=0.873$, $n=18$ and the
same Bernstein test with $t$ linearly rescaled to $[0,0.92]$.
The endpoint is orthogonal and both cost endpoints are checked.
$$
\begin{array}{c|c|r|r|r}
 \text{file}&q\text{ range}&\mu&v&\text{boxes}\\ \hline
 \text{mid0}&[0.31,0.37]&0.666&0.63&12203\\
 \text{mid1}&[0.37,0.39]&0.654&0.92&15026\\
 \text{mid2}&[0.39,0.40]&0.63&1.057&13409\\
 \text{mid3}&[0.40,0.41]&0.602&1.185&17319\\
 \text{mid4}&[0.41,0.42]&0.581&1.292&16955\\
 \text{mid5}&[0.42,0.43]&0.565&1.382&14713\\
 \text{mid6}&[0.43,0.44]&0.539&1.518&11690\\
 \text{mid7}&[0.44,0.46]&0.522&1.614&9113\\
 \text{mid8}&[0.46,0.50]&0.474&1.975&5915\\
 \text{mid9}&[0.50,0.62]&0.518&1.53&4234
\end{array}
$$
The rational checks in [the midpoint checker](../../checks/check_midpoint.py) exclude the first failure.
The improvement uses the midpoint estimate and a forward trial.
The reverse inequalities below address realizability separately.
