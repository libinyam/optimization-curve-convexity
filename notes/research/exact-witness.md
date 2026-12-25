# A nonseparable obstruction below 0.96235

Independent research proof with [reproducible rational and polynomial tests](../../checks/check_exact_witness.py).
We use the [Newton assumptions](README.md).

**Theorem.** There is a closed standard self-concordant objective on the
positive quadrant with an attained minimum and an initial point for which
$0.9623498<\lambda_0<0.96235$ but
$\delta_1-\delta_0>5\cdot10^{-7}$ under exact line search.

Put $k=1/1000$, $a=11/5$, $t=kxy$,
$U=256k^3(x/a)^6$, $V=256k^3(ay)^6$. With all decimals exact, use

$$
 f(x,y)=-\log(xy)+t+t^2+\frac{U+V}{30}
       +0.103863868x+1.351445386y,\qquad (x_0,y_0)=(1,1).
$$

The small bilinear term couples the two logarithms. The quadratic in $t$
and the sixth powers control the mixed derivative terms and their growth
far from the start. Boundary blow-up and compact sublevels follow by
comparison with the sum of two one-dimensional logarithms with strictly
positive linear tilts.

## Global verification of standard self-concordance

For a direction $(xP,yQ)$, the second derivative and half the third
derivative are

$$
 H=hP^2+jQ^2+2(t+4t^2)PQ,\qquad
 T=(-1+2U)P^3+(-1+2V)Q^3+6t^2(P^2 Q+P Q^2),
$$

where $h=1+2t^2+U$ and $j=1+2t^2+V$.
As $UV=256^2 t^6$, one has $\sqrt{hj}\ge M=1+2t^2+256t^3>t+4t^2$.
The strict inequality follows immediately on $0\le t\le1/4$ and then
from $256t^3>t+2t^2$ for $t>1/4$. This proves positive definiteness.

By homogeneity and symmetry take $\sqrt h|P|=1$ and $\sqrt j|Q|=p\in[0,1]$,
interchanging the two labeled coordinates and their coefficients if
necessary. Let $L=\max(77/100,1/(1+3t^2))$. Then
$|2U-1|/h^{3/2}\le L$ and likewise for $V$. For $U\le1/2$ use
$(1+2t^2)^{3/2}\ge1+3t^2$. For $U\ge1/2$ the maximum of
$(2U-1)/(1+U)^{3/2}$ occurs at $7/2$ and is less than $77/100$.
Consequently

$$
 |T|\le L(1+p^3)+6t^2(p+p^2)/M,\qquad
 H^{3/2}\ge1+\tfrac32p^2-3(t+4t^2)p/M,
$$

where the second inequality uses the tangent at one. It remains to verify

$$
 F=\left(1+\tfrac32 p^2-L(1+p^3)\right)M
    -(3t+18t^2)p-6t^2p^2\ge0. \tag{3}
$$

The script checks both choices in the maximum defining $L$ separately,
clearing the positive denominator each time. Write the resulting
polynomial as $bp^3+cp^2+dp+e$, where $b\le0$. For $p\le1/10$ replace
$bp^3$ by its lower bound $bp^2/10$. The script checks that
$c+b/10$ and $4(c+b/10)e-d^2$ are nonnegative. Since $e\ge0$ this
proves the quadratic lower bound is nonnegative, including the degenerate
case. For $1/10\le p\le1$ the polynomial is checked directly.

All three checks map $t$ to $u=t/(1+t)$ and clear $(1-u)^n$ in the
denominator, with $n$ the degree in $t$. The Bernstein coefficients in
$u$ are then the original monomial coefficients divided by $\binom ni$.
For the direct check rescale the $p$ interval affinely to $[0,1]$ and
convert that variable to Bernstein form too. Bisect by de Casteljau
averaging until every coefficient is nonnegative. The numbers of accepted
boxes for the three tests are $(22,4,4)$ and $(34,4,46)$ respectively.
This proves (3) on the complete unbounded domain. Thus $|T|\le H^{3/2}$.

## Two decreases

Let $X_0=(1,1)$, $d_i=-\nabla^2 f(X_i)^{-1}\nabla f(X_i)$.
The code checks the squared decrement by rationals. It encloses the first
minimizing step in $[1.52124989,1.52124992]$ by strict derivative signs
and positive coordinates. This encloses $X_1$ and $d_1$ by interval
arithmetic. The feasible test point $Y=X_1+2.840976d_1$ then gives

$$
 \delta_1-\delta_0\ge2f(X_1)-f(X_0)-f(Y)>5\cdot10^{-7}.
$$

For the logarithmic contribution use the lower endpoint of the ratio
$Y_xY_y/(X_{1,x}X_{1,y})^2$ rounded down to a multiple of $10^{-12}$.
For that endpoint $q$ put $z=(q-1)/(q+1)$ and bound $\log q$ below by
$2\sum_{j=0}^{49}z^{2j+1}/(2j+1)-2|z|^{101}/(101(1-z^2))$.
All comparisons use fractions. The displayed floating value in the script
is only a summary.

Run from the repository root with Python 3, SymPy and assertions enabled.

    python3 checks/check_exact_witness.py

The usual addition of independent quadratic coordinates initialized at
zero preserves the example in every dimension at least two. The witness
improves the earlier two-log upper bound slightly. It does not determine
the optimal threshold.
