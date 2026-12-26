# Two endpoint curvatures give an additional interpolation test
**Proposition.**
Let $x,y$ be distinct points of a closed standard self-concordant
objective with positive Hessian. Put $p=\nabla f(y)-\nabla f(x)$,
$M=\|p\|_x^*$, $N=\|p\|_y^*$ and $w=p^\top(y-x)$. Then
$$
 w\ \ge\ M+N-\frac{4MN}{M+N+MN}.
$$
More generally the scalar endpoint moment condition (AX) also
holds on the chord joining the two gradients for the conjugate.
In addition, both directions of the two-jet Dikin tests can hold
strictly even when the stated data have no self-concordant
realization on an open neighborhood of their segment. This can
happen for data with initial decrement $0.67$ and a stationary
first-ray endpoint.

**Proof.**
Extend $f$ by $+\infty$ outside its open domain. Its gradient
range is the interior of the domain of $f^*$. In one direction,
tilting the scalar lower model by a covector of dual norm below
one gives compact sublevels, hence an attained minimum and a
neighborhood in the conjugate domain. In the other direction, for
a point $v$ of the interior choose $v\pm\epsilon e_i$ in the
conjugate domain for all coordinate vectors. Fenchel's inequality
gives $f(z)-v^\top z\ge\epsilon\|z\|_\infty-C$ for a finite
constant $C$. Closedness and strict convexity give a unique
minimizer. Consequently the gradient chord is feasible for $f^*$.
The inverse gradient formula gives its Hessian $H^{-1}$ and
third derivative $-D^3 f[H^{-1}\cdot,H^{-1}\cdot,H^{-1}\cdot]$,
so the scalar differential inequality is preserved by conjugacy.

Restrict $f^*$ to that chord, in unit initial dual metric.
Its length is $M$, its terminal reciprocal square root curvature
is $M/N$, and its gradient increase is $w/M$. Its reciprocal
square root curvature is at most the minimum of the two
increasing-distance envelopes from the endpoints. Integrating the
reciprocal square gives
$$
 \frac{w}{M}\ge 1+\frac{N}{M}-\frac4{1+M+M/N}.
$$
This proves the inequality. The reverse first moment is
$w-D_{f^*}(\nabla f(y),\nabla f(x))$, where the displayed
Bregman divergence equals $f(x)-f(y)+\nabla f(y)^\top(y-x)$.
The clipping argument applies unchanged.

For the independent insufficiency example take positions $0$ and
$T e_1$, both Hessians the identity, gradients $0$ and $a e_1$,
and values $0$ and $aT/2$ respectively, with $T=1/2$ and $a=67/100$.
The gap between the start upper model and the end lower model at
trial coordinates $(v,u)$, with $u$ transverse, is
$$
 \omega_*(\sqrt{v^2+|u|^2})-
  \omega(\sqrt{(T-v)^2+|u|^2})+a(T/2-v).
$$
The difference is nondecreasing in $|u|^2$ on the start disk,
because the two radial derivatives with respect to that variable
are $1/(2(1-r_0))$ and $1/(2(1+r_1))$. It suffices to take
$u=0$. For $0\le v\le T$ the gap is
$\log((1+T-v)/(1-v))-T+a(T/2-v)$, convex in $v$.
Its tangent at $v=7/20$ exceeds $0.003$ on $[0,T]$, by the rational
logarithm check. For $-1<v<0$ the gap is decreasing, since its
derivative is $2-a-1/(1+v)-1/(1+T-v)<0$.
For $T<v<1$ the derivative is increasing and is positive at $T$.
Both exterior pieces thus have positive gaps. The reverse gap is
the same under $v\mapsto T-v$.

However, the reciprocal square root curvature on the line of
any realization is at least $\max(1-t,1-T+t)$ by its endpoint
values and the 1-Lipschitz bound. Its curvature can integrate to
at most $2/3$ on $[0,T]$, below the prescribed gradient increase
$67/100$. Subtracting the linear function $a x_1$ keeps the
gaps and the contradiction unchanged. The resulting starting
Newton direction would be $a e_1$, and the prescribed endpoint
would be stationary. This proves the claim in any dimension.


    python3 checks/check_dual_endpoints.py
