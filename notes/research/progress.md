# A decrease bound from the gradient along the entire line search

Independent research under the [Newton assumptions](README.md).

**Theorem.** For a nonstationary attained exact Newton step write $q$ for its decrease
and $r_+$ for the residual at the next iterate. Let $0\le R\le1$ be
any lower bound for the Newton decrement at every point of the search
segment. Then
$$
 q\ge C R^2,\qquad
 q\ge C\big[\omega_*^{-1}(r_+)\big]^2
 \ge C(1-e^{-r_+})^2.
$$
Here, with $w_*=(1+\sqrt{17})/8$ and $z_*=\sqrt{1-w_*}$,
$$
 C=\omega(1/2)+\frac1{10}\log\frac{3(1+4w_*)}{8(1-w_*)}
  +\int_0^{z_*}\sqrt{\frac{1-v^2}{4-3v^2}}\,dv,
 \qquad 0.520086<C<0.520087.
$$
The residual bound includes stationary steps and does not require
boundary blow-up.

**Proof.** Use intrinsic arc length on the first ray. As in [the moving frame](damped-sharp.md) write
$a$ for the negative longitudinal gradient and $z$ for the transverse
gradient norm, so $a^2+z^2$ is the squared decrement. Put $D$ equal
to the decrease accumulated along the ray. We have
$$
 \dot D=a,\qquad \dot a=-1-ua,\qquad \dot z=2ab-cz\quad(z>0)
$$
with $a\ge0$ and $\left(\begin{smallmatrix}u&b\\b&c\end{smallmatrix}\right)$
a symmetric contraction. The segment starts with $z=0$ and ends
with $a=0$. No monotonicity of $a$ is needed.

Suppose $R>0$ and put $A=a/R$, $Z=z/R$. We construct continuous
nonnegative weights $h,p$ such that on $A^2+Z^2\ge1$,
$$
 A-h(A)\ge
 \sqrt{\big(Ah(A)+Zp(Z)\big)^2+4A^2p(Z)^2}. \tag{H}
$$
Let $d=\sqrt{w_*}$, $e=\sqrt{3}/2$, $B(s)=(1-s^2)(1+4s^2)$.
Use
$$
 h(A)=\begin{cases}
 A/(1+A)&0\le A\le1/2,\\
 A(1+A^2-4A^4)/B(A)&1/2<A<d,\\
 0&A\ge d,
 \end{cases}
$$
$$
 p(Z)=\begin{cases}
 \sqrt{(1-Z^2)/(4-3Z^2)}&0\le Z\le z_*,\\
 w(4w-1)/(Z(1+4w)),\quad w=1-Z^2&z_*<Z<e,\\
 0&Z\ge e .
 \end{cases}
$$
On the quarter unit circle (H) holds with equality, by substitution.
In the middle interval the left side is positive because
$B(A)-(1+A^2-4A^4)=2A^2$. These identities also give the matching
value of $p$ at $z_*$ since $h(d)=0$ and both choices are nonnegative.

For $A\le1/2$, $Z\ge e$ and $p=0$. For $1/2<A<d$ increase $Z$
from $\sqrt{1-A^2}$. Both $Zp(Z)$ and $p(Z)$ are nonincreasing
on $[z_*,\infty)$ since $w(4w-1)/(1+4w)$ has derivative
$(16w^2+8w-1)/(1+4w)^2>0$ for $w\ge1/4$. Finally if $A\ge d$,
(H) reduces to $p(Z)\sqrt{4+(Z/A)^2}\le1$. For fixed $Z$ it suffices
to take the smallest allowed $A$ in this region, already checked on
the circle or at $A=d$. This proves (H).

Let $H,P$ be the primitives of $h,p$ vanishing at zero. The quantity
$$
 D+R^2\big(H(A)-P(Z)\big)
$$
is nondecreasing. Indeed its derivative divided by $R$ is
$A-h-R(Ahu+2Apb-Zpc)$. For the two scalar extreme contractions
the parenthesis is bounded by $|Ah-Zp|$, and for trace-zero
reflections it is bounded by the right side of (H).
Convexity covers all symmetric contractions. The norm $z$ is locally
Lipschitz with derivative zero almost everywhere on its zero set,
where the same conclusion follows using $b=0$. Absolute continuity
therefore suffices.

At the start $A\ge1$, and at the end $Z\ge1$. It follows that
$q\ge R^2(H(1)+P(1))$. To evaluate the sum, pair $Z=\sqrt{1-A^2}$
on the middle pieces. There $h(A)+(A/Z)p(Z)=A/B(A)$, with primitive
$\tfrac1{10}\log((1+4A^2)/(1-A^2))$. The outer pieces give the
remaining two terms of $C$. The rational enclosure uses the two
endpoint sums on $65536$ equal intervals for the decreasing integrand,
outward square roots and logarithmic series ([checker](../../checks/check_exact_progress.py)).

The case $R=0$ is immediate. At every point of the segment the
residual is at least $r_+$, so the scalar upper bound when the
decrement is below one permits $R=\omega_*^{-1}(r_+)$. Finally
$\omega_*(1-e^{-r_+})\le r_+$.

## Two consequences

For a block of length $L$ the residual after the first step exceeds
$0.31L$ by the failure cost and strict increase. All remaining
decreases exceed the first, so
$$
 r(x_n)>C(L+1)(1-e^{-0.31L})^2=C(L+1)-O(Le^{-0.31L}).
$$
Even without a block, for each fixed $b>0$ the first index with
residual at most $b$ is bounded by $r(x_0)/C+O_b(1)$. Indeed the
steps ending above $b$ each decrease by at least $c_b=C(1-e^{-b})^2$.
Their total shortfall from $C$ is bounded above by
$2C\sum_{j\ge0}e^{-b-jc_b}$, reading their endpoint residuals backwards.
At most one further step is needed.

    python3 checks/check_exact_progress.py
