# Forward comparisons do not imply reverse comparisons

Independent research under the [Newton assumptions](README.md).

**Theorem.** There are two planar points with values, gradients and Hessians
from a common analytic, strictly self-concordant objective on an
open convex neighborhood of their segment, such that every forward
Dikin comparison between the points holds with gap greater than
$0.003$, but a reverse comparison fails with gap below $-0.012$.
Consequently no closed standard self-concordant objective realizes
these two jets, even if third derivatives are left free.

**Proof.** For a base point $P$ and a second point $Q$, the forward gap
at $W$ is the upper scalar model based at $P$ minus the lower
model based at $Q$. For a closed function this must be nonnegative
on $\|W-P\|_P<1$, since the ball is feasible. Interchanging the
two points gives the reverse test.

Use $u=3/5$, $b=16/25$, $\lambda=5/7$ and put
$r=1-ux$, $h=b(1-r^2)/u$. Near the segment from $O=(0,0)$
to $E=(1/2,0)$ set
$$
 \begin{aligned}
 f(x,y)&=\frac{-\log r-ux}{u^2}-\lambda x+\frac{bx^2}{r}y
  +\frac12(r^2+h^2/r^2)y^2+\frac13 K y^3,\\
 K&=-br^3-3uhr+3bh^2/r+uh^3/r^3.
 \end{aligned}
$$
Along the segment $e=(r,0)$, $w=(-h,1)/r$ are orthonormal in
the local Hessian. In these coordinates the half third derivative
on $(v,s)$ is
$u(v^3-3vs^2)+b(3v^2s-s^3)$, of norm $\sqrt{u^2+b^2}<1$.
Compactness gives strict self-concordance and positive Hessian on
a sufficiently small open convex neighborhood. The exact Newton
step from $O$ reaches $E$, since the initial gradient is $(-\lambda,0)$
and the derivative along the segment vanishes at $E$. The example
concerns interpolation of this pair and does not assume a complete
trajectory in the neighborhood.

Write $L=1/2$ and now fix $r=7/10$, $h=68/125$ at the endpoint.
There $g_E^\top w= z=16/49$. The decrease is
$q=\lambda/u-\log(1/r)/u^2$. For a trial $(x,y)$ in the initial
unit disk, the forward gap is
$$
 q-\lambda x-zry+\omega_*(\sqrt{x^2+y^2})
  -\omega\left(\sqrt{((x-L+hy)/r)^2+(ry)^2}\right).
$$
For the reverse trial $E+x e+y w$, let
$S=L+rx-hy/r$, $T=y/r$. The reverse gap is
$$
 -q+zy+\lambda S+\omega_*(\sqrt{x^2+y^2})-\omega(\sqrt{S^2+T^2}).
$$
At $(x,y)=(-0.26,0.39)$ this is below $-0.012$.

The [checker](../../checks/check_reverse_jets.py) differentiates the formula and verifies both margins.
For the forward gap it recursively quarters $[-1,1]^2$,
discarding boxes outside the open disk. For a box with center $c$
use $v=c/(1-\min(0.9,\|c\|_{\rm down}))$, rounding the norm down
to a multiple of $10^{-10}$. The scalar conjugacy bound
$\omega_*(\|p\|)\ge v^\top p-\omega(\|v\|)$ replaces the upper-model
cost by an affine minorant. The resulting gap bound is concave, so
testing the four corners suffices, even for boxes crossing the circle.
The test accepts 181 terminal boxes including exclusions. All norms
are enclosed by integer square roots and all logarithms by rational
series. This separates the two trial families for fixed endpoint data.
