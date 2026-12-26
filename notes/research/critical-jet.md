# A matching realization with a pointwise linear modulus

Independent research under the [Newton assumptions](README.md).

**Theorem.** The fourth-order power in (N) cannot be improved. For any saturated
planar cubic one can realize it on the whole plane as in [the sector proof](point-jets.md)
with the additional pointwise bound
$$
 D^3 f(x)=D^3 f(0)+O(|x|).
$$
One may still prescribe any single exponent $0<\alpha<1$ for local
Hölder continuity of the third derivative. The pointwise bound does
not imply Lipschitz continuity between pairs of nearby points.

**Proof.** Use the sector construction of [the sector proof](point-jets.md) up to and including $p=1$,
before angular smoothing. Write $B^0_p$ for its angular functions.
All angular derivatives through order two match across sector
boundaries, including after differentiating in $p$. The one-sided
third angular derivatives are uniformly bounded, also after any
fixed finite number of $p$ derivatives. The sector calculation shows
that on the unit circle the three contact derivatives of the
homogeneous correction are bounded above by $-c(1-p)$ for some
$c>0$. This follows from the explicit $d_p$ for one direction and
the four strictly positive coefficients for the others.

Let $t=\log r$, $r=|v|$. Choose a small $\beta>0$ and a fixed
nondecreasing smooth function $M$ equal to $e^s$ for $s\le-2$,
equal to one for $s\ge0$, and strictly between zero and one for
$s<0$. For instance interpolate between $e^s$ and one with a smooth
increasing cutoff on $(-2,0)$. Set
$$
 \mu(t)=M(\beta t),\quad p(t)=1-\mu(t),\quad
 m(t)=\exp\left(-\int_t^0 p(s)\,ds\right).
$$
Thus $m=1$ for $t\ge0$, $r\le m\le C_\beta r$ for $r\le1$,
and the first three time derivatives of $\mu$ are $O(\beta\mu)$.
The upper bound on $m/r$ follows by integrating $\mu$ on
$(-\infty,0]$.

Smooth $B^0_{p(t)}$ by averaging rotations through angles
$\delta\mu(t)s$, where $s$ has a fixed even smooth density supported
in $[-1,1]$. As before divide by the mean cosine of three times
the angle, obtaining $B(t,n)$. Take $\delta>0$ sufficiently small.
Freezing $t$ at each radius, the contact derivative bounds on the
unit circle persist with constant $c/2$: rotation changes the test
directions by $O(\delta\mu)$, with uniformly bounded tensors.
The relative error from varying the schedule, in the third derivative
of $m r^3B$ divided by $m$, is $O(\beta\mu)$. In fact in the
rescaling formula of [the sector proof](point-jets.md) a nonfrozen term at $|w|=1$ must
differentiate $p$ or the schedule in $B$ at least once. Differentiate
the rotation average inside the integral. Each such derivative brings
a factor $O(\beta\mu)$, and no more than three total angular
derivatives of the unsmoothed function occur. These are bounded weak
derivatives, so the calculation follows also by first mollifying in
angle with fixed width and then letting that width decrease to zero.
Thus the varying correction has third derivatives of size $O(m)$,
and at each contact its third derivative is at most $-c m\mu/4$
for small enough $\beta$. Its Hessian has size $O(mr)$.

Take the potential
$$
 f(x)=|x|^2/2+\epsilon^3 A(x/\epsilon)
       +|x|^4\chi(x/\epsilon)/4,\qquad
 A(v)=C(v)/3+m r^3 B(t,n)
$$
with the same cutoff as in [the sector proof](point-jets.md). For $r\le1$, let $d$ be the
distance of a unit test vector to the nearest positive contact.
The harmonic cubic has slack at least $c_1 d^2$. The first-order
term from the metric and the quartic is $O(\epsilon r d)$ by
the core expansion in [the sector proof](point-jets.md). Since the correction tensor has
norm $O(m)$, its change on moving from a contact is $O(md)$.
Consequently the half third derivative minus the $3/2$ power of
the quadratic form is at most
$$
 -c_1 d^2-c_2 m\mu+C_1(\epsilon r+m)d
 +C_2(\epsilon r m+\epsilon^2 r^2)
 \le -c_2 m\mu+C_3 m^2
$$
for $\epsilon\le1$, with constants independent of small $\beta$.

For every small fixed $\eta>0$, $m/\mu$ is uniformly small on
$p\ge\eta$ when $\beta$ is small. Indeed its logarithmic derivative
there is $p-\mu'/\mu\ge\eta-O(\beta)>0$, and at $p=\eta$
the integral defining $m$ grows as a positive constant times
$1/\beta$. Thus the last display is strictly negative there.
For $0\le p\le\eta$ the normalized correction tensor is close to
that of $-C/3$, uniformly as $\eta,\beta\to0$. At $p=0$ this
identity for the frozen correction is exact. Hence the half third
derivative of $A$ is bounded above by $1-m/2$ on unit directions
for small $\eta,\beta$. Since $r\le m$, the metric and quartic
errors are absorbed by taking $\epsilon$ small. Outside the core
$A=0$, so only a small smooth quartic cutoff perturbation remains.
The Hessian is uniformly positive and bounded for small $\epsilon$.

Finally the correction to $D^3 A$ is $O(m)=O_\beta(r)$ and hence
extends continuously with value zero at the origin. Its derivative
is $O_\beta(r^{-\beta})$ near zero. To see this, an additional
angular derivative of the smoothed third derivative costs at most
a factor $O(1/\mu)$ by differentiating the smoothing kernel. The
same bound applies to a time derivative: in the integral over the
angle shift the density is a fixed smooth density dilated by
$\delta\mu$, whose time derivative has bounded $L^1$ norm since
$\mu'/\mu=O(\beta)$. The parameter derivatives of the unsmoothed
piecewise functions stay bounded through three angular derivatives.
Conversion to a spatial derivative gives $O(m/(r\mu))$. Splitting
pairs according to their separation as in [the sector proof](point-jets.md) gives local Hölder
exponent $1-\beta$, and $\beta$ may be chosen below $1-\alpha$.
Taylor's theorem with the pointwise bound shows that the left side
of (N) for the contact triad is $r^3/3+O(r^4)$, proving sharpness
of the power.
