# A sharp regularity distinction for a single planar jet

Independent research under the [Newton assumptions](README.md).

**Theorem.** Prescribe a value, a gradient, a positive definite Hessian and a
symmetric third derivative at one point of the plane. Assume the
third derivative satisfies the self-concordance inequality there.
For every $0<\alpha<1$ the data are realized on the entire plane by
a closed $C^{3,\alpha}$ objective with Hessian between two positive
multiples of the identity. The inequality is strict off the point.

A realization with locally Lipschitz third derivative exists if and
only if the cubic is not saturated in the sense of [the saturation theorem](saturated-arc.md). In that case
one can even take a real analytic realization with the same global
bounds, allowing the bounding constants to change. Saturation excludes
a locally Lipschitz third derivative even on an arbitrarily small
neighborhood of the point.

**Proof.** Normalize the point to zero and the Hessian there to the identity,
and suppress affine terms. Write $C(v)=D^3 f(0)[v^3]/2$. An additive
affine term can always be restored. The Hessian lower bound guarantees
existence of a minimum.

## The Lipschitz obstruction

In the saturated case rotate coordinates so $C(x,y)=x^3-3xy^2$.
Let $i,j,k$ be its positive unit contacts, starting with $i=(1,0)$
and proceeding counterclockwise. Suppose there is a realization
with Lipschitz third derivative near zero. Set
$$
 g(v)=f(v)-|v|^2/2-C(v)/3-|v|^4/4.
$$
Here and below $D_i$ denotes differentiation along $i$. For a contact
$i$, the terms through first order from the displayed polynomial
in $D_i^3 f-2(D_i^2 f)^{3/2}$ cancel, giving
$D_i^3g(v)\le O(|v|^2)$ since $D^2g(v)=O(|v|^2)$.

Consider $g(\epsilon v)/\epsilon^4$ as $\epsilon\downarrow0$.
On each compact set all derivatives through order three are uniformly
bounded and the third derivatives uniformly Lipschitz. Thus any
sequence has a subsequence converging in $C^3$ on compact sets to a
global function $G$ with the same Lipschitz bound, zero derivatives
through order three at zero (including its value) and
$$
 D_i^3G,\ D_j^3G,\ D_k^3G\le0.
$$
We show that every such limit vanishes.

Average $G$ over the orthogonal symmetries of the three contacts,
then take its odd part, to obtain $F$. These operations preserve
the three inequalities. Let $h(r)=F(ri)$ for $r>0$. Then
$-O(r^4)\le h(r)\le0$ by integrating $D_i^3 F$.
On the horizontal chord from $rj$ to $-rk$ put
$w(x)=F(x,\sqrt3 r/2)$ for $-r/2\le x\le r/2$.
The endpoint values are $h(r),-h(r)$ and the two horizontal derivatives
are $-h'(r)/2$, by the symmetries. Integration by parts gives
$$
 r h'(r)-4h(r)=-\int_{-r/2}^{r/2}(r^2/4-x^2) w^{(3)}(x)\,dx\ge0. \tag{L}
$$
Thus $h(r)/r^4$ is nondecreasing, with a finite limit $c\le0$ at
zero. Apply the same compactness argument to $F(\epsilon v)/\epsilon^4$
to obtain a symmetric odd limit with radial data $cr^4$ on $i$.
Equality in (L) makes this limit quadratic at most on each such
chord. It is odd in $x$, so on the upper sector $y\ge\sqrt3|x|$
it is a constant times $xy^3$, with constant nonzero if $c\ne0$.
This is impossible for a $C^3$ function invariant by reflection
in the line through $k$. At $-k$, the third derivative of $xy^3$
along the unit normal $(\sqrt3/2,-1/2)$ equals $3$, whereas an
odd-order normal derivative must vanish. Thus $c=0$ and $h=0$.

There is no cancellation in the inequalities for third derivatives
under the averaging. Since (L) is an equality, $D_i^3G$ vanishes on
the same chords. Also $G$ vanishes on all three contact lines, since
each $G(ri)\le0$ and $G(-ri)\ge0$ before averaging and likewise
for the other contacts. Its gradient vanishes there too. Indeed
for $s<t$, $D_i^2G(ti+v)-D_i^2G(si+v)\le0$ with equality at $v=0$.
Differentiating there shows that $\nabla D_i^2G$ is constant on the
line and hence zero. Integrate twice. Each chord polynomial now has
zero values and first derivatives at both ends. The chords, rotations
and negatives cover the plane, so $G=0$.

Consequently $D^m g(v)=o(|v|^{4-m})$ for $0\le m\le3$.
At $v=(x,y)$ apply the cubic inequality to the direction $(1,y)$.
Expansion to second order gives
$$
 D_i^3g(x,y)\le12x^2-6y^2+o(|v|^2).
$$
Indeed the known polynomial gives the second variation in [the saturation theorem](saturated-arc.md)
with angular displacement $y$, and replacing $(1,y)$ by $i$ in
$D^3 g$ costs $o(|v|^2)$. The other two contacts give the rotated
inequalities. Average $g$ and take its odd part as before, retaining
these upper bounds. For the resulting $h$, three integrations on the
contact ray give $h(r)\le r^5/5+o(r^5)$. But the identity in (L)
gives $rh'(r)-4h(r)\ge13r^5/20+o(r^5)$, since on the chord
$y^2=3r^2/4$. Integrating $(h(r)/r^4)'$ from zero gives
$h(r)\ge13r^5/20+o(r^5)$, a contradiction.

## Building the correction in the saturated case

We need a smooth family of angular functions $B_p$ on the unit
circle for $0\le p\le\alpha$ such that
$$
 G_p(v)=|v|^{3+p} B_p(v/|v|),\qquad G_0=-C/3,
 \qquad D_i^3G_p(n)<0 \quad(|n|=1)
$$
for all three contacts $i$. First work on $y\ge\sqrt3|x|$ with
$$
 G_p=x y^{2+p}-d_p x^3 y^p,\qquad d_p=3(1-p)/(9-p).
$$
Extend by the three-contact symmetries and oddness. The normal
derivative on the bounding rays vanishes since
$1-d_p-(2+p)/3+p d_p/9=0$. Hence the reflected pieces agree
through order two, so third derivatives have no singular boundary
terms. On this sector $D_i^3G_p=-6d_p y^p<0$. For the other two
directions it suffices by symmetry to check $j$.
At $y=1$ set $x=(t-1)/(\sqrt3(t+1))$, $t\ge0$.
The coefficients in descending powers of $t$ of
$-(2/3)(9-p)(1+t)^3D_j^3G_p$ are
$$
 \begin{aligned}
 &(p-3)(p^2-9p-4), &&(p+1)(p^3-10p^2+21p+36),\\
 &(6-p)(p+1)(p+2)(p+3), &&2(p+1)(p+2)(p+3).
 \end{aligned}
$$
All are positive, including at $p=0$ and as $p$ approaches one.
Compactness for $p\le\alpha<1$ gives a uniform negative upper
bound for the three directional derivatives on all unit sectors.
Smooth by averaging small rotations with an even smooth probability
density. The directions tested rotate by a uniformly small amount
and all third derivatives are uniformly bounded on the sectors, so
strict negativity persists. Divide by the positive average of the
cosine of three times the rotation angle to keep $G_0=-C/3$.
The resulting $B_p$ are smooth jointly in angle and $p$.

## Building the correction for the other cubics

There are at most two positive contacts if the cubic is not
saturated. Indeed three distinct contacts give three double zeros
of the nonnegative homogeneous sextic $|v|^6-C(v)^2$ on the
projective line. Alternatively, and directly, two contacts $i,j$
make $C$ invariant under the reflection exchanging them. Their
values and vanishing angular derivatives determine a binary cubic
uniquely by the double-zero argument. Three contacts give a group
of symmetries of the positive contact set, which has at most three
elements by the sextic bound. In that case each exchanging reflection
fixes the third, so the contacts are equidistant and $C$ is the
saturated cubic by uniqueness. The sextic cannot vanish identically,
since $C$ is odd on the circle.

For $0\le p\le2$, instead take
$$
 G_p(v)=-\int \ell(v)|\ell(v)|^{2+p}\,d\mu(\ell).
$$
Use a smooth probability density on unit linear forms, supported
in an open arc where every $\ell(i)$ at a positive contact is
strictly positive. This is possible even for two contacts because
they are not opposite. With no contacts take any smooth density.
Angular convolution gives smooth dependence on angle and $p$.
The third derivative along a contact is the negative of
$(3+p)(2+p)(1+p)$ times the average of
$\ell(i)^3|\ell(v)|^p$, strictly negative on the unit circle.
Here $G_2$ is a polynomial of degree five. At $p=0$ adjoin a smooth
interpolation of $G_0$ to $-C/3$ by convex combinations of cubics,
which preserve the strict negative signs.

## From the two families to global objectives

We give details to ensure the transition between different powers
does not spoil the differential inequality. Use a dimensionless
variable $v$, $r=|v|$, $t=\log r$, $n=v/r$. In the two constructions
let $p_*=\alpha$ or $2$, respectively. Take a smooth schedule
$p(t),B(t,\cdot)$ traversing the family from $p_*$ to zero and
then the optional interpolation, constant at the initial data
for $t\le0$ and at $(0,-C/3)$ for $t\ge T$. Slow the schedule by
stretching its time interval so that all positive-order time derivatives
through order three, including the angular derivatives needed below,
are uniformly small. Let
$$
 m(t)=\exp\left(-\int_t^T p(s)\,ds\right),\quad
 A(v)=C(v)/3+m(t)r^3 B(t,n).
$$
Thus $A=0$ for $r\ge e^T$, and inside $r\le1$ we have
$A=C/3+m(0)G_{p_*}$. At any fixed $t$, after division by $m(t)$,
the third derivative of the correction differs uniformly little
from $D^3G_{p(t)}(n)$ with the current angular function. To see this,
rescale around $v=rn$ by writing the correction at $rw$ divided by
$m(t)r^3$ as
$$
 |w|^3 B(t+\log|w|,w/|w|)\,
 \exp\left(\int_t^{t+\log|w|}p(s)\,ds\right).
$$
On $1/2\le|w|\le2$ the difference from freezing both functions at
$t$ is uniformly small through three derivatives by the chain rule.

For a sufficiently slow schedule, for some $c>0$ and every unit $u$,
$$
 D^3 A(v)[u^3]/2\le 1-cm(t)\qquad(v\ne0). \tag{M}
$$
Indeed when $m$ is small, use the strict negative correction in
fixed neighborhoods of the contacts, and uniform slack of $C$
elsewhere. For $m$ above any fixed small positive cutoff, $p(t)$
is uniformly small after stretching. This follows from monotonicity
of $p$ and the small derivative bound, since falling from $p(t)$ to
zero requires a remaining integral at least
$p(t)^2/(2\sup |p'|)$. In the saturated case the correction at zero
power equals $-C/3$, so this proves (M) for $m$ above the cutoff.
In the other case modify the schedule as follows: finish the
interpolation of cubics at a small positive power $p=\eta$ using
angular interpolation to $-C(n)/3$, then decrease that power to
zero holding this last angular function fixed. For sufficiently small
fixed $\eta$ the strict contact signs persist by compactness and
continuity. Thus also in this schedule the correction for small
$p(t)$ approaches $-C/3$, as required.

Return to physical points $x=\epsilon v$. In the saturated case take
$f(x)=|x|^2/2+\epsilon^3 A(x/\epsilon)$. Its Hessian differs from
the identity by at most $O(\epsilon r)$ on the fixed support because
$D^2 A(0)=0$. Since $r/m(\log r)$ is bounded there, (M) gives
strictness away from zero for sufficiently small $\epsilon$.
The homogeneous correction of degree $3+\alpha$ near zero gives
$C^{3,\alpha}$ regularity. Indeed its third derivative is smooth in
angle times $r^\alpha$, which has the claimed modulus by splitting
pairs according to whether their separation is at least half the
larger radius.

In the nonsaturated case add $|x|^4\chi(x/\epsilon)/4$ to the
same formula, where $\chi$ is a smooth cutoff equal to one for
$r\le1$ and zero for $r\ge2$. For $r\ge1$ all changes to the
third derivative from this extra term are $O(\epsilon)$ and (M)
has uniform slack. In the core, for unit $u$, the difference
$D^3 f(x)[u^3]/2-(D^2 f(x)[u^2])^{3/2}$ is at most
$$
 C(u)-1 + 3 x^\top(u-C[\cdot,u,u])
 + m(0)D^3G_2(v)[u^3]/2 + O(\epsilon r^3+\epsilon^2 r^2),
$$
using $C$ also for its polarized tensor, with $C[\cdot,u,u]$
identified with a vector. On the circle the vector difference has
squared norm at most $K(1-C(u))$ for a constant $K$. Its radial
component is $1-C(u)$ and its tangential component is minus one third
the angular derivative of $C$, whose square is bounded by a constant
times $1-C$ by Taylor's inequality with bounded second derivative.
Consequently the first two terms together are at most
$-(1-C(u))/2+O(\epsilon^2 r^2)$. Near the contacts the third term
is at most $-c_0 r^2$ with $c_0>0$, and away from them the fixed
slack dominates for small $r$, with (M) handling $r$ bounded away
from zero. This gives a smooth objective with slack at least a
positive multiple of $\min(|x|^2,1)$ and uniformly positive and
bounded Hessian.

Finally this smooth compact perturbation of a quadratic can be made
analytic. Convolve the perturbation with a narrow Gaussian and correct
the derivatives at the origin through order four with a polynomial of
degree at most four times $e^{-|x|^2}$. The corrections tend to zero
in uniform $C^5$ norm since the perturbation is smooth with compact
support and the jet map on these polynomials is invertible by Taylor
expansion. Matching through order four makes the change in the third
derivative $o(1)|x|^2$ near zero, by Taylor's theorem as the smoothing
width tends to zero. The Hessian change is even smaller there. Thus
the slack and Hessian bounds persist.

The [checker](../../checks/check_point_jets.py) verifies the chord constants, sector coefficients and core
second variation by polynomial identities. The classification here
is planar. The obstruction applies on any fixed plane.
