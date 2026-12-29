# Exact mass endpoints for a forward dominant slice profile

Use the [coupled scalar dual](profile-fenchel-elimination.md), with
first length $a\ge1$, first speed $p=sa<1$, mass $M$, and reciprocal
endpoint $P$. Assume the mixed multiplier $\mu\ge0$. The first-mass
multiplier $\gamma$ may have either sign. For a forward trial
$y\ge a$, its best scalar contribution at fixed $M$ is attained by
a two-piece reciprocal, descending and then ascending. Its endpoint
is the largest one compatible with $M$. Where the optimized trial
is strictly forward, the value is also strictly convex in $M$.
These facts replace both of the dominant term's nonlocal shape
variables by mass endpoints on the forward portion of this dual.

## Two possible endpoints at fixed mass

Write $R=1+a$ and $D=a-1\ge0$. Any feasible mass satisfies
$M\ge M_0=a/R$. Put $e=R(M-M_0)$. The admissible reciprocal endpoints
are exactly $[P_-(M),P_+(M)]$, with
$$
 P_- = \frac{2R}{2+e+\sqrt{e^2+8e}},\qquad
 P_+ = \frac{(M+1)D+3+\sqrt{((M+1)D+1)((M+1)D+9)}}{2(M+1)}.
$$
For the first endpoint, the upper reciprocal tent has least mass
$1+1/P-4/(R+P)$. Setting it equal to $M$ and taking the root in
$(0,R]$ gives $P_-$. For the second endpoint use the lower envelope
$\max(1-x,P-a+x)$. If its minimum is positive, it has the largest
mass $2/B-1-1/P$, where $B=(P+1-a)/2$. At the proposed endpoint
this minimum is positive, and the maximum mass equals $M$. Larger
endpoints give strictly smaller maximum mass. Endpoints between the
limits allow $M$ by the clipped interpolation, including a lower
envelope that would vanish. The strictly positive clipped family
then tends to infinite mass at its first zero. Both formulas give
$R$ at $M=M_0$.
The endpoint formulas themselves also hold for $0<a<1$ with
$M\le a/(1-a)$. In that case $D=a-1$ is negative, but
$(M+1)D\ge-1$ and the upper endpoint is the larger quadratic root
in $[1-a,1+a]$. The same first-cost comparison by one crossing
applies. Only the convex forward mass test below uses $a\ge1$.
For clarity, if $k=1-a>0$, the mass at the two-piece endpoint is
$4/(P+k)-1-1/P$. Its derivative is $1/P^2-4/(P+k)^2<0$ for
$P>k$, so this is the unique feasible upper endpoint even at the
derivative-zero boundary $P=k$. The first cost there is
$-a+2(P-k)/(P+k)-\log P=(M+1)P-1-a-\log P$.
In the one-crossing comparison, equal mass and the strictly
decreasing weight $a-x$ give equality only when the two continuous
curvatures coincide on the first interval.

## Optimizing the endpoint and the forward coordinate

For any fixed $M$ the largest first cost at endpoint $P$ is the
three-piece clipped cost from the earlier interpolation. It is
nondecreasing in $P$. In the interior of its shape interval this
follows directly by varying $P$ and keeping $M$ fixed. If $m$ is
its initial descending length, $r$ the end of the middle segment,
and $\bar x$ the inverse-cube mean on $[m,r]$, then
$$
 \left.\partial_P\phi(a)\right|_M
 =2\int_r^a (x-\bar x)p_{\rm rec}(x)^{-3}\,dx\ge0.
$$
Increasing $P$ raises the final reciprocal at unit rate. The
compensating change in $m$ puts its removed mass back in the
middle segment. Equivalently the same global comparison follows
by choosing $P_+$ and the reciprocal $\max(1-x,P_+-a+x)$:
any other normalized reciprocal is above it on its first descending
piece, and the difference is nonincreasing on its subsequent
ascending piece. Thus the other curvature minus the candidate
curvature crosses at most once, from negative to positive.
Equal mass gives the first-cost comparison by prefix integration.
This also proves the endpoint comparison through degeneracy.

For $b=y-a\ge0$, with the least-curved right exterior, the scalar
weighted comparison is
$$
 \phi(a)-pa-\gamma a(M-p)
 +\left(p-M-\frac{\mu a}{P^2}\right)b-\omega(b/P).
$$
The last two terms are nondecreasing in $P$ at fixed $b$, using
$\mu\ge0$. Thus one can take $P=P_+$. Write
$m=(R-P_+)/2$ and $B=1-m$, so $P_+=2B+D$. The first cost of that
profile simplifies to
$$
 F(M)=2P_+/B-2-a-\log P_+.
$$
Setting $z=P_+(p-M)-\mu a/P_+$, the forward upper value becomes
$$
 V(M)=F(M)-pa-\gamma a(M-p)+\omega_*(z_+).                 \tag{1}
$$
It is finite: from $P_+\le R$ and $M\ge M_0$, a positive $z$
satisfies $z\le R(p-M_0)=p+a(p-1)<1$. The best $b$ is zero for
$z\le0$ and is $P_+ z/(1-z)$ for $z>0$.

## Convexity on the strictly forward mass range

On this two-piece profile,
$$
 M_m=2(B^{-2}-P_+^{-2}),\quad
 F_M=a-\bar x,\quad \bar x=1-2B^2/(B+P_+),
 \quad
 \bar x_M=\frac{B^3 P_+^2(2P_+-B)}{(P_++B)^3(P_+-B)}.
$$
Use $P_+/B\ge2$. The last expression is at most $P_+^2/9$ since
$2r-1\le3(r-1)$ for $r=P_+/B\ge2$. Also $M_{mm}>0$,
so $P_{+,M}<0$ and $P_{+,MM}>0$. If $z\ge0$, then
$P_{+,M}(p-M+\mu a/P_+^2)-P_+\le-P_+$, giving $z_M\le-P_+$.
Differentiating again gives
$$
 z_{MM}=P_{+,MM}(p-M+\mu a/P_+^2)
          -2P_{+,M}-2\mu aP_{+,M}^2/P_+^3\ge0.
$$
Indeed $|P_{+,M}|/P_+=B^2P_+/(P_+^2-B^2)\le2B/3$, and
$\mu a/P_+^2\le p-M<p<1$ on this branch. Hence
$$
 V_{MM}\ge -\bar x_M+P_+^2/(1-z)^2>0
$$
where $z>0$. The strictly forward region is an initial mass interval
or is empty. Its possible upper endpoint $z=0$ is unique, and
is algebraic by the formula for $P_+$. At $z\le0$ the remaining
value is strictly concave, with derivative $a-\bar x-\gamma a$.
If $\gamma\le1-1/a$, this derivative is nonnegative. A switch
inside the mass interval therefore cannot exceed its right endpoint,
so only the two mass endpoints are needed. At general $\gamma$
there is at most one extra stationary candidate on the $z<0$ branch.

For a returning trial a separate upper bound is available on any
mass interval where the indicated argument is below one. The
second term is bounded by the lower curvature model $\omega(|b|/P)$.
Since $(M-p)P+\mu a/P$ is convex in $P$, its largest value is at
one of the endpoint scales above. With $F(M)$ still the upper first
cost, the upper returning comparator is
$$
 F(M)-pa-\gamma a(M-p)+\omega_*(\max\{0,(M-p)P_-+\mu a/P_-,
                                            (M-p)P_++\mu a/P_+\}).
$$
This last bound does not claim simultaneous attainment of its two
parts. It has only one mass variable and is intended for robust
upper certificates off the forward branch.

## Unconditional concentration for the scalar dual upper problem

For any fixed $s,\gamma,\mu$ the scalar dual supremum per squared
first length is nondecreasing in the length, without the return
assumptions. Given a profile $\phi$ of length $a\le A$, use the
legitimate scaled scalar profile
$$
 \widetilde\phi(u)=(A/a)^2\phi(au/A),\qquad
 \widetilde y=(A/a)y.
$$
Its initial curvature is one and its reciprocal slope is bounded
by $a/A\le1$. Its endpoint reciprocal is unchanged, while the mass
and both first and trial coordinates are multiplied by $A/a$.
Every term in the scalar dual is multiplied by $(A/a)^2$, including
its mixed multiplier term. Thus if $C(A)$ is the scalar supremum at
length $A$, then $\sum_i E_i\le \sum_i(a_i/A)^2C(A)=C(A)$ for
$A^2=\sum_i a_i^2$. The bound over this unconstrained group is exact
as a supremum since the group may comprise one profile of length
$A$. The result also holds with a trial bound on $|y|/a$ or with
any shared single-profile restrictions preserved by this scaling.
For example a common reciprocal lower bound is preserved. If one
uses the maximum only over three-piece first profiles with their
least-curved exteriors, apply the fixed-mass, fixed-endpoint
prefix comparison to the scaled profile. It increases the first
cost and decreases the nonlinear second-ray remainder at fixed
first endpoint and trial location, so increases the dual objective.

This makes the full scalar dual for a distinguished largest term
and an arbitrary remaining group a two-profile upper problem for
all multipliers, not just in the earlier returning region. Its
unconstrained group maximum may be infinite. Continuous reciprocal
lower bounds and a trial cap allow finite evaluation.
The pure descending logarithm from the previous proposition gives
the explicit group optimum in its special return regime. The
concentration here is dual and does not assert that independently
maximizing profiles jointly satisfy the primal stationarity equations.

For compact, scaling-compatible normalized profile data there is
also an exact description of what this relaxation optimizes. Record
each profile's raw moments $(a(M-sa),a(y-a)/P^2,Z)$, where $Z$ is
its contribution to the gap before multipliers. At fixed group
norm $A$, the convex hull of physically realizable group data is
exactly the convex hull of the single-profile moments at length $A$.
The forward inclusion follows by scaling each term and using
weights $a_i^2/A^2$. The reverse inclusion follows since an actual
group may have a single term. Compactness holds, for example, with
closed bounds on reciprocals away from zero and on $|y|/a$, using
the normalized Lipschitz profiles on the relevant compact interval.

For fixed leading data, optimizing this convex hull subject to
the two stationary moments is precisely the infimum over the two
multipliers of its scalar support bound. This follows from the
compact-convex minimax theorem for the affine Lagrangian. At an
attained feasible upper optimum at most three length-$A$ moments
are needed: start from Carathéodory, and eliminate a coefficient
using a dependence between $(1,X,Y)$ for four active columns.
The gap must have zero change in this dependence or one sign
would improve the optimum. This is a characterization of the
convexified group problem. Scaling a length-$A$ profile down to
$A\sqrt\nu$ to try to realize a convex weight $\nu$ multiplies its
reciprocal slope by $1/\sqrt\nu$, so the physical converse does
not follow.

    python3 checks/check_forward_fenchel_endpoints.py
