# A common-multiplier certificate for affine-slice comparisons

The certificate covers initial decrement at most $0.956$ for a
nonincreasing exact Newton decrease tail in the attained affine-slice
classes. It applies to the scalar sums, matrix pencils, and hyperbolic
barriers in the [earlier comparison](slice-immediate.md), with the
same positivity, weight, and attainment assumptions. The proof uses
the [scalar dual and its mass endpoints](forward-fenchel-endpoints.md)
for the first comparison, and a separate residual test for continuation.

## The only states needing a dual witness

Use the earlier three-piece two-ray scalar comparison. Let $p$ be the
largest initial scalar speed, $q$ the norm of the others, and $t$ the
exact first time. Write the common scalar comparison trial time as
$s_0$. It suffices to certify the first comparison at exactly
$\lambda=0.956$. Indeed if $0<\lambda<0.956$, multiply the objective
by $(0.956/\lambda)^2$. This preserves the class and attainments,
scales the Newton decrement by $0.956/\lambda$, and leaves the exact
Newton rays, minimizing times, and signs of the decrease comparisons
unchanged. At zero decrement the trajectory is stationary. At the
fixed decrement the remaining state parameters are $p,t$ with
$q^2=0.956^2-p^2$.

The previous short cases persist at the new upper decrement by rational tests:
use time $0.85$ if $p\le0.75$. For $p>0.75$, use $0.7$ if the
largest-coordinate minimizing time is at most $1.4$, and time one if
it is between $1.4$ and two. The latter comparison has a largest
coordinate charge greater than $0.06$ and a companion contribution
smaller than $0.06$. These statements follow from the scalar endpoint
models and the short-case proof in the previous theorem.

For the other states choose any $1\le s_0\le3.5$ with $s_0 q<1$
and $B(q,s_0)<2\log(1+p)-\log(1+2p)$. This also excludes the case
where the largest-coordinate minimizing time is between two and
$2s_0$, by truncating to half its minimizing time. The same test
with $q$ replaced by the upper norm bound on its box is used in the
code. In the remaining case a strict failure implies
$$
 2[D(t)-D(s_0)]< E,
 \qquad E=A(p,s_0)+\max(0,B(q,s_0)),
$$
by the earlier residual comparison, where $D$ is first-ray decrease.
The verifier uses an outward upper bound on $E$ from the two endpoints
of the largest-speed interval. This follows by convexity in squared
speed as in the baseline proof. A nonpositive bound excludes the box.

When $t\le s_0$, curvature along that part of the first ray is at
least
$$
 H_0=\frac{p_-^2}{(1+s_0p_-)^2}+\frac{q_-^2}{(1+s_0q_-)^2}
$$
using the lower speed endpoints. First stationarity gives
$2[D(t)-D(s_0)]\ge(s_0-t)^2H_0$. When $t\ge s_0$, integration of
the same lower curvature envelope with weight $v-s_0$ gives the lower
charge
$$
 2\omega_*\!\left(\frac{(t-s_0)p_-}{1+tp_-}\right)
 +2\omega_*\!\left(\frac{(t-s_0)q_-}{1+tq_-}\right).
$$
The verifier uses the positive terms through degree seven. Both
bounds are rational at a box endpoint, and the second is increasing
in $t$. The standard upper curvature model on the first Newton ray
gives $t\ge1/(1+\lambda)>1/2$. An independent first-speed subdivision
verifies the upper time exclusion from time four onward.

## A witness for each remaining state box

Use first lengths $a=tp$, $A=tq$ and rate $s=1/t$. At a witnessed
box $A<1$. The leading curvature mass is in the interval with
endpoints
$$
 M_- = \max\left(\frac{a}{1+a},\ p+\left(s-\frac1{1-A}\right)\frac{A^2}{a}\right),
 \qquad
 M_+ = p+\left(s-\frac1{1+A}\right)\frac{A^2}{a} .
$$
This follows by summing the companion curvature bounds
$a_i/(1+a_i)\le M_i\le a_i/(1-a_i)$ and using first stationarity.
If $a<1$, also cap $M_+$ by $a/(1-a)$. The companion upper support
is that of one length-$A$ profile by normalized dual concentration.
This uses its full admissible shape domain. In particular the leading
stationarity mass cap is not mistakenly imposed on the companion
support after concentration.

Each witness gives a rational mixed multiplier $\mu\ge0$, first-mass
multiplier $\gamma$, and cut $L$. The two scalar dual suprema are
certified strictly below $L$ and $-L$ on the entire state box. Their
sum bounds the original immediate gap, since the two common
multipliers cancel by stationarity. The stored numbers only select
multipliers and cut values. No heuristic maximizer or sampled value
is accepted as a proof.

### Leading support

For each first mass $M$ the first cost is at most the two-piece
cost $F(M)$ at the upper endpoint $P_+(M)$. For $a\ge1$ the forward
maximum is certified at the two ends of the mass interval on the
strictly forward part, using the strict convexity proposition. Any
additional switch with zero displacement is already included in
the returning bound. That bound encloses $F(M)-sa^2-\gamma a(M-sa)$
and adds $\omega_*(w_+)$, where the worst effective radius $w$ on
$[P_-(M),P_+(M)]$ is the greater endpoint value of
$(M-sa)P+\mu a/P$. The backward loss model is
$\omega(|b|/P)$ and the radius is less than one throughout each
accepted subinterval. When $a<1$, the same bound also includes
forward values, with radius $P(sa-M)-\mu a/P$. This is nonpositive
when $M\ge sa$ and increasing in $P$ otherwise, so the endpoint
rule remains valid for that coarser bound. Interval refinement in
the scalar mass parameter verifies the resulting expressions.

### Companion support

Parameterize the three-piece length-$A$ companion by the middle
fraction $f\in[0,1]$ and initial fraction $r\in[0,1]$ of the remaining
length. Thus $m=A(1-f)r$, $\ell=Af$, and the final descending
length is $d=A(1-f)(1-r)$. Write $B=1-m$, $C=B+\ell$, and $P=C-d$.
Its first cost is evaluated using the exact identity
$$
 \phi(A)=-A-\log P+(A-1+2B)X,\qquad X=2\ell/(BC),
$$
which is the mass surcharge from the prior proposition simplified.
Let $u=sA-M-\mu A/P^2$. If $u\ge0$, the forward optimization
contributes $\omega_*(Pu)$ beyond the first cost and linear terms.
Otherwise optimize going backward on the reciprocal pieces with
slopes $+1,-1,+1$, starting at radii $P,C,B$. The last piece merges
the first descending piece with the unchanged left exterior.

On a backward piece with starting radius $R$, length $b$, signed
slope $\sigma\in\{-1,1\}$, and effective initial derivative $v$,
maximize $v x-\omega(\sigma x/R)$ for $0\le x\le b$. Its unconstrained
maximizer, if positive and finite, is $R^2v/(1-\sigma Rv)$.
Hence the exact capped maximum comes from a scalar endpoint or
$\omega_*(-\sigma Rv)$. To upper bound it use upper interval endpoints
for $v,R,b$, since the objective increases with $R$ and $v$ and
the admissible interval grows with $b$. On crossing a finite piece,
the increase in accumulated value is $vb-\omega(\sigma b/R)$ and
the remaining derivative decreases by $b/[R(R+\sigma b)]$.
A piece can be skipped afterwards if the derivative is already
nonpositive there. This is a bound for the actual optimized
return, retaining the two curvature changes before the left exterior.

The companion covers may use a sign of an interval derivative
in $r$ or $f$ to check a face. They may also use the center value
plus derivative radii. The derivatives are both envelope derivatives:
for $W(x)=(2-\gamma)A-2x-(y-x)_+$, the derivative in $m$ at fixed
$\ell$ is $4\int_m^{m+\ell}W p_{\rm rec}^{-3}$. The derivative in
$\ell$ at fixed $m$ is $-4\int_{m+\ell}^A W p_{\rm rec}^{-3}$,
plus the exterior integral $4\int_A^y(y-x)p_{\rm rec}^{-3}$ for
$y>A$, and $4\mu A(y-A)/P^3$. These are enclosed by the piece means
and trial-coordinate ranges, and transformed by the chain rule to
$r,f$. A face reduction is on their full unit square. An interval
without a safe derivative can still use value bounds or subdivision.
All logarithms, roots and comparisons are outward Arb enclosures
at 82 bits, with rational split coordinates and multipliers.

## The entire tail

The preceding first-remainder trial, checked with the new upper
decrement, gives $r_1\le0.8475$. Its two short cases use the earlier
halving argument and an initial residual below $1.695$. The other
cases use the earlier scalar $A_1+B_1$ comparison at the selected
trial time. The low-residual first-halving argument then applies
with the updated constants below, giving halving at all points
with residual at most $0.8475$.

If halving failed, then $\lambda>0.948$ by the earlier uniform
halving theorem. Also $\delta<0.42375$ gives $\lambda<1.2224$ by
$\omega(1.2224)>0.42375$. In the branch with a speed above $0.828$
whose scalar minimizing time is short, meaning below $0.8125$,
use trial $0.647$ when the largest speed is at most $1.16$. The
short coordinate cannot give a positive scalar excess. A positive
contributor would have speed above $0.663$ by the small-speed
comparison, and the rest would have norm in $(0.828,1.045)$.
The two lower decreases each exceed $0.211875$, checked with the
previous scalar excess lemma and companion norm endpoints. If
the largest speed exceeds $1.16$, it is the only possible short
coordinate above $0.828$ by the norm cap. Use time $0.63$.
The short coordinate has nonpositive excess by its endpoint
comparison or the middle case, and the remaining squared norm
is at most $1.2224^2-1.16^2$. Its scalar comparisons are negative
at the resulting norm endpoint.

In the other branch use time $0.8125$, with companion cutoff
$0.8644$. At most one companion is above the cutoff, and then its
minimizing time is at least the trial time. The lower bound on
its decrease is $\log(1+sc)-sc/(1+sc)$, as in the previous
low-residual proof. Since $B(0.828,s)<0$, any positive scalar
contributor has minimizing time greater than $2s$ by the scalar
middle comparison. Below the companion cutoff use the norm
bound $s q^2-q^2\omega_*(s\min(q,c))/\min(q,c)^2$. The same
scalar excess comparison is checked on a rational cover of
positive-contributor speeds from $0.75$ to $1.2224$.
These cases give the contradiction to failure of halving.
Residual stays below $0.8475$ at all subsequent iterates, so
all their decrease comparisons are monotone.

    python3 checks/check_slice_dual_cover.py
