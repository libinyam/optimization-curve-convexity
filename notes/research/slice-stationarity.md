# Coupled endpoint estimates for the affine-slice threshold

Under the assumptions of the [affine-slice comparison](slice-immediate.md),
monotone exact Newton decreases are guaranteed for
$\lambda_N\le0.953$. This includes the three types of summands
there, with their same weights and attainment assumptions.
The proof retains first-search stationarity in the bound on
the second ray's projection. It also gives a local halving
guarantee at residual at most $0.815$.

## The signed projection from first stationarity

Use the normalized product comparison of the earlier proof.
Write $p$ for the largest speed, $q$ for the norm of all
other speeds, and $t$ for the exact first time. Let $w_i$
range over those smaller speeds, with curvature mass $M_i$
up to $t w_i$, terminal reciprocal $P_i$, and scalar
minimizer $m_i$. Let $M_{\rm large}$ be the first mass of the
largest coordinate. For an overstepped coordinate
$d_i=t w_i-m_i\ge0$ and along the reverse chord
$P_i(u)\le P_i+t w_i-u$. Hence
$$
 M_i-w_i\ge \frac{d_i}{P_i(P_i+d_i)}.
$$
If $t\ge1$ and $tq<1$, then
$$
 \frac{w_i d_i}{P_i^2}
 \le \frac{w_i(M_i-w_i)}{(1+w_i)(1-tw_i)}
 \le \frac{w_i(M_i-w_i)}{(1+q)(1-tq)} .
$$
The first step uses $P_i\ge1-tw_i$ and
$m_i\ge w_i/(1+w_i)$. The second uses that
$(1+w)(1-tw)$ decreases for $w\ge0$ when $t\ge1$.

The positive weighted gradients of the overstepped small
coordinates sum to the negative gradient contribution from
the largest coordinate plus those of the understepped
smaller coordinates, by first-ray stationarity. The scalar
lower curvature bound gives
$M_{\rm large}\ge tp/(1+tp)$ and
$M_i\ge t w_i/(1+t w_i)$. Thus if the understepped
smaller group has total squared speed at most $R^2$, its
negative projection is bounded altogether by
$$
 K_{\rm stat}(t)=
 \frac{p^2(1-t/(1+tp))+R^2(1-t/(1+tq))_+}{(1+q)(1-tq)}.
                                                               \tag{1}
$$
Here the projection bounded is the magnitude of the
negative part summed over all smaller coordinates.
The trials use either $R^2=q^2$ or $q^2-w_0^2$ if the
dominant smaller coordinate of speed $w_0$ is known to be
overstepped. The latter condition follows from the previous
budget check whenever $t$ is past the comparison time.

To enclose (1) over a time interval, the first summand
uses the largest endpoint value of
$$
 J(t)=\frac{1-t/(1+tp)}{1-tq}
$$
or zero, whichever is larger. Indeed the numerator
of $J'(t)$ after clearing the squared denominator is
$q-1+2pqt-pq(1-p)t^2$. It increases up to
$1/(1-p)$, beyond which $J$ is nonpositive. Thus $J$
has no positive interior maximum. The second summand
in (1) uses the smaller time in its positive numerator
and the larger time in its denominator. Taking the
minimum with the earlier bound on the negative projection
retains both estimates.

## Bounding the dominant smaller coordinate's endpoint

The same stationarity equation bounds the first mass of
any smaller speed $w$. Lower-bound the mass of every
other coordinate and rearrange to get
$$
 M_w\le w+\frac{p^2}{w}\left(1-\frac{t}{1+tp}\right)
       +\frac{q^2-w^2}{w}\left(1-\frac{t}{1+tq}\right).
                                                               \tag{2}
$$
For a box one may replace the last two parentheses by
their positive parts. The first reciprocal lies below
the lower-curvature chord envelope
$\min(1+u,P_w+tw-u)$, so
$$
 M_w\ge 1+\frac{1}{P_w}-\frac{4}{1+P_w+tw}.                       \tag{3}
$$
This follows by integrating the two inverse squares up to
their crossing. At any fixed $tw$ it decreases on
$P_w\le1+tw$. For a box use a lower length in (3), an
upper mass in (2), and bisect below the reciprocal
$1+$ lower length. Every value where (3) strictly exceeds
the upper mass is a valid lower bound on $P_w$.
Also keep the initial-envelope lower bound $P_w\ge1-tw$.

In particular let $P_-$ be this lower bound for the
dominant smaller coordinate, and let $D_-$ bound its
overstep distance and $D$ its absolute distance to its
scalar minimizer. These use (3) of
[the preceding comparison](slice-immediate.md) for scalar
minimizer positions. This coordinate contributes at most
$wD_-/P_-^2$ to the negative projection, and at most
$w(1/P_-+D/P_-^2)$ to the dual norm at the product minimizer.
For the norm use the Lipschitz bound between the endpoint
and the scalar minimizer. For the remaining smaller
coordinates reuse the old bounds with their combined
squared norm bounded by $q^2-w^2$. Take the minimum of the
resulting bounds and those without this division. No
concentration assumption is imposed on the other coordinates.

## Exact budget coverage

Retain the earlier scalar estimates for the first comparison,
covering $\lambda\le0.95$ by the preceding theorem.
In the enlarged band the original proof for
$p\le0.75$ and for large-coordinate scalar minimizing time
at most $1.4$ still applies. For scalar time between $1.4$
and two use the same trial at one. The large-coordinate
charge is greater than $0.06$ and the smaller group's
upper comparison is less than $0.06$. These outward
checks replace the older looser common constant $0.03$.

The remaining cases use the comparison time $s$ with
$B(q,s)<P(p)$ from the earlier proof, covering the truncated
trial whenever $2\le m/p<2s$. Otherwise a failure requires
the same budget $E_1+E_t+E_2+C<E$.
For each largest-speed box bound $E$ above by $M$ and use
a $1/20$ mesh for $E_1/M,E_t/M$. Retain the residual
allowance jointly for $C$ and $E_2$. If a remaining $C$
interval is $[C_-,C_+]$, first cap the dominant smaller
speed deficit and the time by $C_+$. The second residual
can spend at most the remaining allowance minus $C_-$.
The verifier recursively bisects the $C$ interval whenever
needed. The part of the time interval up to $s$ uses the
old projection bound at $s$. For times beyond $s$, the
verifier splits time and applies (1)--(3), thereby using
one first time for all the endpoint restrictions.
All scalar bounds, comparisons, and split endpoints use
outward rational arithmetic. The outer bands give 3 and 4
scalar-only boxes, and the central band gives 18
shared-stationarity boxes.

## Persistence at the larger decrement

The first-remainder comparison of the preceding proof now
gives $r_{N+1}\le0.815$. For the short cases this follows
from residual halving and the initial residual bound
$r_N<1.63$. For the other cases the same $A_1+B_1$ trial
comparison is checked with 11 adaptive largest-speed boxes.

For any later point with residual at most $0.815$, a
halving failure would give $\delta<0.4075$ and hence
$\lambda<1.193$, since $\omega(1.193)>0.4075$.
Use the low-residual argument of the sharp halving proof.
If a speed exceeds $0.85$ and its scalar minimizing time
is less than $0.8$, the old time $0.65$ works with the
new norm cap. The two portions of its lower decrease
are each greater than $0.4075/2$.

Otherwise use time $s=0.8$. If the companions of the
positive scalar contributor all have speed at most $c=0.85$,
their decrease is at least
$$
 q^2\left[s-\frac{\omega_*(s\min(q,c))}{\min(q,c)^2}\right].
$$
Use its continuous value at zero. This follows from the
monotonic ratio $\omega_*(z)/z^2$. Up to $c$ the right
side is concave in $q^2$, and above $c$ it is increasing,
so endpoints of the truncated interval suffice.
If there is a companion with speed above $c$, there can
only be one since $1.193^2<2c^2$. Its scalar minimizing
time is at least $s$ in this case. Its decrease is at least
$\log(1+s c)-s c/(1+s c)$ by integrating the lower
curvature backwards from its nonpositive trial derivative.
The other companions each have nonnegative trial decrease.
These two companion bounds replace the old uniform
remaining-norm bound in the last low-residual test.
The same scalar excess comparison in 100 intervals
then contradicts $\delta<0.4075$. This reasoning also
applies to a scalar comparator truncated toward an
attained global minimizer, as in the earlier proof.
Once residual is at most $0.815$, it stays there.
Consequently all comparisons after the first are monotone.

    python3 checks/check_slice_stationarity.py
