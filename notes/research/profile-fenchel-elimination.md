# Algebraic elimination in the first-mass and second-ray dual

Use the [finite slice comparison](finite-slice-profiles.md) at a fixed
first time $t$ (write $s=1/t$ in first-length coordinates). Given first
lengths $a_i$, put $S=\sum_i a_i^2$, $\lambda=s\sqrt S$ and
$h_i=a_i/P_i^2$ at the first endpoint. The first and second stationarity
constraints are
$$
 \sum_i a_i(M_i-sa_i)=0,\qquad \sum_i h_i(y_i-a_i)=0.
$$
For arbitrary real multipliers $\gamma,\mu$ for these equalities, the
immediate gap is bounded above by the sum of the scalar maxima of
$$
 2\phi_i(a_i)-\phi_i(y_i)+sa_i(y_i-2a_i)
  -\gamma a_i(M_i-sa_i)-\mu h_i(y_i-a_i).                 \tag{1}
$$
The scalar forms and their contributions retain their original weights.
One can restrict $y_i$ to $[-Y_i,Y_i]$ with any bound valid at the
optimizing trial. For example, the uniform bound in
[coalescence](weak-profile-coalescence.md) gives $Y_i=(T+B)sa_i$
when $\lambda\le\Lambda<1$. A finite trial-coordinate cap also keeps
the dual bound finite for every multiplier, including when the
uncapped Fenchel term would be infinite.

The following elimination applies to each term, at fixed first length
$a>0$, reciprocal endpoint $P>0$, and $(s,\gamma,\mu,Y)$.
The admissible endpoints have $|P-1|\le a$. Any extra restriction on
first mass to a closed bounded interval is allowed.

## First mass and feasible shape interval

The three-piece profile has first descending length $m$, middle
ascending length $\ell=(a+P-1)/2$, and final descending length
$a-m-\ell$. The case $\ell=0$ is the single decreasing line, and
$\ell=a$ is the single increasing line. Otherwise let $B=1-m$ and
$C=B+\ell$. The exact curvature mass is
$$
 M=1/P-1+2\ell/(BC).                                     \tag{2}
$$
It is strictly increasing in $m$, between the allowed endpoints
$0\le m\le a-\ell$ with $m<1$. The smallest value is
$1+1/P-4/(1+a+P)$. Writing $d=1+a-P$, its excess over the
initial lower-curvature line integral $a/(1+a)$ is exactly
$$
 \frac{d^2}{(1+a)P(1+a+P)}.                              \tag{3}
$$
The upper reciprocal envelope $\min(1+x,P+a-x)$ is the unique
minimum-mass profile, and simultaneously minimizes any integral
of curvature with nonnegative weight. The mass cap $M\le \overline M$
therefore restricts $B$ to the feasible half-interval
$$
 B\ \ge\ \frac{\sqrt{\ell^2+8\ell/(\overline M+1-1/P)}-\ell}{2}
$$
when the denominator is positive. A nonpositive denominator is
infeasible for $\ell>0$. A lower bound on $M$ is imposed by the same
monotone inversion, or is automatic if below the smallest mass.

The same endpoint defect controls the first cost. Set $h=d/(1+a)$.
The minimum-mass tent also has minimal first weighted curvature
integral. Its first cost is
$$
 \phi_0(a)=\omega(a)-\log(1-h)-\frac{h}{1-h/2}.
$$
Indeed the two envelopes differ on the last $d/2$ and their
weighted difference is
$\int_0^{h/2}u[(1-h+u)^{-2}-(1-u)^{-2}]\,du$.
This is a simultaneous sharp bound with (3).

At prescribed $M,P$ the clipped comparison profile gives the
**largest** first cost, and its exact surcharge over the tent
is rational in the breakpoint and mass:
$$
 \phi_m(a)-\phi_0(a)=(a-1)(M-M_0)
             +4\ell\left(\frac1{B+\ell}-\frac1{1+\ell}\right),
 \qquad M_0=1+1/P-4/(1+a+P).
$$
In fact the derivative of $\phi_m(a)$ with respect to $M$ is
$a-\bar x$, where $\bar x=1-2B^2/(2B+\ell)$ is the middle
segment's inverse-cube mean. This follows from (4) applied to
the first cost alone. Integrating in $m$ gives the display.
Since $\bar x$ strictly increases with $m$, this sharp upper
cost is strictly concave in the mass when the shape interval
has positive length. The sharp lower cost at fixed $M,P$ is
$aM$ minus the sharp upper cost for the reversed, normalized
data $(a/P,1/P,PM)$. Indeed normalize the reversed reciprocal
by $p(a-Pu)/P$ and change variables in the weighted integral.
Both envelopes are attained by the corresponding Lipschitz
profiles, with uniqueness by the original prefix comparison
and its reverse when the mass is interior. The formulas also
give bounds for smooth profiles by approximation.

## Eliminating the second trial and the breakpoint

Put $\alpha=sa-\mu a/P^2$. At fixed $m$ the unique maximizing
$y$ in (1) is the inverse of $\phi_m'$ at $\alpha$, clipped to the
permitted interval. If $\alpha$ lies beyond the clipped derivative
range, take the corresponding endpoint. For an unclipped maximizing
$y$, the first region $y\le m$ has $y=\alpha/(1+\alpha)$. The
left exterior coincides with its descending line. In the other
regions the reciprocals and locations are
$$
 \begin{array}{c|c|c}
 \text{region} &D=p_m(y)&y\\ \hline
 m\le y\le m+\ell& B/[2-(1+\alpha)B]& 2m-1+D\\
 m+\ell\le y\le a &(\alpha-M+1/P)^{-1}& a+P-D\\
 a\le y &(M+1/P-\alpha)^{-1}&a-P+D .
 \end{array}
$$
Every region test and clipped endpoint test can be decided by
rational inequalities in $B$ with nonzero denominators. An
endpoint crossing may be included on both neighboring regions.

The shape-dependent optimized objective is
$V(m)=2\phi_m(a)-\gamma a M+\max_{|y|\le Y}(\alpha y-\phi_m(y))$
up to an additive constant. By the envelope theorem and
$\partial_m p_m=-2$ on the middle segment, it has derivative
$$
 V'(m)=4\int_m^{m+\ell}\!\frac{2(a-x)-(y-x)_+-\gamma a}{p_m(x)^3}\,dx .
                                                               \tag{4}
$$
This also holds for clipped $y$, by uniqueness of the maximizer
and continuity at the region crossings. Denote the positive
integral of $p_m^{-3}$ on the middle segment by $J$.
The corresponding mean position is
$$
 \bar x=1-\frac{2B^2}{2B+\ell}.
$$
Writing $\theta=(2-\gamma)a$, the exact derivative divided by
$4J$ is $\theta-2\bar x$, $\theta-y-\bar x$, or
$$
 \theta-2\bar x-\frac{C^2(D-B)^2}{D\ell(2B+\ell)}
$$
according as $y\le m$, $y\ge m+\ell$, or $m<y<m+\ell$.
The last term is the exact weighted mean of $(y-x)_+$, obtained
by integrating from $B$ to $D$ in reciprocal coordinates.

Thus on every region the derivative sign is a polynomial sign
with a positive denominator. When the maximizing $y$ is in the
middle region put $R=2-(1+\alpha)B>0$ in the displayed expression;
its numerator after multiplying by $R\ell(2B+\ell)$ has degree
at most five in $B$. If $y$ is clipped inside this region, use
$D=2B+y-1$, giving degree at most four. To the left the degree is
at most two. To the right, the formulas involving $M$ in (2)
give degree at most four; a clipped constant is simpler.
Consequently, with the bounded mass constraint, the exact
scalar maximum is found among the interval endpoints, the
algebraic region boundaries, and roots of degree at most five
of these ordinary polynomials. On any region with identically
zero numerator, one endpoint suffices. The value at a candidate
requires only the original scalar piece integrals and logarithms.
This eliminates a continuous first-shape search at fixed endpoint
in addition to eliminating its second trial. For rational data,
all candidates are algebraic and strict comparisons can use
outward enclosures of their values. The endpoint $P$ and the
external multipliers are still optimization variables.

There is a useful convex subregion. If the scalar trial is unclipped
and lies at or beyond the end of the middle segment, then its
derivative in the first mass is $y_M=-D^2$ on either adjoining
piece. Thus in this region $V_{MM}=D^2-\bar x_M$, where
$$
 \bar x_M=\frac{2B^3(B+\ell)^3}{\ell(2B+\ell)^3}.
$$
In particular an interior mass maximum is impossible if $P\ge1$
and $\ell\ge1/2$: one has $D\ge P$, and $B\le1$ bounds
$\bar x_M$ by $2(1+\ell)^3/[\ell(2+\ell)^3]$. The latter decreases
in $\ell$ and is $108/125<1$ at $1/2$. The test leaves the clipped
regions and boundary multipliers in the candidate set.

## A boundary test when the signed dual term is favorable

Consider an interior candidate with positive lengths of all three
pieces, with no active mass or endpoint constraint. If $V_m=0$,
the weight $W(x)=2(a-x)-(y-x)_+-\gamma a$ in (4) is strictly
negative at the end of the middle segment and afterwards, since
it strictly decreases and has a zero weighted average there.
At fixed $m$, increasing $P$ increases the reciprocal at unit rate
on the final descending piece and on the right exterior; the
other pieces remain unchanged to first order. The contribution
of the final piece to $V_P$ is strictly positive by the sign of $W$.
The right exterior contributes a nonnegative amount if traversed.
The derivative of $-\mu h(y-a)$ is $2\mu a(y-a)/P^3$.
Hence if $\mu(y-a)\ge0$ the endpoint derivative is strictly
positive. Such a state cannot maximize the individual dual term.
This includes a forward second displacement whenever $\mu\ge0$.
The test allows a clipped second displacement and leaves any active
mass face in the candidate set.

    python3 checks/check_profile_fenchel_elimination.py
