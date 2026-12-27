# Ray lengths at fixed cost and terminal tangent scale

Fix an attained line minimum reached along a Newton ray or its
remaining segment. In the initial unit axial coordinate let the
initial local axial decrement be $0<a<1$, the distance be $T$,
and the normalized reciprocal curvature be $p(t)=f''(t)^{-1/2}$
with $p(0)=1$ and $p(T)=\rho$. Write $L=\int_0^T dt/p(t)$,
$Q=\int_0^T t\,dt/p(t)^2$, and $\Delta=Q-\omega(a)$.
As in [the fixed-cost bounds](arc-cost.md), in the backward decrement
clock $s\in[0,a]$ put
$$
 d\mu(s)=\frac{2\,ds}{1-s^2},\quad H(s)=\log\frac{1+s}{1-s},\quad
 D(s)=H(s)-2s,\quad C=\log((1+a)\rho).
$$
The scalar control $0\le\theta\le1$ satisfies
$$
 C=\int\theta\,d\mu,\qquad \Delta=\int s^2\theta\,d\mu,\qquad
 L-\log(1+a)=\int s\theta\,d\mu . \tag{1}
$$

**Proposition.** At fixed $a,C,\Delta$, the simultaneous sharp
upper bounds on $(T,L)$ use $\theta_+=1_{[l,h]}$ with
$$
 H(h)-H(l)=C,\qquad D(h)-D(l)=\Delta . \tag{2}
$$
The simultaneous lower bounds use $\theta_-=1-1_{[l',h']}$, where
$(l',h')$ solve (2) for $(H(a)-C,D(a)-\Delta)$. With interior mass,
these intervals are unique. For a mass $m$ and second moment $d$
in either interval problem, put $w=(m-d)/2$ and
$k=\tanh(m/2)$. Then the endpoints are
$$
 l=\frac{\sqrt{w^2+4(1-w/k)}-w}{2},\qquad h=l+w. \tag{3}
$$
The same formula defines $(l',h')$ for the complement data. In
particular
$$
 \begin{aligned}
 e^{L_+}&=(1+a)\frac{1-l^2}{1-h^2},&
 T_+&=1-\rho+\frac{2(h-l)(1+h)}{(1+a)(1-h)},\\
 e^{L_-}&=\frac{1-h'^2}{(1-a)(1-l'^2)},&
 T_-&=\rho-1+\frac{2(h'-l')(1-h')}{(1-a)(1+h')}.
 \end{aligned} \tag{4}
$$
For zero or full mass the only scalar control is $0$ or $1$, which
respectively gives $(T,e^L,\rho)=(a/(1+a),1+a,1/(1+a))$ or
$(a/(1-a),1/(1-a),1/(1-a))$. With interior mass, the admissible
range of $\Delta$ is exactly the second moments of the leftmost
and rightmost intervals of that mass, including the endpoints.
All statements about sharpness refer to the closure of scalar
$C^3$ data. The necessary inequalities require only the segment
on which the exact search minimum is attained.

**Proof.** The three equations (1) follow by substituting $B=(2s/(1-s^2))\theta$
in the backward-clock identities. Set $y=H(s)$, so $d\mu=dy$.
Among all densities in $[0,1]$ of mass $C$, the left and right
intervals in $y$ minimize and maximize the integral of the strictly
increasing function $s(y)^2$. The second moment of an interval of
width $C$ is strictly increasing with its left endpoint, so (2)
has a unique solution for every admissible $\Delta$. The same
holds for the complement. Subtracting the equations gives $h-l=w$,
and the difference formula for hyperbolic tangent gives
$(h-l)/(1-hl)=k$. This yields (3).

The affine function of $s^2$ given by $(s^2+hl)/(h+l)$ agrees
with $s$ at $l,h$. Its difference from $s$ has sign $+$ outside
and $-$ inside the interval. Subtract its integral using the two
fixed moments. This gives $L\le L_+$ and the exact error formula
$$
 (l+h)(L_+-L)=\int |(s-l)(s-h)|\,|\theta-\theta_+|\,d\mu. \tag{5}
$$
Apply the same argument to $1-\theta$ to get the lower dual and
$(l'+h')(L-L_-)$ with $|\theta-\theta_-|$ on the right. Integrating
the two controls gives $e^{L_+}$ and $e^{L_-}$ in (4).

The upper control has affine reciprocal slopes $-1,+1,-1$.
The middle piece has affine speed $(1+h)/((1+a)(1-h))$ in the
$s$ clock, since the initial piece has speed $1/(1+a)$. Adding
its middle length twice to $1-\rho$ gives $T_+$. The lower
control reverses the slopes and has middle speed
$(1-h')/((1-a)(1+h'))$. This gives $T_-$. To prove these are the
bounds at fixed cost, first fix the actual $T$. Between the upper
and lower endpoint envelopes for $p$, clip a line of slope $+1$
to give the gradient integral $a$. The endpoint values of its
intercept give the two envelopes, so varying the intercept gives
an exact match. If the lower envelope vanishes, its reciprocal
square integral diverges, so the interpolant with finite integral
is still positive. Against the clipped profile, the actual
$p$ is above the initial piece and below the final piece, and
their difference is nonincreasing on the slope-$+1$ piece. The
curvature difference is therefore nonpositive and then
nonnegative, with integral zero. If $t_c$ separates the signs,
the excess of the actual first moment over the clipped first
moment is exactly $\int_0^T |t-t_c|\,|p^{-2}-p_*^{-2}|\,dt$.
A line of slope $-1$ gives the reversed comparison. Degenerate
pieces use the same sign argument. In either comparison zero
excess forces identical profiles by continuity.

For the first clipped profile, viewed as the family indexed by
$h$ at fixed $C$, the middle time is
$k(1+h)^2/((1+a)(1-kh))$. It strictly increases with $h$, as does
its cost. For the reversed profile the middle time is
$k'(1-h')^2/((1-a)(1-k'h'))$, where $k'=\tanh((H(a)-C)/2)$.
Its derivative has the sign of $-2/(1-h')+k'/(1-k'h')<0$,
and the actual (complemented) cost also decreases in $h'$.
Consequently each clipped cost increases strictly with $T$.
Inverting the two fixed-$T$ comparisons proves (4) at fixed cost.
This argument includes an endpoint of the cost range, when the
profiles agree. Equality in the length or distance bound forces
the appropriate clipped profile. The values with corners follow
by smoothing the controls as in the fixed-cost proof. At an
interior admissible moment pair $(C,\Delta)$ the smoothing can
preserve both moments exactly: select smooth admissible controls
whose moment vectors form a triangle around $(C,\Delta)$, by
first choosing densities with vectors in the interior of the
feasible region and then smoothing. Mixing an approximation to
$\theta_+$ or $\theta_-$ with a point of this triangle by a factor
tending to zero restores both moments. At a boundary moment pair
the unique clipped control is interpreted in the closure of all
ray data. The smooth extensions give closed one-dimensional
objectives with attained minima as in the fixed-cost proof.

## Transverse rigidity with the terminal scale fixed

For a comparison vector ending orthogonally at $X_1$, use the
frame and $S=\max\{|U-T|,|z_1V_1-zV|/a\}$ of the
[axial shear bound](axial-shear.md). Take one of the two extremal
controls, let $l,h$ denote the corresponding interval endpoints
(including for the complement), and put
$$
 E=|\theta-\theta_*|,\qquad
 F=\int |(s-l)(s-h)|E,d\mu,qquad d(s)=\min(|s-l|,|s-h|).
$$
The loss $F$ is exactly the appropriate side of (5). The formula
$u=(1-2\theta-s)/(1+(2\theta-1)s)$ gives
$b^2\le 1-u^2\le 4(1+a)E/(1-a)$, regardless of which saturated
value occurs. Since $|(s-l)(s-h)|\ge d(s)^2$ and $d\mu\ge2ds$,
for any $r>0$ Cauchy–Schwarz gives
$$
 \int_0^a\sqrt E\,ds \le 4r+\sqrt{2F/r}.
$$
In fact the union where $d<r$ has length at most $4r$ and
$\int_{d\ge r}d^{-2}ds\le4/r$ by covering the two centers by four
half-lines. Thus, using $r=F^{1/3}/2$ when $F>0$,
$$
 \int_0^a|b|\,ds \le 8\sqrt{\frac{1+a}{1-a}}F^{1/3}. \tag{6}
$$
For fixed distinct switches $g=h-l>0$ the stronger bound
$$
 \int_0^a\sqrt E\,ds\le 4r+\sqrt{(4F/g)\log(a/r)},\qquad 0<r<a,
 \tag{7}
$$
follows because the distance to the farther switch is at least
$g/2$ and $\int_{d\ge r}d^{-1}ds\le4\log(a/r)$.

In the decrement clock $dt/d(-s)=p/(1+s u)$. The exact transport
identities therefore give
$$
 S\le\frac{2}{1-a}\sup_{0\le s\le a}(p(s)V(s))\int_0^a |b|\,ds.
$$
For example $pV\le V e^{2L}$ by the initial bounds on each
logarithmic derivative. Consequently either length extremum
forces zero signed gradient transport and zero shear. At $X_0$
of a first-comparison failure one instead has
$z_1V_1>q+\omega(V_1)$ and $z=0$. Formulas (5)–(7) give positive
loss from both length envelopes at that state. They use no
Dikin feasibility or closedness of the original function.

    python3 checks/check_conditional_arc.py

The reciprocal-curvature clipping comparison follows the scalar
interpolation framework of [Rubbens et al.](https://arxiv.org/abs/2506.22764).
The backward decrement variables are related to the local Newton
control formulation of [Hildebrand](https://arxiv.org/abs/2003.08650).
Here the two fixed moments give explicit conditional length extrema
and a loss identity that also controls mixed-cubic transport.
