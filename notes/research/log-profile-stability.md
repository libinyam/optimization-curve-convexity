# Local stability of the two-log critical profile

Use the [finite scalar profile coordinates](finite-slice-profiles.md)
and the [critical two-log start](weighted-two-logs.md). The first
lengths $a_+,a_-$ have ratio $v=v_*$. The extremal reciprocal
curvatures on the first segments are $p_i(x)=1+\sigma_i x$, with
$\sigma_+=1$, $\sigma_-=-1$. The following local tests concern the
best gap over affine second coefficients, at the **same** first
decrement and length ratio.

1. In a neighborhood of $(\lambda_*,v_*)$, changing the slopes of
the two first profiles sufficiently little in the $L^1$ norm can
only make that gap smaller unless both first profiles are unchanged.
This includes arbitrary small shifts of all breakpoints in the
three-piece reciprocal formulation. The statement uses the best
possible exterior comparison, so it bounds any actually feasible
second trial with those first profiles.
2. Keep the two leading first profiles logarithmic and add any
finite number of profiles with small sum of squared first lengths.
Rescale the two leading lengths together to restore the original
decrement, keeping their ratio. At the critical start the best gap
is at most $-1.02\sum_j a_j^2+o(\sum_j a_j^2)$, uniformly in the
extra profiles and their number. A strict negative coefficient also
holds uniformly for the leading pair in a sufficiently small
neighborhood. Consequently perturbing both leading profiles locally
and adding weak terms cannot improve the two-log gap at the same
decrement and length ratio.

## Shape variations at fixed decrement

Write $\phi_i(0)=\phi_i'(0)=0$ and $\phi_i''=p_i^{-2}$.
Let $S=\sum_i a_i^2$, $M_i=\phi_i'(a_i)$, and
$s=\sum_i a_i M_i/S$, so that $\lambda=s\sqrt S$.
Use the optimal second trial $b$ given by the finite profile
multiplier. Put $y_i=a_i+b_i$, $P_i=p_i(a_i)$, and $h_i=a_i/P_i^2$.
Then $h^Tb=0$, and the gap is the maximum in $b$ of
$$
 V(b)=2\sum_i\phi_i(a_i)-\sum_i\phi_i(y_i)+s(a^Tb-S).
$$
Use the multiplier convention $\phi_i'(y_i)=s a_i-\mu h_i$,
so that the Lagrangian is $V(b)-\mu h^Tb$. At the critical pure
logarithmic start $0<y_-<a_-$, $y_+>a_+$, and $\mu>0$.
Let $\kappa=\partial_\lambda G(\lambda_*,v_*)$ be the derivative
of the **unscaled** gap at fixed $v$. The logarithmic scalar
comparison in these coordinates agrees with the two-log comparison
because there are two independent forms and a one-dimensional
mixed-orthogonal direction. Also the ratio of first lengths equals
$v$ for the unit-weight starting pair.

Replace the slope $\sigma_i$ over a tiny interval of length
$\epsilon$ beginning at $\xi\in[0,a_i]$ by $-\sigma_i$.
At $\xi=a_i$ interpret this as a left-ending interval. The first
variation of reciprocal curvature is $-2\sigma_i$ after $\xi$;
it is continued on the least-curved exterior if $y_i>a_i$.
The curvature variation is therefore $4\sigma_i p_i(x)^{-3}$ there.
By the envelope theorem the gap variation at fixed lengths is
$2\dot\phi_i(a_i)-\dot\phi_i(y_i)+(a^Tb-S)\dot s-\mu b_i\dot h_i$.
Rescaling both first lengths to maintain $\lambda$ subtracts
$\kappa\sqrt S\,\dot s$. Since
$\dot s=a_i\dot M_i/S$, the net score per unit flipped length is
$$
 \begin{aligned}
 J_i(\xi)=4\sigma_i\bigg[&2\int_\xi^{a_i}\frac{a_i-x}{p_i(x)^3}\,dx
   -\mathbf1_{\xi<y_i}\int_\xi^{y_i}\frac{y_i-x}{p_i(x)^3}\,dx\\
  &+c_i\int_\xi^{a_i}\frac{dx}{p_i(x)^3}
   -\frac{\mu b_i a_i}{P_i^3}\bigg],\qquad
 c_i=\frac{(a^Tb-S-\kappa\sqrt S)a_i}{S} .
 \end{aligned}
$$
The derivative in $\xi$ of the bracket in this expression is
$[-2(a_i-\xi)+(y_i-\xi)_+-c_i]/p_i(\xi)^3$.
For the positive profile it is positive throughout. At $\xi=a_+$
the bracket equals
$-b_+^2/[2P_+^2(1+y_+)]-\mu b_+a_+/P_+^3$.
For the negative profile the bracket first decreases, then
increases, minimizing at $x_*=a_-+c_-/2\in(y_-,a_-)$.
Set $d=a_--x_*$ and $A=1-x_*$. The bracket there is
$-d^2/(A P_-^2)-\mu b_-a_-/P_-^3$. The rational checker encloses
all the critical coordinates using the isolated root rectangle and
verifies $J_+<-1.49$ and $J_-<-0.86$ over their entire intervals.
This is a uniform bound over insertion positions, including pieces
on either side of the second endpoint of the second profile.

For the local conclusion parameterize normalized shapes by
$p_i(a_i r)=1+a_i R_i(r)$, $0\le r\le1$. The admissible perturbation
has $R_i'(r)=\sigma_i(1-d_i(r))$ with $0\le d_i\le2$ almost
everywhere. Interpolate along $\theta d_i$, $0\le\theta\le1$,
rescaling the lengths in their fixed ratio to hold the decrement.
At the logarithmic shapes the derivative of $\lambda$ in the
common length scale is strictly positive, since
$\lambda=\sum_i(a_i/\sqrt S)M_i$ and $M_i$ strictly increases with
that scale. This derivative is continuous in the shapes in the
uniform norm, as is seen by differentiating
$M_i=a_i\int_0^1(1+a_iR_i(r))^{-2}\,dr$ at fixed $R_i$.
The constraint therefore gives a unique nearby scale along
all the interpolated shapes.

The multiplier and second trial depend continuously on the shapes
and scale: they solve the scalar strictly decreasing multiplier
identity with derivative bounded away from zero locally. At its
root the two positive curvature values and all chart denominators
stay away from zero. The scale derivative of the optimized gap is
continuous as well, by differentiating the primitive integrals in
normalized coordinates and using the Lagrangian. The normalized
lengths, trial endpoints, and integration limits stay in compact
intervals of positive reciprocal curvature. The same envelope formula
for $J_i$ therefore gives a continuous kernel at nearby profiles, with
$\kappa$ replaced by the local ratio of the gap and decrement scale
derivatives. For a slope defect at normalized location $r$ its
contribution to the interpolation derivative is
$(a_i/2)d_i(r)J_i(a_i r)\,dr$, obtained by integrating the
step variations in the reciprocals and using Fubini. The bound
is uniformly negative for small $\sum_i\|d_i\|_{L^1}$ by the strict
bounds at the logarithmic profiles and $\|R_i-\sigma_i r\|_\infty
\le \|d_i\|_{L^1}$. Integration over $\theta$ proves the asserted
local result. The exterior is taken maximal in reciprocal curvature
by the finite profile comparison, so allowing a different actual
exterior cannot increase the gap.

## Uniform contribution of weak additional terms

Keep the logarithmic leading pair with its original lengths first.
For extra first lengths $\epsilon_j>0$, put
$E=\sum_j\epsilon_j^2$. Initial reciprocal one and the Lipschitz
bound give $M_j=\epsilon_j+O(\epsilon_j^2)$ and $h_j=\epsilon_j+
O(\epsilon_j^2)$, uniformly. At fixed leading lengths,
$$
 s_E=s+\frac{1-s}{S}E+o(E),\qquad
 \lambda_E=\lambda+\frac{1-s/2}{\sqrt S}E+o(E).
$$
One may use the original multiplier $\mu$ as a dual upper bound
for the gap after adding profiles. For each new term the second
scalar optimum solves $\phi_j'(y_j)=s_E\epsilon_j-\mu h_j$.
Since $\phi_j'(y)=y+O(y^2)$ near zero, its position is
$y_j=(s-\mu)\epsilon_j+O(\epsilon_j^2+E\epsilon_j)$.
The least-curved exterior reaches these positions. The corresponding
term in the Lagrangian is
$$
 2\phi_j(\epsilon_j)-\phi_j(y_j)
 +s_E[\epsilon_j(y_j-\epsilon_j)-\epsilon_j^2]
 -\mu h_j(y_j-\epsilon_j)
 =\left[1-2s+\mu+\frac{(s-\mu)^2}{2}\right]\epsilon_j^2
  +o(\epsilon_j^2).
$$
The errors sum to $o(E)$ since $\max_j\epsilon_j\le\sqrt E$;
the constants are uniform by the reciprocal Lipschitz bound about
zero, using the maximizing exterior for this upper bound. A term
with zero first speed can be omitted since its second nonlinear
remainder cannot improve the gap. The leading pair contributes
$(a^Tb-S)(1-s)E/S$ by the envelope theorem. The common rescaling
restoring the decrement exists by the same positive scale derivative
as above and changes the leading value by
$-\kappa(1-s/2)E/\sqrt S+o(E)$. Equivalently, expand the same
fixed-multiplier dual upper bound in the leading scale and in $E$.
At the original pair, its scale derivative equals the true gap
scale derivative by stationarity. The exact interval enclosure gives
$$
 1-2s+\mu+\frac{(s-\mu)^2}{2}
 +\frac{(a^Tb-S)(1-s)}{S}
 -\frac{\kappa(1-s/2)}{\sqrt S}<-1.02.
$$
The formula for the coefficient uses the same envelope calculation
for a nearby leading pair. All its quantities, including the ratio
of scale derivatives, are continuous in the normalized shapes.
One may take a compact neighborhood within the admissible shape
space: the shapes are uniformly Lipschitz and the defect restriction
$\int_0^1d_i=1-\sigma_iR_i(1)$ is closed in the uniform norm.
On that neighborhood the leading-scale derivatives and the first
derivatives of the leading dual in $s$ are uniformly continuous,
so the leading Taylor remainder is $o(E)$ uniformly. Thus a strict
negative coefficient persists, and composing with the first-profile
variation proves the combined local result. The comparison for
additional profiles of finite relative speed and for leading profiles
far from the two logarithms remains open.

    python3 checks/check_log_profile_stability.py
