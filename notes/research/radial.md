# An explicit two-ray obstruction below 0.867503

Independent research proof for the [attained-trajectory class](README.md).
This strengthens the [simpler shifted logarithm](shifted-log.md).
It does not satisfy the boundary blow-up condition of the
[closed example](exact-witness.md).

**Proposition.** In dimension two there is a smooth strictly convex
objective satisfying the standard self-concordance differential
inequality, with positive definite Hessian, an attained minimum and
attained exact Newton searches at every step, such that

$$
 0.867502<\lambda_0<0.867503,\qquad
 \delta_1-\delta_0>6\cdot10^{-7}.
$$

## The family and its cubic

Let $R=\sqrt{kxy+h}$, $R_0=\sqrt{k+h}$, $k>0$ and
$R_0>h>1$. Assume $3R_0^2-4hR_0+h>0$. Use

$$
 f(x,y)=R_0-R-\log\frac{R-1}{R_0-1}+cx+dy
$$

on $x,y>0$, $xy>1-\varepsilon$ for sufficiently small
$\varepsilon>0$. This domain is convex by the epigraph description.
Throughout it $R>h$ and $3R^2-4hR+h>0$, by continuity and monotonicity.

Write the nonlinear part as $\Phi(t)$, $t=\log(xy)$.
Put $A=-\Phi'$, $B=A-2A'$ and $\theta=(A+B)/(2A)$.
Differentiation gives

$$
 A=\frac{R^2-h}{2(R-1)},\qquad
 \theta=\frac{A}{R},\qquad
 B=\frac{(R^2-h)(R-h)}{2R(R-1)^2},\qquad
 B'=B(1-3\theta)+2\theta^3 .
$$

In the basis $(x,y),(x,-y)$ the Hessian is diagonal with
positive entries $2B,2A$. Normalize this basis to be orthonormal in
the Hessian metric. For $C=\theta/\sqrt{2B}$ the half third derivative
has components

$$
 T_{111}=\frac{B'-B}{B\sqrt{2B}}=4C^3-3C,\qquad
 T_{122}=\frac{A'-A}{A\sqrt{2B}}=-C,\qquad
 T_{112}=T_{222}=0 .
$$

Indeed a radial dilation by $1+s$ adds $2\log(1+s)$ to $t$
and divides the Hessian in the fixed basis by $(1+s)^2$ relative
to the moving basis. Odd powers of the transverse direction vanish
by symmetry in the two relative coordinates. On a unit vector
$(\alpha,\beta)$ this cubic is $4(C\alpha)^3-3C\alpha$.
Since $C^2=(R^2-h)/(4R(R-h))<1$, the Chebyshev identity
$4\cos^3 z-3\cos z=\cos(3z)$ proves self-concordance.

The formula can also be derived by imposing this cubic. The equation
for $B'$ gives $A'=A(1-\theta)$,
$\theta'=\theta(\theta^2/A-2\theta+1)$. Writing $R=A/\theta$
gives $R'=\theta(R-1)$ and
$d(R(R-1)\theta)/dR=R$. Integration yields the displayed family
on the branch $R>1$. The verification above needs no ODE computation.

## Two exact steps and existence

All decimals are rational. Set

$$
 \theta_0=0.567744,\quad B_0=\theta_0^2/2+10^{-9},\quad
 A_0=B_0/(2\theta_0-1),\quad R_0=A_0/\theta_0,
 \quad k=2A_0(R_0-1),\quad h=R_0^2-k .
$$

Take $X_0=(1,1)$, $X_1=(r,1/r)$ with $r=1.788365$,
$v=X_1-X_0$ and $\Delta=A_0(r+1/r-2)>0$. Define

$$
 K=(A_0+B_0)/2,\quad J=(B_0-A_0)/2,\quad
 H=\begin{pmatrix}K&J\\J&K\end{pmatrix},\qquad
 \binom{c}{d}=A_0\binom{1}{1}-\frac{2\Delta Hv}{v^\top Hv}.
$$

At either point the Hessian in relative coordinates is $H$.
Thus the initial Newton direction is $2\Delta v/(v^\top Hv)$
and $\lambda_0^2=4\Delta^2/(v^\top Hv)$. Also
$(c,d)v=-\Delta$ and $\nabla f(X_1)^\top v=0$, so $X_1$
is the exact first step and $\delta_0=\Delta$.

The [rational checker](../../checks/check_radial.py) verifies all
parameter inequalities, the decrement bracket and, for the second Newton
direction $d_1$ and $Y=X_1+1.624124d_1$,

$$
 c,d>0,\qquad 4cd>\max(k,1.8^2),\qquad
 Y_x,Y_y>0,\quad Y_xY_y>1,\quad
 f(Y)<1.6,\qquad c+d-2\Delta-f(Y)>6\cdot10^{-7}.
$$

Round $R(Y)$ and then the logarithm argument down to multiples of
$10^{-14}$ using integer square roots and division. Use the first
50 odd terms for twice the inverse hyperbolic tangent with a geometric
remainder as in the [closed example](exact-witness.md).

At product one the minimum is $2\sqrt{cd}>1.8$. The limiting value
at every finite boundary point thus exceeds $1.6$ for sufficiently
small $\varepsilon$. At infinity $cx+dy\ge2\sqrt{cdxy}$ dominates
$R+\log(R-1)$ for unbounded product, and for bounded product the
linear part tends to infinity. Hence the nonempty sublevel at $1.6$
is compact inside the domain. It contains a global minimizer and the
second search has an attained minimum there because it reaches $Y$.
All further searches are attained there too. Since
$f(X_2)\le f(Y)$, the asserted violation follows. Independent quadratic
coordinates initialized at zero preserve both steps in higher dimension.

    python3 checks/check_radial.py
