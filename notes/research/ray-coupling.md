# A coupled shear test using the same first-endpoint Hessian

Use the [first-ray frame](spectral-rays.md) at the start, with
decrement $a$, first-ray distance $T$, second-ray length $v=V_1$,
second-ray initial decrement $z_1$, and first decrease $q$. Set
$S=(U-T)/V$, $B=v/V$, $\rho=p_1(T)$ and $E_1=e^{L_1}$.
Here $\rho$ is the first reciprocal tangent scale, not the
parameter of the forward Dikin trial.

Suppose the second decrease $Q_2$ exceeds $q$. The original
[forward trial](closed-rays.md) with parameters
$(\alpha,\beta,r,C_0)$ gives
$$
 (z_1+r)v\le D,\qquad D=(q+C_0-\alpha a)V/\beta .               \tag{1}
$$
The scalar lower model on that search gives $z_1v\ge q+\omega(v)$.
Hence $q+\omega(v)+rv\le D$. This yields an upper bound $v_+$ by
monotonicity. It can be decreased using the
[sharp second-ray gradient band](spectral-rays.md): on a length
interval $[v_-,v_+]$ choose a comparator switch $\ell\le v_-$
with $Q_+(\ell,v_+)\le q$. The cost for fixed switch increases
in length, so $z_1v\ge v_-z_+(\ell,v_-)$ throughout the interval.
If this plus $rv_-$ exceeds $D$, discard that interval.

At $X_1$ the norm of the first gradient difference is
$$
 N^2=a^2\rho^2+\left(z_1-\frac{a(U-T)}{v}\right)^2
$$
in the dual Hessian metric. On a closed objective, or whenever
the entire unit Hessian ball at $X_1$ is feasible, the reverse
endpoint conjugate bound gives $\omega(N)\le aT-q$.
For the ball version, take the upper model at $X_1$ and the
affine support at $X_0$ on this ball and maximize their separation
over the unit displacement. This is the conjugacy of $\omega$
and $\omega_*$ and uses no additional trial point data.

For a proposed $T_+$ with $U>T_+$, put
$$
 A_+=a(U-T_+)-D,\qquad
 b_-=
 \begin{cases}r+A_+/v_+&A_+\ge0,\\ 0&A_+<0.\end{cases}
$$
If $T\le T_+$, (1) implies $N^2\ge a^2\rho^2+b_-^2$.
Consequently
$$
 \rho^2\le P_+^2
  =\frac{\omega^{-1}(aT_+-q)^2-b_-^2}{a^2}.                    \tag{2}
$$
A negative reverse moment or a scale upper bound below
$(1+a)^{-2}$ already excludes that distance. The
[conditional scalar moments](conditional-arc.md) give
$$
 L_1-\log(1+a)=\int s\theta\,d\mu
 \le \sqrt{C\Delta},
 \quad C=\log((1+a)\rho),\quad\Delta=q-\omega(a).
$$
With $\rho\le P_+$ this gives $E_1\le E_+$, where
$E_+=(1+a)\exp(\sqrt{\log((1+a)P_+)\Delta})$. If
$v\ge v_{\rm floor}$, the first determinant of the full endpoint
metric then gives the necessary inequality
$$
 \frac{(U-T_+)^2}{V^2}\le
 (P_+^2 E_+^2-1)\left(1-\frac{v_{\rm floor}^2}{V^2 E_+^2}\right).       \tag{3}
$$
The factors on the right must be nonnegative. Thus a violation
of (3) excludes every $T\le T_+$. The test uses the same forward
trial and the same terminal Hessian for the signed gradient norm
and for the metric determinant. Independent maxima of $G,S,\rho$
would lose the $A_+/v_+$ term of (2).

The stationarity relation on the diagonal can now force a strictly
positive loss even when the scalar interval for $T$ alone contains
a zero of its stationary projection. In the notation of the
[chord-gap proof](chord-gap.md) its lower bound is
$K=(A/T+B_0)/y$, with $A=R(R/(1+R)-a x)$,
$B_0=a-Rx/(1+R)$, $x=U/R$, $y=V/R$. If $A<0$ and
$B_0>y C_+$, where $C_+$ bounds the transverse gradient magnitude
under $\epsilon\le\epsilon_0$, then an allowed first distance
must satisfy
$$
 T\le -A/(B_0-y C_+).
$$
Here the stationarity lower bound assumes $R-Tx\ge0$. A larger
distance would make $K>C_+$. Equations (2)–(3) can rule out that
entire small-distance interval. Implementing this with outward
rational interval bounds, a retained start box with
$a$ near $0.874$, $q$ near $0.41$ and $T$ near $0.85$ has a
certified loss above $1/320000$ even though the diagonal-only
test yields zero there.

For an affine starting comparison in cost, each Bernstein
coefficient is of the form $a_j+b_jq$. If the lower cost endpoint
passes, the largest certified cost is the smallest $-a_j/b_j$
over $b_j<0$, capped by the band endpoint. It suffices to
test the loss budget only above this cost $q_*$, and only at a
rational loss slightly above $\operatorname{upper}(J_0)-2q_*$.
If the lower endpoint fails the sign test, the same argument can
still exclude the whole box by using the lower band endpoint
as $q_*$. This proves the targeted option of the start checker.

## A shared terminal metric for the second ray and diagonal

Write $n=x e-y w$, $m=y e+x w$ for the initial diagonal frame.
At $X_2$, let $P,B_d,k_d$ be the diagonal reciprocal, Schur radius
and shear. Its Hessian in this frame is exactly
$$
 H_2=
 \begin{pmatrix}
  P^{-2}& k_d P^{-2}\\
  k_d P^{-2}& k_d^2 P^{-2}+B_d^2
 \end{pmatrix}.
$$
The second ray starts in the $H_1$-unit frame
$e_2=(S e-w)/B$, $m_2=\rho e$. Expressed in $(n,m)$ these vectors
have columns
$$
 e_2=\frac1B(Sx+y,\,Sy-x),\qquad m_2=\rho(x,y).
$$
Its terminal reciprocal is $(e_2^\top H_2e_2)^{-1/2}$ and its shear
is $e_2^\top H_2 m_2/(e_2^\top H_2e_2)$. Thus those two second-ray
quantities cannot be selected independently of the diagonal's two
losses and transports. In particular the two quantities
$D_f(X_1,X_2)=Q_2$ and $D_f(X_2,X_1)=z_1v-Q_2$
apply to this same endpoint metric. So does the exact scalar
endpoint interpolation test for $(v,z_1,\pi,Q_2)$ with
$\pi=(e_2^\top H_2e_2)^{-1/2}$.

For the gradient difference on the second ray, in the original
Euclidean start frame write
$$
 g_2=-a e+A_d n+G_d m,\qquad g_1=Bz_1 w.
$$
The first expression uses the diagonal axial and transverse
transports. In particular
$(g_2-g_1)^\top m_2=\rho(-a+x A_d+yG_d)$ and
$(g_2-g_1)^\top e_2=z_1$ by second-search stationarity.
The inverse of the same $H_2$ gives the terminal dual norm of this
difference. The two directed dual moment bounds therefore share
the same variables as the primal bounds. Finally
$Q_2=J_0-q-\epsilon$ links their scalar cost to the diagonal
loss. These are simultaneous necessary conditions. The verification
below evaluates (1)–(3) and the stationarity implication above;
it does not certify the full terminal-metric system on all of the
middle cost band.

    python3 checks/check_ray_coupling.py
