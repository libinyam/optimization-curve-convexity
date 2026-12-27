# Coupled endpoint transport and one terminal Gram interval

## Removing the logarithmic loss from the centered transport

On any normalized feasible chord $X+s n$, $0\le s\le R$, use
$p=H[n,n]^{-1/2}$, $p(0)=1$, $P=p(R)>0$, and the common envelope
$p_*=\min(1+s,P+R-s)$ of the
[two-direction loss](diagonal-interpolation.md). Put
$$
 c=(R+P-1)/2,\quad M=1+c,\quad
 \mathcal A=\int_0^R(p^{-2}-p_*^{-2}),\quad
 I_*=\frac1P-\frac1M .
$$
In the initial transverse direction $m$, let
$k=H_Y[n,m]/H_Y[n,n]$ be terminal shear and
$G=(g_Y-g_X)^\top m$. Let $B_{\max}$ bound the transverse
Schur radius $B(s)$ along the chord. The following estimate uses
both directed cost excesses through their sum $R\mathcal A$:
$$
 |G-I_*k|
 \ \le\ 2B_{\max}\left[
 \sqrt{M\mathcal A\{\omega(c)+\omega((R-c)/P)\}}
 +R\mathcal A\right].                                      \tag{1}
$$
In particular the centered transport has order $\sqrt{\mathcal A}$
at fixed geometry and bounded state factors. The individual
transports can have the larger order
$\sqrt{\mathcal A\log(1/\mathcal A)}$.

Indeed $I_*=\int_c^R p_*^{-2}$, and in the moving frame
$G-I_*k=2\int b B[I(s)-I_*]$, with $I(s)=\int_s^R p^{-2}$.
Replacing $I(s)$ by $I_0(s)=\int_s^R p_*^{-2}$ costs at most
$2B_{\max}R\mathcal A$, since $0\le I-I_0\le\mathcal A$ and
$|b|\le1$. Apply Cauchy–Schwarz with the common budget
$\int|s-c|b^2\le M^3\mathcal A$ to the remaining integral. On
the left of $c$ the squared weight divided by $|s-c|$ equals
$(c-s)/(M^2(1+s)^2)$. On the right it equals
$(s-c)/(M^2(P+R-s)^2)$. The two integrals sum to
$(\omega(c)+\omega((R-c)/P))/M^2$. This proves (1), including
the case $\mathcal A=0$. At a boundary switch the endpoint
Lipschitz constraint forces the affine scalar profile and all
transverse transport vanishes.

One may take $B_{\max}\le\exp(\sqrt{R A})$ with
$A=\int_0^R p^{-2} = 1+P^{-1}-2/M+\mathcal A$. Indeed
$|(\log B)'|\le p^{-1}$. If the terminal Schur radius is bounded
by $B_+$, comparison from both endpoints also gives
$B_{\max}\le\sqrt{B_+}\exp(\sqrt{R A}/2)$.

**Sharp order on isolated local chords.** Fix an interior switch
and equal-size smooth mirrored bumps supported strictly away from
it. In these bumps take $b=\tau\varphi$ on the left and
$b=-\tau\varphi$ on the right, with $\varphi\ge0$ nonzero, and
choose $p'$ with the envelope sign and $p'^2+b^2=1$. Smooth the
switch on a symmetric interval of width $O(\tau^3)$ using a smooth
odd angle for $p'$ and a nonnegative $b$ there. Where the
construction is unmodified take the saturated affine profile.
The integral of $p'$ is unchanged by these symmetric slope
changes. Take the harmonic cubic with entries $u=-p', b,
c_{\rm cubic}=-u,d_{\rm cubic}=-b$, and scale it by $1-\tau^3$.
As in the common-budget construction, pre-adjust the unscaled
endpoint to $1+(P-1)/(1-\tau^3)$ so the final $P$ is exact.
The switch moves by $O(\tau^3)$. The reciprocal stays positive
and the strict smooth jets have a local convex-tube realization.
The two separated bumps contribute $\asymp\tau^2$ to
$\mathcal A$, and the narrow switch contributes $O(\tau^3)$.
The signs of $b$ and $I_0(s)-I_0(c)$ agree on both bumps, so
their contributions to $G-I_* k$ add and have size
$\asymp\tau$. Replacing $I_0$ by $I$ and smoothing the switch
produces lower-order errors. This proves the sharp square-root
order for isolated chords at fixed $R,P$.

## Eliminating the remaining entry of the common terminal Hessian

Let $X_0,X_1,X_2$ be successive exact searches and use the initial
two-ray variables of the [coupling note](ray-coupling.md).
Put $d_0=X_2-X_0$, $d_1=X_2-X_1$, and
$p_i=g_2-g_i$ for $i=0,1$. Assume the rays are noncollinear.
Write
$$
 H_{ij}=d_i^\top H_2 d_j,\qquad
 C_i=(p_i^\top d_0,p_i^\top d_1),\qquad t=H_{01}.
$$
At fixed candidate terminal squared lengths $D_0=H_{00}$,
$D_1=H_{11}$, the only undetermined Gram entry is $t$. Given
dual-radius upper bounds $s_i>0$ at $X_2$, each
$\|p_i\|_{2,*}\le s_i$ is equivalent on positive definite
Gram matrices to
$$
 \begin{pmatrix}D_0&t\\t&D_1\end{pmatrix}
 \succeq C_i C_i^\top/s_i^2 .
$$
Thus all diagonal residuals must be nonnegative, and $t$
must lie in each interval
$$
 \frac{C_{i0}C_{i1}}{s_i^2}
 \ \pm\sqrt{\left(D_0-\frac{C_{i0}^2}{s_i^2}\right)
            \left(D_1-\frac{C_{i1}^2}{s_i^2}\right)}.          \tag{2}
$$
It must also satisfy $|t|<\sqrt{D_0D_1}$. Zero bounds mean
$C_i=0$ and contribute no interval. This is an exact elimination
of the cross entry for the stated norm constraints. For closed
objectives these dual upper bounds follow from the full unit
Hessian ball at $X_2$ and the affine supports at $X_0,X_1$.
The relevant directed Bregman divergences are respectively
$aU-q-Q_2$ and $m-Q_2$, where $m=z_1v$ is the scalar second
gradient pairing. In particular, writing $J_y=Tg_2^\top e$,
stationarity gives
$$
 C_0=(J_y+aU,a(U-T)),\qquad C_1=(J_y+m,m).
$$
An additional bound for $g_2$ in the terminal dual metric can
use the row $(J_y,0)$ in (2).

The diagonal and second-ray shears are both determined by the
same scalar $t$:
$$
 k_d=\frac{R-Tx-Rt/D_0}{Ty},\qquad
 k_2=\frac{\rho v}{T}\left(\frac t{D_1}-1\right),
 \qquad x=U/R,\quad y=V/R.
$$
For the first identity use $d_1=(R-Tx)n-Ty\,m_d$ in the initial
diagonal frame. For the second use $e_2=d_1/v$ and
$m_2=\rho(d_0-d_1)/T$ in the metric at $X_1$.
The signed gradient transports in (1) for these two chords
are respectively
$$
 G_d=(g_2-g_0)^\top m_d,\qquad
 G_2=\rho J_y/T.
$$
The two reciprocals to use in (1) are
$P_d=R/\sqrt{D_0}$ and $P_2=v/\sqrt{D_1}$, and the two axial
masses are $A_d=(J_y+aU)/R$ and $A_2=m/v$.
Thus (1) on each chord gives a further interval restriction on
$t$ whenever its multiplier $I_*$ is positive. At zero
multiplier it gives a transport test without dividing.
The scalar clipped moment conditions on each chord use these
same reciprocals, with $Q_2=J_0-q-\epsilon$ on the second ray.
This yields a common one-entry necessary test once the two
terminal squared lengths and the initial ray parameters are
fixed. Separately allowing different cross entries for the
primal and dual conditions can suppress an incompatibility.

The norm intervals use the planar restriction to the two rays.
In higher dimensions its Hessian is the restriction of the full
Hessian, and its projected gradient inherits the same bounds
from the corresponding unit ball in the plane.

The same cross entry also bounds the two terminal Schur
radii:
$$
 B_{d,2}^2=\frac{D_1-t^2/D_0}{T^2y^2},\qquad
 B_{2,2}^2=\frac{\rho^2}{T^2}(D_0-t^2/D_1).
$$
In the diagonal frame take the Schur complement for the
component of $d_1$ perpendicular to $d_0$. For the
second frame use $m_2=\rho(d_0-d_1)/T$ and take the
Schur complement relative to $d_1$. An interval for $t$
therefore gives upper radii to reuse in (1). Two
interval intersections can be made successively with
this update. This keeps the transport error bounds
dependent on the same terminal metric as the norm
and moment tests.

The rational fixture in the checker is a restricted
terminal slice near $a=0.874$, $q=0.438805$.
It tests the two sharp scalar clipped moments on each chord,
the common dual Gram interval, and the diagonal centered
restriction before finding a contradiction in the second
centered restriction. The slice fixes those initial data
and the second length and restricts the remaining listed
scales to explicit rational intervals. The check covers that
slice and does not quantify over unlisted terminal states.

    python3 checks/check_terminal_moments.py

## A noncollinear trajectory cannot saturate both models

For any two attained exact searches in the initial frame,
the two signed transverse transports also obey the exact
identity
$$
 a y=G_d-\frac{R-Tx}{V\rho}\,G_2.                              \tag{3}
$$
Indeed second-search stationarity gives $g_2^\top w=S g_2^\top e$,
and $G_2=\rho g_2^\top e$ since $g_1^\top e=0$. The diagonal
transverse gradient is $G_d=a y+(y+xS)g_2^\top e$ and
$y+xS=(R-Tx)/V$. In particular zero forward diagonal loss
forces $G_d=0$. Zero common second-ray surplus forces $G_2=0$.
They cannot occur together when $a>0$ and $V>0$. This does not
require closedness.

Quantitatively suppose $a y$ is bounded below by a positive
constant, $|R-Tx|/(V\rho)$ and the state factors of the second
chord stay bounded, and the chord lengths remain in a compact
positive range. The diagonal estimate bounds
$|G_d|=O(\sqrt{\epsilon})$ as
$\epsilon\downarrow0$, and the second common budget bounds
$|G_2|=O(\sqrt{\mathcal A_2\log(1/\mathcal A_2)})$.
Equation (3) therefore separates the origin from the feasible
pair of losses on such a family. All constants can instead be
evaluated directly by the two finite-budget bounds. This is
a restriction on two-search realizability in addition to the
sharpness statements for isolated chords.
