# A realizability obstruction for saturated controls

Independent research under the [Newton assumptions](README.md).

**Theorem.** Let $H=D^2 f$ and $T=D^3f/2$ on a plane, with positive definite
Hessian and the standard self-concordance inequality on an open
convex domain. No boundary or attainment assumption is needed for
an individual function. At a point write $e,w$ for an
$H$-orthonormal frame. Call the data saturated if
$$
 T[(v e+s w)^3]=u(v^3-3vs^2)+b(3v^2s-s^3),\qquad u^2+b^2=1.
$$
This condition is independent of frame. In particular it holds if
$T[e,\cdot,\cdot]$ in this frame is a trace-zero reflection.

(i) Saturation is impossible even at a single point for a $C^5$
objective.

(ii) For $C^3$ objectives saturation cannot persist on a nontrivial
straight segment if $T$ restricted to the segment is locally of
bounded variation or locally Hölder of exponent greater than $1/2$.
In fact it suffices that in a fixed affine line parameter $r$,
for every compact interior interval $I$,
$$
 \int_I \|T(r+h)-T(r)\|^2\,dr=o(h)\qquad(h\downarrow0). \tag{I}
$$
Any fixed tensor norm may be used. Part (ii) also excludes such
limiting line data of closed functions under local uniform convergence
of values, gradients and Hessians, provided the limiting jets on the
line have the stated regularity and derivative compatibility.

These assertions hold in higher dimension on each fixed plane.

**Proof.** On the unit circle the displayed cubic is
$\cos(3\phi-\theta)$ where $(u,b)=(\cos\theta,\sin\theta)$.
Its three positive contact vectors, where the value equals one,
are spaced at angles $2\pi/3$. A trace-zero reflection fixes
every coefficient except the one on $s^3$. Any change of that
coefficient would violate the bound at a positive contact, since
their transverse components take both signs. At a positive contact
$i$ we have $T[v,i,i]=H[v,i]$ for every $v$.

## A pointwise obstruction for smooth functions

Work in normal linear coordinates at the point and set
$Q=D^4 f/2$, $R=D^5 f/2$. At a contact $i$ differentiation of
$T[i^3]-(H[i^2])^{3/2}\le0$ yields $Q[v,i^3]=3H[v,i]$.
Thus $Q[v^4]=3(H[v^2])^2$ identically. Indeed the difference
is a binary quartic with a double zero in each of three distinct
projective directions.

Put $v=a i+s j$, with $j$ a unit perpendicular to $i$.
Differentiate the same nonpositive expression twice as the point
moves at velocity $v$ and the contact direction rotates at angular
speed $k$ towards $j$. The second derivative at zero is
$$
 R[v,v,i^3]-12a^2-3s^2+18ks-9k^2\le0.
$$
Here $T[v,i,j]=-s$ and $Q[v,i,i,j]=s$. Taking $k=s$ gives
$R[i^5]\le12$ and $R[j,j,i^3]\le-6$. These inequalities hold at
all three contacts. Average $R$ over their three rotations and a
reflection about $i$. On the unit circle the averaged quintic must be
$K\cos(3\phi)$ with angle measured from $i$, since its only possible
frequencies before averaging are $1,3,5$. At $i$ its value is $K$
and its mixed entry is $-K/5$, by expanding
$K(v^2+s^2)(v^3-3vs^2)$. This would require $K\le12$ and $K\ge30$.

## Two-point tests on a line

We prove (ii) using only jets on the line. This will also handle
limits that admit no known smooth extension. Parametrize the line by
$X(r)=X(0)+rD$ with constant $D\ne0$. Derivative compatibility means
$f'=g^\top D$, $g'=HD$, $H'=2T[D,\cdot,\cdot]$, with continuous
$T$ and positive definite $H$. In the limiting assertion these are
requirements on the limiting data.

For a fixed trial $W$ put $d=W-X$. The derivative of
$f+g^\top d+H[d^2]/2$ equals $T[D,d,d]$. Consequently for endpoints
$r,r+h$ the upper model at the start minus the lower model at the end
is exactly
$$
 \chi_+(\|d_r\|_r)+\chi_-(\|d_{r+h}\|_{r+h})
 -\int_0^h T_{r+t}[D,d_{r+t},d_{r+t}]\,dt, \tag{J}
$$
where $\chi_+(s)=\omega_*(s)-s^2/2$ and
$\chi_-(s)=s^2/2-\omega(s)$. Both trial displacements below are
$O(h)$, so (J) is nonnegative on a neighborhood of any compact
interior subsegment for sufficiently small $h$. For closed objectives
the trials of norm less than one at the start are always feasible.
For a fixed sufficiently small $h$ nonnegativity therefore passes to
locally uniform limits of the endpoint jets of closed functions,
using the original two scalar models before taking any derivatives.

Suppose the whole segment is saturated. Work locally. Reverse the
orientation of the line if necessary, so $D$ is strictly between
two consecutive positive contacts, called $i,j$ in counterclockwise
order. This is possible since the negative of a contact is strictly
between two others. Write
$$
 D=l e=l(Ai+Bj),\qquad l=\|D\|_r,\qquad A,B>0.
$$
Use the oriented moving frame $e,w$, and choose the phase $\theta$
continuously. The numbers $A,B$ are smooth functions of this phase.
We claim that
$$
 T'[v^3]=3H[D,v]H[v^2]\quad\text{for every fixed }v. \tag{K}
$$
No differentiability of $T$ is assumed here.

## Forcing the fourth-order data

In the frame the derivatives of $e,w$ with respect to $r$ are
$-lue$ and $l(-2be+uw)$ by orthonormality. The phase obeys (I)
because it is locally smooth in the tensor and the frame, which is
$C^1$. For bounded $v$ expand the cubic in this frame over a distance
$\tau\in[0,h]$. Writing unindexed data at $r$, one gets
$$
 T_{r+\tau}[v^3]=T[v^3]+3\tau H[D,v]H[v^2]
 +J_\theta[v^3]\big(\theta(r+\tau)-\theta(r)+3lb\tau\big)
 +E(r,\tau,v).
$$
Here $J_\theta$ is the phase derivative of the normalized cubic.
To check the coefficient, provisionally set $\theta'=-3lb$.
The four moving components $(u,b,-u,-b)$ would then have
derivatives $3l(b^2,-ub,-b^2,ub)$. Subtract the derivatives of
the frame slots to get the fixed-vector derivative with components
$l(3,0,1,0)$, exactly the first-order tensor in the display.
The Taylor error is bounded by $o(h)+O(|\theta(r+\tau)-\theta(r)|^2)$,
with the first term uniform on compact subintervals. Thus the
integral of its absolute value in $r$ is $o(h)$ uniformly in $\tau$.
Condition (I) holds for the stated Hölder exponents, and for
continuous bounded-variation data by multiplying the $O(h)$ integral
of absolute increments by their vanishing maximum.

In (J) first take $W=X(r)+hlAi$ and then $W=X(r)+hlBj$.
For the first trial $d_{r+ht}=hl v_t$ with
$v_t=A(1-t)i-Bt j$. After division by $h^3 l^3$, the constant
term and the order-$h$ terms from the prescribed first-order tensor
cancel. For the constant term integrate
$T[e,v_t,v_t]=-\tfrac13\frac{d}{dt}T[v_t^3]$.
For the next term use the symmetric tensor $Q[v^4]=3H[v^2]^2$.
Integration by parts gives
$$
 \int_0^1 t Q[e,e,v_t,v_t]dt
 =(A^4-B^4)/4+B^3H[e,j],
$$
which agrees with the two radial expansions by the contact identity
and $H'=2T[D,\cdot,\cdot]$.
The remaining phase term in the integral has kernel
$k(\theta,t)=J_\theta[e,v_t,v_t]$. In contact coordinates
$J_\theta[(x i+y j)^3]=(3\sqrt3/2)xy(x-y)$, giving
$$
 \int_0^1 k\,dt=0,\qquad
 m(\theta)=\int_0^1 tk\,dt=-\sqrt3 AB(A+B)/24.
$$
The swapped trial replaces $k(t)$ by $k(1-t)$, reversing the sign of
its first moment.

For clarity, set $K=k/|m|$ and take either kernel, whose first moment
after normalization is $\sigma=\pm1$. On a smaller interval the
normalization is bounded. Nonnegativity of (J) gives
$$
 \int_0^1 K(\theta(r),t)
  \big(\theta(r+ht)-\theta(r)+3lbht\big)dt\le E_h(r),
 \qquad \|E_h\|_{L^1}=o(h).
$$
Let $P(\theta,t)$ be a primitive of $K$ in its first variable,
vanishing at a common reference phase $\theta_0$. In the integral
replace $K$ times the phase increment by
$P(\theta(r+ht),t)-P(\theta(r),t)$ with $o(h)$ error in $L^1$
by (I). Test against a nonnegative smooth compactly supported
function $\psi$, divide by $h$ and shift the difference to $\psi$.
Since $\int_0^1 tP(\theta,t)dt=\sigma(\theta-\theta_0)$, the result is
$$
 \sigma\int(-\psi'\theta+3\psi lb)\,dr\le0.
$$
Both signs hold. Therefore $\theta'=-3lb$ distributionally, hence
classically since the right side is continuous. This proves (K).
The system for $H,T$ now has polynomial right sides in fixed
coordinates, so these line data are smooth.

## A fifth-order contradiction

At one base point rescale the affine parameter so $l=1$ there.
Use the corrected trial $W=X(r)+hA(1-Bh)i$. With all unindexed
tensors taken at the base point, write
$$
 \begin{aligned}
 P_0(v)&=T[D,v,v],\\
 P_1(v)&=H[D,D]H[v^2]+2H[D,v]^2,\\
 P_2(v)&=2T[D^3]H[v^2]+2H[D,D]P_0(v)+8H[D,v]T[D,D,v].
 \end{aligned}
$$
These are the value and first two line derivatives of $T[D,v,v]$
by (K). The end displacement is $d=-h^2 ABi-hBj$.
The squared end norm is
$H[d^2]+2hP_0(d)+h^2P_1(d)+h^3P_2(d)/3+O(h^6)$.
Its square root is
$$
 Bh\left(1+(B-A)h+(B^2-3AB/2-A^2/4)h^2+O(h^3)\right).
$$
Insert this and the starting norm $Ah(1-Bh)$ into (J). Expand the
integrand using $P_0+tP_1+t^2P_2/2$ at the moving displacement.
The resulting gap is
$$
 -\frac{3}{40}A^2 B^2(A+B)h^5+O(h^6).
$$
For reproduction, in the basis $i,j$ the quadratic and cubic are
$x^2-xy+y^2$ and $x^3+y^3-3xy(x+y)/2$. The checker [check_saturated_arc.py](../../checks/check_saturated_arc.py) verifies
the kernel moments, square root and final coefficient with exact
polynomial arithmetic. The coefficient is strictly negative, which
contradicts (J).

The argument applies to fixed planar restrictions. It does not
exclude arbitrary rough continuous phase traces outside (I), nor
does it provide a uniform numerical margin for all strict tensors.
