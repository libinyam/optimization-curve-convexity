# A two-step example on an open triangle

Independent research proof under the [attained-trajectory hypotheses](README.md).
The example starts at $O=(0,0)$, moves to $E=(1,0)$ and terminates at
$F=(1,1)$. It gives $0.851310<\lambda_0<0.851311$ and
$\delta_1-\delta_0>9\cdot10^{-6}$. It is finite at the boundary.
Adding independent quadratic coordinates initialized at zero gives
the same obstruction in all dimensions at least two.

## Exact data

In [the table](../../checks/ray_certificates/triangle15.txt) the first
line contains $k,t,n,D$ with positive rational $k,t$ and positive integers
$n,D$. The remaining lines are the monomial coefficients $p_{ij}$ of
$P(u,v)$, in order $0\le i\le n$, then $0\le j\le n-i$ in row $i$.
Define
$$
 u=(x-y)/(1+ky),\qquad v=(1+k)y/(1+ky),\qquad f(x,y)=P(u,v)/D.
$$
The compact triangle $0\le y\le x\le1$ maps onto $u,v\ge0$, $u+v\le1$.
The vertices map to $(0,0),(1,0),(0,1)$, respectively. We prove strict
differential inequalities there and take a sufficiently small open
convex neighborhood as the domain.

## Self-concordance

Put $Z=1+k-kv$, $z=k_{\rm den}Z$, with $k=k_{\rm num}/k_{\rm den}$
in lowest terms. For any direction $(\xi,\eta)$ set
$$
 a=\xi-(1+ku)\eta,\quad b=Z\eta,\quad d=k_{\rm num} b,\qquad
 P_i=(a\partial_u+b\partial_v)^iP
$$
with $a,b$ held fixed in these derivatives. This direction change is
invertible. Along the straight line with parameter $s$, the transformed
point moves by $s(a,b)/(1+ky+sk\eta)$. Thus for
$$
 H=zP_2-2dP_1,\qquad T=z^2P_3-6dzP_2+6d^2P_1
$$
the second and third derivatives are $H/(Dz(1+ky)^2)$ and
$T/(Dz^2(1+ky)^3)$ respectively. The checker proves
$$
 4zH^3-DT^2>0
$$
for all nonzero directions. This proves positive definiteness and
strict self-concordance in the differential sense. Compactness including
the unit direction circle extends the result to a small open thickening
of the triangle, with $1+ky>0$.

## Exact minimizations

Write $p=P/D$. The checker verifies at $(u,v)=(0,0)$
$$
 p_u+t p_{uu}=0,\qquad p_v+t(p_{uv}-kp_u/(1+k))=0.
$$
These are the Newton equations with direction $(t,0)$, giving
$\lambda_0^2=t^2 p_{uu}(0,0)$. At $(1,0)$ one has
$p_u=0$ and $p_{uv}=p_{uu}$. Hence the first ray is stationary at
$E$ and $f_{xy}(E)=0$. Both derivatives of $p$ vanish at $(0,1)$.
By strict convexity $F$ is the global minimizer, $f_y(E)<0$, and
the second Newton ray is vertical and reaches $F$. All later steps
are stationary. The decrease difference is $2f(E)-f(O)-f(F)$.
The strict bounds on it and on $\lambda_0^2$ are rational tests.

## Finite positivity test

Use $u=s(1-v)$ for $s,v\in[0,1]$ and the two direction charts
$(a,b)=(1-w,\pm w)$ for $w\in[0,1]$. Homogeneity covers all directions.
The checker sets $a=1$ temporarily. Each coefficient of $b^j$ in the
sextic then gives the Bernstein coefficient of index $j$ in $w$ after
multiplication by $(\pm1)^j/\binom6j$. In the two spatial variables
convert each monomial $x^i$ to degree $N$ Bernstein coefficients
$\binom{\ell}{i}/\binom Ni$, using a common positive scale. Here $N$
is the total spatial degree before the substitution. All operations
through this conversion use unbounded integers.

Scale the coefficient array to maximum absolute value $2^{59}$ and
round down to signed integers. Subdivide at midpoints by de Casteljau
averaging, rounding down after each average. The entries remain lower
bounds since every weight is nonnegative. Their magnitudes never exceed
$2^{59}$, so sums and second differences fit in signed 64 bits. Floating
point only selects a split axis. Every leaf is accepted by strict
positivity of all its lower coefficients. Run with Python 3, NumPy,
SymPy and assertions enabled.

    python3 checks/check_triangle.py

The degree-15 table uses $k=1$ and $t=0.94$. The two charts take
122 and 808 terminal boxes. A [smaller table](../../checks/ray_certificates/triangle7.txt)
of degree seven gives $0.860311<\lambda_0<0.860312$ with 38 and
253 terminal boxes. A degree-11 table gives
$0.852661<\lambda_0<0.852662$ in 82 and 509 boxes. None of these checks
depends on the optimizer.

## Construction

At fixed $k,t$ all Newton and stationarity equations are linear in the
coefficients. Fix $2f(E)-f(O)-f(F)=10^{-5}$ before rounding and minimize
$t^2p_{uu}(0,0)$. For a sampled point and direction, denote the second
derivative by $h$ and half the third derivative by $b$. Linearize the
convex right hand side of $|b|\le h^{3/2}$ at a positive reference
$h_0$, using $|b|\le 1.5\sqrt{h_0}\,h-0.5h_0^{3/2}$ with a small safety
margin. Update the reference and add constraints at adverse directions.
Rational rounding in a basis of the linear equality space gives
candidates. Only the final exact tables and global tests enter the proof.

## Numerical control experiment

Run `python3 experiments/triangle_search.py` with NumPy and SciPy.
This reproduces the initial sampled optimization at degree seven.
Eight updates on the triangular mesh of denominator 12 and 36 angles
gave a candidate with decrement about 0.855176. The sampled ratio of
absolute half third derivative to curvature to the power $3/2$ was
0.9997. A check on mesh 64 with 360 angles gave 1.10145 at
$(u,v)=(0,1/64)$, so this candidate is discarded. For the accepted
tables the refinement used additional directions near local peaks and
mesh points clustered near the edges. The linear equalities were
restored by exact elimination after rounding. The small experiment
illustrates how the search starts and fails, without attempting to
reproduce the subsequent choice of all cuts. The separate proof
checker works from the exact coefficients.

A degree-17 trial did not pass global verification. An initial
two-ray spline for a sufficient threshold of 0.84425 also left an
unresolved box. Neither outcome rules out the proposed improvement.
