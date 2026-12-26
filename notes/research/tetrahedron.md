# A further obstruction in dimension three

Independent research under the [Newton assumptions](README.md).

**Theorem.** In three dimensions absence of a saturated plane at a point does
not suffice for $C^5$ realization. In normalized coordinates the
cubic $C(x,y,z)=3\sqrt3\, xyz$ satisfies the pointwise inequality
but is impossible as $D^3f(0)/2$ for any $C^5$ self-concordant
function with Hessian $I$ there.

**Proof.** By the arithmetic-geometric mean inequality the four positive
unit contacts are the tetrahedral vectors with coordinates
$\pm1/\sqrt3$ of positive product. No three of them lie in a plane
through zero. For each contact $i$ and unit $v\perp i$ we have
$C[i,v,v]=-1/2$ by polarization.

Use $Q=D^4 f(0)/2$ and $R=D^5 f(0)/2$. Differentiating at contact
as in [the saturation theorem](saturated-arc.md) gives $Q[w,i,i,i]=3w^\top i$ and $R[i^5]\le12$.
Put $A=Q[v,v,i,i]$. Move the point to $tv$ and take the direction
$i+ktv$. The second-order inequality gives
$$
 R[v,v,i,i,i]\le6k^2-6(1+A)k+3A.
$$
With $k=(1+A)/2$ this is at most $-3(1+A^2)/2\le-3/2$.
Average $R$ over coordinate permutations and even sign changes.
The two constant bounds still hold. Every invariant quintic is
$K C(x,y,z)(x^2+y^2+z^2)$ since its monomials must have three odd
exponents. Hence its values on $i^5$ and $(v,v,i,i,i)$ are $K$
and $-K/20$ respectively. This would require $K\le12$ and $K\ge30$.

The same point data do have a $C^{3,\alpha}$ realization for
some $\alpha>0$. Indeed for any normalized cubic in any fixed
dimension the angular function $B_p(n)=-C(n)/3$ has the required
strict negative third directional derivatives at the contacts for
all sufficiently small $p\ge0$ by compactness and continuity from
$p=0$. The slow schedule construction of [the planar proof](point-jets.md) in its first case
then applies directly. This last observation does not classify
the attainable exponents in higher dimension.
