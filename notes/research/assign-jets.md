# Changing third derivatives without changing a finite trajectory

Independent research under the [Newton assumptions](README.md).

**Theorem.** In the plane suppose a finite set of values, gradients and Hessians
has a realization under the closed Newton assumptions which satisfies
the strict cubic inequality at the prescribed points. At each point
assign any third derivative satisfying the weak inequality for that
Hessian. All the data together have a global realization of the
regularity in [the planar classification](point-jets.md), with the inequality strict off the finite set.
A real analytic realization exists exactly when none of the assigned
cubics is saturated. The same conclusions apply to finite data from
any closed objective after multiplying the values, gradients and
Hessians by a common factor greater than one, with third derivatives
then assigned subject to the new Hessians.

**Proof.** Start with the analytic realization in [the realization theorem](realization.md), whose construction gives
a uniform strict factor. At a prescribed point normalize coordinates
as in [the planar classification](point-jets.md). Use the compactly supported perturbation of the matching
quadratic constructed there, before the final analytic approximation.
It equals the quadratic outside an arbitrarily small ball. We glue
this function to the original analytic realization in a surrounding
annulus on which only the matching quadratic and the analytic function
are needed. Use disjoint balls where the analytic function is strict.

In detail, let $P$ be the matching quadratic and $F$ the analytic
function. In an annulus $r_0<r<r_1$ around the point interpolate
as $P+\chi(F-P)$ with a smooth transition from zero to one in
$\log(r/r_0)/\log(r_1/r_0)$. For $1\le j\le3$ the cutoff
derivatives have size at most $O(r^{-j}/\log(r_1/r_0))$ when the
ratio is large. The derivatives through order three of $F-P$ are
$O(r^{3-j})$ at order $j$. The third derivative of the interpolation
is therefore $\chi D^3F+O(1/\log(r_1/r_0))$ and the Hessian
is $I+O(r_1)$. Choose $r_1$ small, the ratio large, and finally the
support of the inner perturbation smaller than $r_0$. Strictness and
positive Hessian follow throughout the annulus. Do this at each point.

If no cubic is saturated, the change to the analytic function
is smooth and compactly supported. Convolve just the change and
correct jets through order four simultaneously as in [the planar classification](point-jets.md).
Polynomials times the Gaussian suffice by finite polynomial Hermite
interpolation: at a given point multiply by the product of sixth
powers of distances to all other points, then invert that nonvanishing
factor times the Gaussian by Taylor expansion at the given point.
The correction tends uniformly to zero through five derivatives.
The quadratic slack near each point and the uniform slack elsewhere
give the assertion. The common scaling in the last statement makes
the original inequality strict at every point.

In particular one may prescribe third derivatives at the iterates of
any such finite exact-search prefix without changing its directions,
decrements or decreases when the original lower jets are unchanged.
This statement concerns a finite set, not an entire segment.
