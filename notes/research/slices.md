# Sharp halving for affine slices and hyperbolic barriers

This independent result extends the [sharp scalar threshold](separable.md).
It uses the same $\tau$ and the same rational checks. The coordinates
may be coupled by an arbitrary affine map. In particular the conclusion
applies to positive definite matrix pencils, including noncommuting ones.

**Theorem.** Under the [Newton assumptions](README.md) for exact search,
consider sums of an affine term and finitely many terms of the following
types, on an open convex restriction where the minimum and searches exist.

1. $\psi(l(x))$ for an affine scalar map $l$ and a univariate function
   satisfying the standard self-concordance inequality with positive
   second derivative on an open interval.
2. $-\mu\log\det S(x)$ for $\mu\ge1$ and an affine real symmetric
   matrix pencil $S(x)\succ0$.
3. $-\mu\log P(L(x))$ for $\mu\ge1$, an affine map $L$ and a real
   homogeneous polynomial $P$ positive and hyperbolic with respect to
   each $L(x)$ in the domain.

If $\lambda_N\le\tau$, then $2r_{j+1}\le r_j$ for every $j\ge N$.
The constant $0.94823090<\tau<0.94823092$ is sharp for each of
the three classes separately in every dimension at least two, even with
closedness. It is sufficient for tail convexity. Its sharpness for
monotone decreases is open.

## A comparison with scalar losses

At a nonstationary point put $d=-H^{-1}g$, $h=x^\star-x$.
We will construct scalar functions $R_i$ with value and derivative zero
and curvature one at zero, satisfying the scalar self-concordance
inequality. For numbers $p_i\ge0$ and real $b_i$ they will satisfy
$$
 \sum p_i^2=\lambda^2,\qquad
 f(x)-f(x+sd)=\sum_i D_i(s),\qquad
 r(x)\le\sum_i[p_i b_i-R_i(b_i)],
 \qquad D_i(s)=sp_i^2-R_i(sp_i).
$$
The equality holds on the feasible search ray. All the scalar intervals
contain zero, the respective $b_i$ and the coordinates of that ray.
The data can depend on both $d$ and $h$ and need only exist afresh at
each point.

For a term of type 1 let $a=l(x)$, $c=\sqrt{\psi''(a)}$, and write
$l_0$ for its linear part. With a sign $\sigma$ making
$p=\sigma c l_0(d)\ge0$, take $b=\sigma c l_0(h)$ and
$$
 R(u)=\psi(a+\sigma u/c)-\psi(a)-\psi'(a)\sigma u/c .
$$
It gives exactly the nonlinear remainder of the term along either
direction. Its two products $p^2,pb$ are its contributions to
$d^\top H d,d^\top H h$.

For type 2 normalize the pencil by congruence with $S(x)^{-1/2}$.
Write $I+sA+tB$ for its restriction along $sd+th$. Orthogonally
diagonalize $A$ with entries $a_i$ and write $b'_i$ for the diagonal
of $B$ in this basis. Take signs $\sigma_i$ with $\sigma_i a_i\ge0$
and put
$$
 p_i=\sqrt\mu\,\sigma_i a_i,\qquad b_i=\sqrt\mu\,\sigma_i b'_i,\qquad
 R_i(u)=\mu\left(\frac{\sigma_i u}{\sqrt\mu}
  -\log(1+\sigma_i u/\sqrt\mu)\right).
$$
These functions meet the stated conditions since $\mu\ge1$.
Their sum gives the nonlinear remainder exactly on the ray. For the
comparator, Hadamard's inequality gives
$$
 -\mu\log\det(I+B)+\mu\operatorname{tr}B\ \ge\ \sum R_i(b_i).
$$
The mixed Hessian product is $\mu\operatorname{tr}(AB)=\sum p_i b_i$,
and the product on the ray is $\mu\operatorname{tr}(A^2)=\sum p_i^2$.
Only $A$ was diagonalized.

For type 3 let $e=L(x)$ and write $D_0,B_0$ for the two linear
increments of $L$. The homogeneous ternary polynomial
$P(ze+sD_0+tB_0)/P(e)$ is hyperbolic with respect to $(1,0,0)$
and equals one there. By the [ternary Lax theorem](https://arxiv.org/abs/math/0304104)
it is $\det(zI+sA+tB)$ for real symmetric $A,B$. The pencil at $z=1$
is positive definite along the segments used here by continuity from
the identity and nonvanishing determinant. This reduces the term to
type 2 on the required plane. No determinant representation on the
whole original space is needed.

Summing the identities and using $g=-Hd$ gives the three comparisons,
including the correct sign for the residual bound. An affine term adds
no nonlinear remainder.

## Why a constrained minimizer suffices

Drop $p_i=0$ since its comparator contribution is nonpositive and its
trial decrease zero. For each other coordinate maximize
$p_i u-R_i(u)$ on the segment joining zero to $b_i$ and denote a
maximizer by $\ell_i p_i$. For $b_i\le0$ take $\ell_i=0$.
Then $r(x)\le\sum_i D_i(\ell_i)$. If $\ell_i>0$, the scalar
decrease is increasing up to $\ell_i$. The maximizing point can be an
endpoint with nonzero derivative.

Here are the precise substitutions in the scalar proof.

* Replace each scalar residual by $D_i(\ell_i)$. All four scalar
  comparisons there use the sign of the integral coefficient, concavity
  and the maxima of the two model decreases. They require no stationarity
  at $\ell_i$. The middle case uses $D_i(\ell_i)\ge0$. Each common trial
  still lower bounds the actual decrease, using the positive-curvature
  extension for $sp_i<1$ and stationarity of the attained search.
* Summing the resulting upper bounds controls $r-k\delta$ for $k=1,2$.
  When a trial is truncated to $\ell_i$, the difference
  $D_i(\ell_i)-D_i(\ell_i)$ vanishes. Thus the proof through the bound
  $r_+\le0.8$ holds unchanged.
* In the small-residual argument, failure of halving still forces
  $D_i(\ell_i)>2D_i(s)$ for some coordinate at the chosen trial.
  The scalar tests force $\ell_i>2s$. Its derivative of the decrease at
  $s$ is strictly positive by strict concavity and maximality on the
  segment. The only remaining use of a scalar minimum was to upper
  bound $D_i(\ell_i)-D_i(s)$ by $\omega_*(b)$ for scalar decrement
  $b<1$ at the trial. This follows by maximizing the lower curvature
  model over all displacements, including the one to $\ell_i p_i$.
  The low-residual contradiction therefore applies in full.

Induction gives the theorem. For sharpness use the two-coordinate
logarithmic example in the scalar proof. It is also a diagonal pencil
and a product of linear factors. Extra coordinates can be independent
copies of $z-\log z$ at $z=1$. This gives a closed example in each
class and dimension claimed.
