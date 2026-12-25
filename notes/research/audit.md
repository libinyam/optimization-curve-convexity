# Independent audit addendum

Base revision 1718affe66dd6d2005260f82657de5803f35d1dc. The historical
[statements](../newton/statements.md), [revocation list](../newton/revoked.md),
[damped audit](../newton/damped-audit.md) and completion reports are unchanged.
The results here are mathematical arguments supported by reproducible arithmetic.
They have no controller sign-off or proof-assistant certificate.

## Exact search, isolated failures

The conclusion of [F019](../../proofs/newton/isolated/F019-81d4aa572804357d.md)
is valid. The [new proof](isolated.md) is self-contained and gives the
asymptotic number of failures. The original chain was accepted by the
independent verifier. The archive has no passing controller completion.
The following distinctions matter when reusing the argument.

* [F001](../../proofs/newton/isolated/F001-5c4f36556a58e503.md) correctly
  reduces the ray derivative to a scalar equation. The limiting second
  contribution is $-\log(1+t)$, after subtraction at the starting point.
* [F002](../../proofs/newton/isolated/F002-dff917688a194eee.md) requires
  a repair in its proof of uniformity. A common interval containing
  every limiting optimum need not be feasible for every point of a compact
  set. For instance $K=\{2,10\}$ requires a step
  $\tau(2)=(\sqrt5-1)/2$ but for $x=10$ the cap is $1/9$.
  Use local implicit charts and a finite subcover. Also the stated cap
  $1/(x-1)$ for $x>1$ uses $y\le1$, which suffices near the face.
* [F005](../../proofs/newton/isolated/F005-4455630b645ba25e.md) correctly
  gives the cycle and the sign. The two step multipliers have ratio
  $(a/b)^2$, and $a+b<4$ gives the strict logarithm comparison.
* [F016](../../proofs/newton/isolated/F016-104dd8d5d001101a.md)
  correctly updates the second coordinate as $y(1+(1-y)t)$.
  Continuity at the two cycle points alone does not justify mutually
  strictly invariant intervals. The product of the two derivatives is
  less than $1/5$, which supplies the needed contraction for the
  two-step map. In the displayed identity preceding the definition of
  the boundary decrease, the post-step value should be $f(Q,R)$ in
  place of $f(x,R)$. For any fixed finite horizon one can also compose
  the two local maps a finite number of times and use continuity.
* [F015](../../proofs/newton/isolated/F015-426b8f0617676b51.md) and F019
  correctly count even-index rises. Checking the right neighbor of the
  last one requires $\delta_{2M}$, hence points through $z_{2M+1}$.
  The contraction proof supplies this extra step.

No withdrawn fact is used. The older controller attempts recorded as
fact_defect and stale remain part of the history.

## Domains and scalar examples

The [old exact-search invariance argument](../../proofs/newton/tail/F005-4561ab89cfb4dc95.md)
uses feasibility of a full Newton step. Mere attainment on a restricted
open ray does not imply that the full step is feasible.
The [new proof](exact-tail.md) compares against the damped point using
the sign of the ray derivative. The stronger argument follows only the
attained segment. These results require an existing trajectory.
The restricted strip in the paper still rules out unconditional feasibility.

[Damped F004](../../proofs/newton/damped/F004-f4aea2cc088407c4.md)
already proves the scalar unbounded-block statement. Its Taylor
coefficient is $2/3$ and the decrement is $1+e+O(e^2)$.
Including dimension one credits that proof. The sharp universal
threshold and sharp residual cost require the separate
[joint estimate](damped-sharp.md).

For the older whole-plane construction the manuscript now explicitly
bounds the central bump by one, takes a positive final scaling and
permits arbitrary positive weights. To obtain exactly two steps ending
at the minimizer one may prepend a third weight and start at the second
vertex. Merely taking the prefix of a longer run need not preserve the
terminal condition.

## Checks and limits

The original two-log example in the numerical part of the historical
F010 script uses point arithmetic. The new rational checker separately
encloses four steps. The symbolic simplex checker now cancels substituted
factors before combining them, following the archived remaining-identities
checker. It retains the 20 identities and the deliberately false control.
A line marked FAIL for that control is expected. The historical output
files have not been regenerated.

The arithmetic checks cover specific identities, finite examples and
polynomial inequalities. Smoothness, compactness, induction and limiting
arguments in the text still require human mathematical review.
