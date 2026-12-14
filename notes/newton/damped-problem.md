# Problem

## Exact statement

Let $D\subseteq\mathbb{R}^d$ be an open convex set and let $f\in C^3(D)$ be a **standard self-concordant function** on $D$, that is,
$$
\bigl|D^3 f(x)[w,w,w]\bigr|\le 2\bigl(D^2 f(x)[w,w]\bigr)^{3/2}\qquad\text{for all }x\in D,\ w\in\mathbb{R}^d.
$$
Assume moreover that $\nabla^2 f(x)\succ 0$ for every $x\in D$ (positive definite Hessian everywhere) and that $f$ attains its minimum on $D$ (so $f^\ast=\min_D f$ is finite and some $z^\ast\in D$ has $\nabla f(z^\ast)=0$).

For $z\in D$ define the **Newton step** and the **Newton decrement**
$$
d(z)=-\nabla^2 f(z)^{-1}\nabla f(z),\qquad
\lambda(z)=\sqrt{\nabla f(z)^{\top}\nabla^2 f(z)^{-1}\nabla f(z)}=\sqrt{D^2 f(z)[d(z),d(z)]}.
$$
**Standard damped Newton's method** from $z_0\in D$ is
$$
d_k=d(z_k),\qquad \lambda_k=\lambda(z_k),\qquad
z_{k+1}=z_k+\frac{1}{1+\lambda_k}\,d_k .
$$
(No line search. The step length is the explicit number $1/(1+\lambda_k)$.)

Write the **decrease**
$$
\delta_k=f(z_k)-f(z_{k+1}),\qquad k\ge 0 .
$$

### Well-posedness (standard facts; re-prove briefly if used)

- The iterate stays in $D$ automatically: the step has length $\|z_{k+1}-z_k\|_{z_k}=\frac{\lambda_k}{1+\lambda_k}<1$ in the local norm $\|v\|_{z}=\sqrt{D^2 f(z)[v,v]}$, so $z_{k+1}$ lies in the open Dikin ellipsoid $\{y:\|y-z_k\|_{z_k}<1\}\subseteq D$.
- $\delta_k\ge\omega(\lambda_k)=\lambda_k-\log(1+\lambda_k)>0$ whenever $\lambda_k>0$. If $\lambda_k=0$ then $z_k$ is the minimizer, $z_{k+1}=z_k$, and $\delta_j=0$ for all $j\ge k$.
- Thus $f(z_k)$ is strictly decreasing until the minimizer is reached (which, in general, is not reached in finitely many steps).

## Definitions and notation

A **consecutive concave block** (连续凹块) at index $n$ of length $L\ge 1$ is a chain of $L$ consecutive strict increases of the decreases:
$$
\delta_n<\delta_{n+1}<\cdots<\delta_{n+L}.
$$
Its **length** is the number $L$ of consecutive strict increases. A single strict increase $\delta_n<\delta_{n+1}$ is a block of length $1$; the condition $\delta_n<\delta_{n+1}<\delta_{n+2}$ has length $2$.

## Questions (resolve rigorously; do not assume either side)

**Question 1 (global convexity of the decrease sequence).** Is the sequence $\delta_k$ always non-increasing? Equivalently: does there exist a standard self-concordant $f$ as above (open convex $D\subseteq\mathbb{R}^d$ for some $d$, positive definite Hessian everywhere, attained minimum) and a starting point $z_0\in D$ such that
$$
\delta_0<\delta_1\ ?
$$
(Any index $n$ with $\delta_n<\delta_{n+1}$ is equivalent after restarting at $z_n$.) Give a proof or an explicit, rigorously verified example. Also say which dimensions $d$ admit such an example (in particular decide $d=1$ if it is easy).

**Question 2 (tail convexity).** Does there exist a universal constant $\lambda_\ast>0$ (independent of $f$, $d$, $z_0$) such that, for every $f$, $d$ and $z_0$ as above and every index $N$,
$$
\lambda_N\le\lambda_\ast\ \Longrightarrow\ \delta_{k+1}\le\delta_k\quad\text{for all }k\ge N\ ?
$$
If yes, **prove it and give an explicit value of $\lambda_\ast>0$** (the optimal constant is not required; any explicit proved constant suffices). If no, give a rigorous counterexample family showing that no positive constant works.

**Question 3 (consecutive concave blocks in fixed dimension).** Fix an integer $d\ge 2$ (**prioritize $d=2$**). For every integer $L\ge 2$, does there exist a standard self-concordant $f$ on an open convex $D\subseteq\mathbb{R}^d$ (positive definite Hessian everywhere, attained minimum), a starting point $z_0\in D$ and an index $n$ with
$$
\delta_n<\delta_{n+1}<\cdots<\delta_{n+L}\ ?
$$
Or is there a finite upper bound $L(d)$, depending only on $d$, on the length of every consecutive concave block over all such $f$, $z_0$, $n$ in dimension $d$? Decide $d=2$ first; then say what happens for general fixed $d\ge 2$ and whether the answer depends on $d$. (Embedding a $2$-dimensional example into higher dimension by adding unused coordinates is allowed only if the resulting function is shown to be standard self-concordant with positive definite Hessian, attained minimum and the same damped trajectory; do not assume it.)

## Targets and stopping conditions

- Decide Questions 1, 2, 3 with complete rigorous proofs (or rigorously checked explicit constructions). Priority order: Question 1 (quick warm-up, decides whether a concave step can happen at all), then Question 3 for $d=2$ and Question 2 in parallel.
- Question 2 and Question 3 interact: if Question 3 has a positive answer for every $L$, a positive Question 2 (tail convexity with some $\lambda_\ast$) means such long blocks must occur only while $\lambda_k>\lambda_\ast$; if Question 2 is false, record how $\lambda_N$ can be small while a concave step still occurs.
- Stop when the three questions are decided and verified, or when an irreducible obstruction for a question is documented with evidence. A single trajectory is not required to have infinitely many increasing steps; do not assume the tail question from the exact-line-search theory.

## Background and references

**Exact-line-search Newton results in `background/` are context only and are NOT premises for the damped method.** The damped step $1/(1+\lambda_k)$ differs from the exact line-search step, so the iterates, the decreases $\delta_k$ and all inequalities change. In particular the exact-line-search tail theorem and the exact-line-search arbitrary-length constructions cannot be quoted for damped Newton; at best they suggest which mechanisms to try, and anything used here must be re-proved for the damped step.

Copies are in `background/` (see `background/README.md`; originals in `runtime/projects/newton-tail` and `runtime/projects/newton-concave-dimension`, which must not be modified):

- newton-tail F010 (with dependencies `newton-tail_dep_*.md`): for exact line search, tail threshold $\lambda_N\le 1/4$ gives $\delta_{k+1}\le\delta_k$ for $k\ge N$.
- newton-concave-dimension F019 (via F003, F013, F015, F017): for exact line search, in every fixed dimension $d\ge 2$ every length $L\ge 2$ occurs.
- newton-concave-dimension F021 and F025: a single 2D simplex-barrier function $f(x,y)=-By-\log x-\log y-\log(1-x-y)$ whose exact-line-search trajectories have arbitrarily long blocks.

Standard external facts about self-concordant functions (Nesterov–Nemirovskii; Nesterov, *Introductory Lectures on Convex Optimization*, Section 4.1) may be used as leads. Examples: the Dikin ellipsoid lies in $D$; $f(z_{k+1})\le f(z_k)-\omega(\lambda_k)$ for the damped step; $\omega(\lambda)\le f(z)-f^\ast\le\omega_\ast(\lambda)$ with $\omega_\ast(\lambda)=-\lambda-\log(1-\lambda)$ for $\lambda<1$. Any such fact used as a premise in a submitted proof must be proved or cited with a precise statement as the verifier requires. Do not rely on a recalled formula without checking it.

## Constraints

- Standard damped Newton's method with step length $1/(1+\lambda_k)$ only. No exact line search, no L-BFGS, no other optimization methods.
- Do not chase optimal constants in Question 2.
- Numerical evidence is a lead, not a proof. A claimed construction or bound must be checked rigorously (exact or certified computation, or a rigorous analytic argument).
- Do not publish, push to GitHub, open issues, or contact authors.
- See RUN_POLICY.md for run policy.
