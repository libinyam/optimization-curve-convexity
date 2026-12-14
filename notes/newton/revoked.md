# Revoked Newton facts

These records were withdrawn inside the corresponding HyProver project. They are not theorems and must not be used as premises. The files under `proofs/newton/revoked/` keep the withdrawn text so the gap is visible. Gradient-descent facts F001 and F019 in `proofs/revoked/` are a different list.


## newton-isolated

### F007 · Finite-horizon boundary tracking by error accumulation without contraction

Fact id `4100782fc03628ab`. Predecessors at revocation: F002. File: [`proofs/newton/revoked/isolated/F007-4100782fc03628ab.md`](../../proofs/newton/revoked/isolated/F007-4100782fc03628ab.md).

Reason: Concrete proof defect in knowledge/proofs/4100782fc03628ab.md. Line 8 chooses eta with C_*eta<=1/2, but line 10 then claims the induction hypothesis and this inequality give y_j<=y/2^j and writes y_{j+1}<=C*y/2^(j+1)<=y/2^j. From F002 one has only y_{j+1}<=C*y_j and y_j<=y/2^j, hence y_{j+1}<=C*y/2^j; obtaining a factor 1/2 requires C<=1 (or a correctly propagated C^j bound). C_*eta<=1/2 supplies no such restricti...

### F008 · Unbounded isolated convexity failures for exact-line-search Newton

Fact id `9ad86be9fbe51a81`. Predecessors at revocation: none. File: [`proofs/newton/revoked/isolated/F008-9ad86be9fbe51a81.md`](../../proofs/newton/revoked/isolated/F008-9ad86be9fbe51a81.md).

Reason: Checked the complete 6346-character proof in part-0001, including the limiting line-search map, explicit two-cycle, invariant neighborhoods, uniform perturbation argument, decrease separation, shadowing, and final counting. The proof hash matches the frozen manifest and no predecessor facts are used. The overall construction is coherent, but Section 1 contains a concrete false intermediate limit, so the proof cann...

### F010 · Unbounded isolated exact-line-search convexity failures via boundary-cycle tracking

Fact id `46be50a0d1b2a36f`. Predecessors at revocation: F005, F007. File: [`proofs/newton/revoked/isolated/F010-46be50a0d1b2a36f.md`](../../proofs/newton/revoked/isolated/F010-46be50a0d1b2a36f.md).

Reason: F010 has a concrete false indexing claim. F005 fixes a>1>b>0, T(a)=b, T(b)=a, and delta(b)>delta(a). F007 applied from (a,y0), exactly as in F010, therefore controls delta_even near delta(a) and delta_odd near delta(b). For epsilon=gamma/4 it proves delta_(2j)<delta_(2j+1) for 0<=j<=M, hence the pattern delta_0<delta_1>delta_2<delta_3>... . At the indices n=2j+1 asserted isolated in F010, one has delta_(n-1)<delta...

### F011 · Explicit quantitative finite-horizon tracking at the boundary two-cycle

Fact id `f26280024f58c011`. Predecessors at revocation: F002, F005, F007. File: [`proofs/newton/revoked/isolated/F011-f26280024f58c011.md`](../../proofs/newton/revoked/isolated/F011-f26280024f58c011.md).

Reason: Concrete proof defect in knowledge/proofs/f26280024f58c011.md. Line 16 uses eta_N<=1/(2C) to obtain only C*y0<=1/2. Line 28 then asserts y_{j+1}<=C*y0/2^j<=y0/2^(j+1), which requires C<=1. F002 supplies only Y(x,y)<=C_K*y for an arbitrary finite C_K (its proof explicitly permits enlarging C_K), and the exact update Y=y*(1+t*(1-y)) has limiting multiplier 1+tau(x)>1; no active predecessor supplies C<=1. Consequentl...

### F013 · Unbounded isolated failures via the even-indexed F005/F007 alternation

Fact id `2a065f69e60e2c8c`. Predecessors at revocation: F005, F007. File: [`proofs/newton/revoked/isolated/F013-2a065f69e60e2c8c.md`](../../proofs/newton/revoked/isolated/F013-2a065f69e60e2c8c.md).

Reason: F013 has a concrete finite-horizon off-by-one in its isolation proof. It applies F007 with N=2M, which controls delta_j only for 0<=j<2M, i.e. delta_0 through delta_{2M-1}. For the last counted index n=2M-2, the failure comparison delta_n<delta_{n+1} is delta_{2M-2}<delta_{2M-1} and is controlled, but right isolation additionally requires delta_{n+1}>delta_{n+2}, namely delta_{2M-1}>delta_{2M}. The stored proof as...

### F014 · Corrected analytic unboundedness bridge via finite-horizon boundary tracking

Fact id `c906ac9f0717f69e`. Predecessors at revocation: F002, F005, F007. File: [`proofs/newton/revoked/isolated/F014-c906ac9f0717f69e.md`](../../proofs/newton/revoked/isolated/F014-c906ac9f0717f69e.md).

Reason: F014 has a concrete finite-horizon off-by-one in its isolation proof. Its proof applies F007 with N=2M+1, which controls delta_j only for 0<=j<=2M. For the last counted index n=2M-1, the failure comparison delta_n<delta_{n+1} is delta_{2M-1}<delta_{2M} and is controlled. But right isolation requires delta_{n+1}>delta_{n+2}, namely delta_{2M}>delta_{2M+1}, and delta_{2M+1} is outside the stated horizon. The proof's...

### F017 · Correct isolated-failure counting with the full 2M+1 decrease horizon

Fact id `17ddec6ee8f87b7c`. Predecessors at revocation: F011. File: [`proofs/newton/revoked/isolated/F017-17ddec6ee8f87b7c.md`](../../proofs/newton/revoked/isolated/F017-17ddec6ee8f87b7c.md).

Reason: Concrete proof defect in knowledge/proofs/f26280024f58c011.md. Line 16 uses eta_N<=1/(2C) to obtain only C*y0<=1/2. Line 28 then asserts y_{j+1}<=C*y0/2^j<=y0/2^(j+1), which requires C<=1. F002 supplies only Y(x,y)<=C_K*y for an arbitrary finite C_K (its proof explicitly permits enlarging C_K), and the exact update Y=y*(1+t*(1-y)) has limiting multiplier 1+tau(x)>1; no active predecessor supplies C<=1. Consequentl...

### F018 · Independent high-start unboundedness bridge from F005 and F007 with corrected horizon

Fact id `0685bf44f7203dcf`. Predecessors at revocation: F005, F007. File: [`proofs/newton/revoked/isolated/F018-0685bf44f7203dcf.md`](../../proofs/newton/revoked/isolated/F018-0685bf44f7203dcf.md).

Reason: Concrete proof defect in knowledge/proofs/4100782fc03628ab.md. Line 8 chooses eta with C_*eta<=1/2, but line 10 then claims the induction hypothesis and this inequality give y_j<=y/2^j and writes y_{j+1}<=C*y/2^(j+1)<=y/2^j. From F002 one has only y_{j+1}<=C*y_j and y_j<=y/2^j, hence y_{j+1}<=C*y/2^j; obtaining a factor 1/2 requires C<=1 (or a correctly propagated C^j bound). C_*eta<=1/2 supplies no such restricti...


## newton-concave-length

### F007 · Arbitrary-length blocks by finite-path self-concordant interpolation

Fact id `7b17891edb1132c4`. Predecessors at revocation: none. File: [`proofs/newton/revoked/concave-length/F007-7b17891edb1132c4.md`](../../proofs/newton/revoked/concave-length/F007-7b17891edb1132c4.md).

Reason: The construction is impossible as stated. Take L=2, so M=3 and Delta=(1,2,3). The staircase has w0=(2,sqrt(2)), w1=(sqrt(3),sqrt(2)), w2=(sqrt(3),0), w3=0. With a_k=epsilon w_k and d0=a1-a0, the claimed jets give phi_0'(0)=-||d0||^2 and phi_0'(1)=0. Strict convexity makes phi_0' increasing, hence phi_0(0)-phi_0(1) <= ||d0||^2. But the claimed decrease is delta_0=epsilon^2/2, whereas ||d0||^2=epsilon^2(2-sqrt(3))^2...

### F008 · Conditional augmentation of a concave block by a synchronized log-barrier gadget

Fact id `f6a1c0fb8bb191c6`. Predecessors at revocation: none. File: [`proofs/newton/revoked/concave-length/F008-f6a1c0fb8bb191c6.md`](../../proofs/newton/revoked/concave-length/F008-f6a1c0fb8bb191c6.md).

Reason: The published proof uses the false identity Delta_{K-1}-Delta_{K-2}=D_0+lambda(D(s)-D_0). The statement defines Delta_k=delta_k(p)+lambda delta_k(p(s)), so the actual final gap is D_0+lambda D(s), where D(s)=delta_{K-1}(p(s))-delta_{K-2}(p(s)). The erroneous identity would correspond to decreases (1-lambda)delta_k(p)+lambda delta_k(p(s)), not the stated sum. Consequently the claimed small-s, lambda<=1 augmentation...


## newton-concave-dimension

### F004 · Every consecutive concave block length occurs in dimension two

Fact id `9e0d33c3308425b4`. Predecessors at revocation: F003. File: [`proofs/newton/revoked/concave-dimension/F004-9e0d33c3308425b4.md`](../../proofs/newton/revoked/concave-dimension/F004-9e0d33c3308425b4.md).

Reason: The Newton-jet step is algebraically false as written. With w_k=-G_k-2*mu*d_k, w_k.d_k>0, r_k=w_k/sqrt(w_k.d_k), and H_k=2*mu*I+r_k*r_k^T, one obtains H_k*d_k=2*mu*d_k+w_k*sqrt(w_k.d_k), not 2*mu*d_k+w_k=-G_k unless w_k.d_k=1, which is neither assumed nor implied by the choice of mu. Thus grad F(x_k)=-H_k*d_k fails, so the asserted Newton directions d_k do not follow. The construction needs H_k=2*mu*I+w_k*w_k^T/(w...

### F006 · Unbounded consecutive concave block length in every fixed dimension at least two

Fact id `c259bf70e0f6e457`. Predecessors at revocation: F004. File: [`proofs/newton/revoked/concave-dimension/F006-c259bf70e0f6e457.md`](../../proofs/newton/revoked/concave-dimension/F006-c259bf70e0f6e457.md).

Reason: The Newton-jet step is algebraically false as written. With w_k=-G_k-2*mu*d_k, w_k.d_k>0, r_k=w_k/sqrt(w_k.d_k), and H_k=2*mu*I+r_k*r_k^T, one obtains H_k*d_k=2*mu*d_k+w_k*sqrt(w_k.d_k), not 2*mu*d_k+w_k=-G_k unless w_k.d_k=1, which is neither assumed nor implied by the choice of mu. Thus grad F(x_k)=-H_k*d_k fails, so the asserted Newton directions d_k do not follow. The construction needs H_k=2*mu*I+w_k*w_k^T/(w...

### F010 · Arbitrary-length two-dimensional concave blocks via corrected polygon interpolation

Fact id `4009511fe7ae8f0b`. Predecessors at revocation: F003. File: [`proofs/newton/revoked/concave-dimension/F010-4009511fe7ae8f0b.md`](../../proofs/newton/revoked/concave-dimension/F010-4009511fe7ae8f0b.md).

Reason: The proof rotates an orthonormal eigenbasis of A_k=mu*I+w_k*w_k^T/alpha_k to avoid finitely many forbidden directions. Since w_k!=0, A_k has distinct eigenvalues mu and mu+||w_k||^2/alpha_k, so such a rotation does not preserve an eigenbasis. This is not merely hypothetical: for L=3, M=4, take the square vertices (1,0),(0,1),(-1,0),(0,-1). At k=1, n_1=(1,1)/sqrt(2) and d_1=(-1,-1), hence w_1 is parallel to n_1 and...

### F014 · Smoothing and finite Hessian realization for an affine-max base

Fact id `024be913194e1d88`. Predecessors at revocation: F003. File: [`proofs/newton/revoked/concave-dimension/F014-024be913194e1d88.md`](../../proofs/newton/revoked/concave-dimension/F014-024be913194e1d88.md).

Reason: F014 repeats the material eigenbasis-rotation defect already identified in revoked F004. In the paragraph beginning 'It remains to add the prescribed positive-definite Hessian increments B_k', it writes B_k=sum c_{k,l}u_{k,l}u_{k,l}^T with an orthonormal eigenbasis and then rotates that basis to avoid finitely many directions while still using the same eigenvalues. If B_k has distinct eigenvalues, such a rotated b...

## damped-newton-curve

These four records were withdrawn. They are not premises. They are not the exact-line-search or gradient-descent facts that use the same labels. Files: [`proofs/newton/damped/revoked/`](../../proofs/newton/damped/revoked/).

- F008 (`ee548175a2fafcee`): Damped Newton tail convexity with universal threshold 1/3.
- F013 (`30da5e7497482b40`): Damped Newton tail convexity with universal threshold 1/3 (corrected proof).
- F014 (`8b1860c94083f962`): Dikin ellipsoid feasibility of the standard damped Newton step.
- F019 (`614a809ca43106fe`): Boundary blow-up gives unit Dikin containment and global damped feasibility.

The active tail statement for an existing trajectory is F020. The active boundary-blow-up statement is F021.
