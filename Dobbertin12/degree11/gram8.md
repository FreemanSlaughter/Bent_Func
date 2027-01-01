# Coupled parity tests for constant matrices

Use the [rank-eight notation](guide8.md) and [charges](const960.md). In j units the ceilings are 3128/28 and 3264/28. Beyond h, j and frequency charges use 3/14 per one of π on active inputs, X/8 mod 2 on inactive F=0, or (Z−r)/8 mod 2 on J=0. Where no active frequency estimate is used the active rate can be 1/4. Write Γ for exterior divided square, C=Γ(q). In formulas for tops identify quadratics with their polars. See also [weight 1088](leaf8.md).

## Eight-bit quartics

For a four-form f put rᵢ=rank(f∧· on exterior degree i). Any word of degree at most four with this fourth part has weight at least r₂+2(1+r₁) if f≠0. Evaluate all monomials through degree two on its support, with row span V. The dot product on V has rank r₂ by the full-degree coefficient rule. The affine rows are in its radical and span at least 1+r₁ dimensions. Any affine word vanishing there has linear part in the kernel of f∧· by multiplying the supported word by it. Now dim V + dim(rad V) is at most the support size. Round up to the residue twice the parity of complementary unordered monomial pairs in f, modulo four. This follows by integer inclusion-exclusion for xor, retaining singles and pairs. Call the bound g(f), with g(0)=0.

The [finite calculation](check_gram8.cpp) uses the [companion block enumeration](twisted8.md) for H with q, running through all 10795 nonzero decomposable two-forms and zero as q+P. For type 22 of P, q=P+K splits into two nonsingular four-bit blocks. Enumerate the mixed 4 by 4 matrix of H up to transvections preserving the separate forms, then both diagonal blocks freely. Joining each matrix with smaller neighbors suffices since each generator is an involution.

## A triangle of zeros in J

Write J=B+ab+La+Rb, D=B+LR, d=wt D, with polars P,H of L,R and vanishing exterior label. Thus j=64+d/2. At each exterior setting write

    Z−r = constant in a,b + 4(La+Rb+ab) + 8(L'a+R'b+Yab)    mod 16

using integer addition. The polar of Y agrees with that of the corresponding coefficient from X after removing its constant multiple of 4 and dividing by eight, by order-four divisibility of X+Z by sixteen. The fourth parts of L',R' are Γ(P),Γ(H) with an additional C for the coordinate z if T=q+z. Indeed integer coefficients of order four in X,Z are divisible by eight and those of order five by sixteen. The bit lift of a quadratic contributes its divided square after the carry. For z the coefficient in r is −2 times the sign of q, contributing the additional term.

Put W₁=L'+L+YL, W₂=R'+R+YR and W₃=W₁+W₂. When D=0 the three zeros of J form a triangle. Along b=L and a=R the differences of (Z−r)/8 mod 2 are W₁,W₂. The third edge gives W₃. Two nonzero edges force at least one error. If f=C+PH and gᵢ is the fourth part of Wᵢ+D, then

    wt(Wᵢ on D=0) ≥ max(0,(g(gᵢ)+g(f+gᵢ)−d)/2).

Use twice the cheaper combined exterior slice price. Thus in units of 1/28 beyond 64 use the lower bound

    B = 14d + 6 Σᵢ max(0,(g(gᵢ)+g(f+gᵢ)−d)/2).

This increases with d, allowing d=g(f). The program stores minima over all representatives of each triple.

## Weight 1024 with F containing zu

By [the balanced comparison](constbal8.md), to exclude paired J it suffices to consider

    F=A+uM+vN+zH+zu,    K=q+M,    E=A+qH,

with polar span two and dependent polars of M,N. Put s=|{K=N=0}|, e=wt(E there). Then h=64−s/4+e/2 and j≥72. Type ik records the half-ranks before and after adding q.

If N has positive rank, shear v by u if needed so M is affine. If N and K have different polars then wt N + wt(N+K) ≥176 by the rank triangle, so s≤108. The uv coefficient of π has fourth part qN by [the paired coefficient calculation](const960.md), nonzero by injectivity modulo q. This gives 16 errors and 72+37+16·3/14 exceeds the limit. If N has polar q then j≥79. Distinct functions N,K give s≤72. When N=K, s≤136 and e≥10 by the six-form qC, again impossible.

A constant one N costs too much. For nonconstant affine N we need s>96, so K vanishes on N=0 by the quadratic minimum. Hence s=128 and e≥8 since C+qH has no linear factor. On N=1, at either fixed u the v difference of π has fourth part C+qR for some R before restriction. Indeed the X difference is 4N+8U with U cubic or lower in x,z, and substituting z=1+q in U supplies only a q multiple at degree four. The sign difference adds A+(1+q)H up to lower terms. Thus there are at least eight occurrences per u on this hyperplane. Using no active frequency charge gives 72+32+4+16/4=112.

We may take N=0, with independent P (the polar of M) and H. If the J exterior label in its paired basis is nonzero, use j≥88 by [the exterior estimate](pairj1088.md). Otherwise the null direction of its matrix must be v, since this is the unique zero polar direction. Thus its pair is uz.

### Simultaneous X differences

Fix v and write the u coefficient in X as

    4(z+M)+8(L+zQ)    mod 16.

Here L has fourth part Γ(P), and Q has degree at most two by integer lifting. Define

    V=L+M+MQ,        O=1+M+H+Q.

On K=1 the active u difference of π is V. On K=0 the inactive difference of X/8 mod 2 is V when E=0, and the active difference of π is V+E+O. These follow by substituting z=q and 1+q and subtracting the active sign. With ν=wt V, b₁=wt(V on K=1), ω=wt(O on K=0), the number charged on this slice is at least

    max(b₁, ν−e, ω+b₁−e, ceil((ν+ω+b₁−e)/2)).

The last inequality follows pointwise on K=0 by adding the two differences as counts, allowing E to remove one from the doubled bound. This test on X is independent of the matrix of J.

For half-rank i of P use ν≥30 at i=4 by the twisted bound on Γ(P)+PQ. At i=3 use ν≥16 from four six-bit sections, since multiplying the restricted top by P gives the volume. For type 31 a minimum K has support one such section and b₁≥4. Positive ω is at least 64,32,16 for K of ranks 0,2,4 respectively and minimum weight. For rank two the three six-bit sections off the support have a common quadratic part, giving at least 48 if nonzero, and otherwise a nonzero section costs 32. Rank four follows by degree four of (1+K)O.

If ω=0 for these ranks then O is zero or K. For rank four a six-flat cannot lie in the support of K. Its image in the four-bit block would contain a plane, impossible since the six-set meets each nontrivial translate in two points. The other ranks follow from minimum weight. Hence the polar of Q and of Y is P+H+o with o zero or the polar of K. The three gᵢ in the triangle calculation indexed by X'=P,H,P+H are

    Γ(X') + X'o + [X'=P]C.

The fourth part of V is Γ(P)+P(H+o). Besides B the program minimizes B+12g(top V), since the term ν−e allows this joint bound after subtracting 12e in units of 1/28.

### Finite comparison and last pattern

Write (i,k),(j',t),(l,w) for the types of P,H,P+H. With a=wt K and s=256−a the frequency addition is at least

    ( max(0,16a−128√a) + max(0,18s−256√s,18s−128b−36e) ) / 56,
    b=min(√s,(2^j'+2^w)/2) + min(√s,(2^t+2^l)/2).

This is the [balanced signed estimate](constbal8.md) on K=0 and the zero-frequency estimate on K=1. Already j≥72 forces a<128 so a is minimum. For k=0 use the [twisted bound](twisted8.md) on E. For k=1 the three avoiding hyperplanes give e≥12, improved to 18 when j',t,l,w are all at least three as proved at the end of the balanced comparison.

The [integer check](check_gram8.py) in units of 1/56 rounds square-root subtractions up. It uses the earlier paired j floors, rank triangles for all even translations by q and linearity of symplectic trace where determined. Of 801 triples, only P of types 22,31,41,40 need the detailed tests. All cases with a nonzero exterior label fail. Otherwise for ω=0 use both triangle bounds. Only type 22,42,42 with ω positive remains. Its parameters are a=96,s=160,b=20. Direct substitution shows d≥24 or max(ν,ω)≥24 is impossible. Thus d=16 by the low-weight theorem for Reed–Muller codes, and C+PH is decomposable.

Split q=P+K in four-bit blocks y,t respectively. The fourth part C+PH has coefficient one on the t volume and no terms of type yt³. A decomposable form with these properties equals the t volume, by writing the four factors as the t coordinates plus linear forms on y. Therefore H has no mixed part since wedging with P on linear forms in y is injective. Its t part equals K, and P times its y part is the y volume.

Since ω<24, O depends only on t. A nonzero y quadratic part would cost at least four on each of ten K-zero sections. Otherwise a nonzero affine y slope would occur on at least four sections by the four-bit quadratic spectrum of K, costing eight each. Now V has fourth part P(K+O). If the second factor has nonzero polar the Gram bound gives at least 24 (r₁≥6, r₂≥10 by using one pair in each block and the eight mixed products for a rank-two subpair). Hence O has polar K. On K=0 it is affine in t, giving either zero or at least four whole sections of sixteen. This contradicts 0<ω<24, completing the paired J exclusion.
