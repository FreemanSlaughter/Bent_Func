# The unique varying-radical class at weight 544

Let Q be a nonsingular alternating form on ten bits. Let J(x,z)=B(x)+zL(x), where B has fourth part Γ(Q) and L has degree at most two. Suppose wt J=544 and L is nonzero. Up to affine equivalence preserving the polar form extended with radical z, there is exactly one possibility. Using σᵢ for elementary symmetric functions, a model is

    B=1+σ₃(x)+σ₄(x),    L=1+σ₁(e)+σ₂(e),    e=(x₁,x₂,x₃,x₄).

In these coordinates Q is the polar of σ₂(x). We have wt B=232, wt(B+L)=312, wt L=384. The polar P of L has rank four, and P+Q has rank six. In fact the span of the first four coordinate covectors is nonsingular for the inverse polar, with matrix equal to its own inverse (ones off the diagonal). This proves the rank statement. The [checker](check_vary544.py) verifies the weights. In the rank-ten problem this fixes J for every parity weight whenever w=544 and J varies along the radical. It does not assert the existence of compatible spectra.

## Transverse and rank bounds

Follow the [transverse-section proof](gap540.md), choosing B of smallest weight over all affine sections z=ℓ(x). The affine case of nonzero L was ruled out in the [rank-pair bounds](r10pairs.md). For d the rank of P the [Gram bound](r10pairs.md) gives

    544 = wt L + 2 wt(B(1+L)),
    wt(B(1+L)) ≥ 32,42,42,40,50 for d=2,4,6,8,10 respectively.

These floors use the sixth part Γ(Q)P in the preceding simultaneous normal forms. They force wt L<512 and d≤6, so wt L=256,384,448. The maximum absolute transform of L(−1)^B equals 544−2 wt B, at least √wt L by Parseval. By the [quartic classification](quartic10.md), wt B is 232,260 or 264, the last only if wt L=256.

At rank two, L indicates an affine eight-flat. The checker uses all three [classified models](form10.md) for B. For each of the 697004 flats it sums (−1)^B there by averaging four signed Walsh coefficients as in the transverse-section proof. For each model no sum equals 544−2 wt B.

## Harmonic comparison for ranks four and six

Write F for the unnormalized transform of the indicator B. The sign of L has normalized transform 2^(−d/2) S supported on a linear d-space R. Here S is a quadratic sign on R and S(0)=1. This follows by completing squares in paired coordinates, since wt L<512. Put b=wt B and m=wt L. We require

    Σ_{a in R, a≠0} F(a) S(a) = 2^(d/2)(544−b−m)−b.

Indeed the sum including zero, divided by 2^(d/2), equals Σ B(−1)^L=wt(B+L)−wt L. Thus the absolute sum of F over the nonzero points of R must be at least the following amounts.

| b | Rank 4 | Rank 6 |
|---:|---:|---:|
| 232 | 520 | 1320 |
| 260 | 660 | 1572 |

When b=232, the [twelve-point description](quartic10.md) gives at most d(d+1)/2 characters of magnitude 48 in R, the others of magnitude at most eight. For rank four we need exactly ten, and for rank six we need exactly 21 since 20·48+43·8=1304. Equality in the edge-count bound requires all the edges of a clique on d+1 vertices. Indeed in the independent case the maximum comes only from one nontrivial coset by strict convexity. In the exceptional dependent case all occupied groups have even size, at most one of size four and the rest of size two, giving fewer edges.

By [permutation symmetry](split10.md) take R to be the first d coordinates. For d=6 the frequencies of weights five and six vanish, lowering the bound to 21·48+35·8=1288. For d=4, the F values on weights 1,2,3,4 are −48,48,8,−8 respectively. All signs are forced to oppose F, giving S=(−1)^σ₂ on R. Inversion gives the model in the statement. Its transverse differences have absolute values 0,16,80 with multiplicities 640,336,48 respectively.

## The 260-point model

Use the coordinates of [the weight-260 class](form10.md) with blocks of sizes 6,2,2. On dual coordinates write X for the projection of R onto the first six, Y for its kernel on the last four and a=dim X. For every x in X the last four coordinates form a coset of Y, the zero coset when x is zero. Bound the sum of |F| for each nonzero x by the maximum over these cosets separately, using the exact zero coset at x=0 and omitting the origin. The checker generates X,Y by the increasing greedy basis and gives the following maxima over both spaces.

| d | a in increasing order | Upper bounds |
|---:|---|---|
| 4 | 0,1,2,3,4 | 636,596,580,476,500 |
| 6 | 2,3,4,5,6 | 1636,1412,1372,1292,1596 |

Thus only d=6 with a=2 or 6 requires attention. For a=6 the last four coordinates are a linear map of x. For each x of weight two or five a nonzero value would lose at least 32 against the upper bound, since |F| is 44 at the zero coset and at most 12 elsewhere. These x span, so the map vanishes. The actual absolute sum is then 1540, too small.

For a=2 examine x=0. All fifteen nonzero frequencies here lie in R. The six supported on one of the two-bit blocks have F=76, and the nine others have F=20. The allowable loss from the bound is only 64, so S is negative on each of the six axis points. At a pair of nonzero block values u,v its sign is therefore (−1)^P(u,v) for a bilinear form P, by polarization. For each u at most two v can give a negative sign. At least three of the nine signs therefore lose 40 each. This is impossible and proves uniqueness.
