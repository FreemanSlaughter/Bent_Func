# Balanced rank-two parity, odd ranks 2,4,6,6

Continue the [two-large-phase analysis](balanced_one.md) with quadratic or lower phases. The remaining odd half-ranks 1233 and even half-ranks 2100 are impossible. Thus with exactly two odd ranks above four both smaller odd ranks must equal four.

Write A,B for the two smaller odd polars of rank two and four, with disjoint supports, and C=A+B for each large polar. Use the nine core bits and write z for the three radical coordinates of C. The even polars are B,A,0,0 in that order. The earlier reduction gives a budget of 179 beyond the even support minima and the origin. The common fourth part D must be zero or a volume. Each odd slice costs at least

    3h/4 + l,     h=wt H,     l=16·2^j − Σ rY/32

for that slice with half-rank j and phase sign r. On the last two even slices the affine words T vanish. Otherwise the cost of at least 112 in addition to the two large corrections costing at least 72 is impossible. Nonzero K on these two slices is charged on its entire support.

## A row estimate at rank six

Use a common sign modulation so that the phase on the chosen slice depends on just six coordinates x. Modulation adds an affine term to that phase and preserves H and all costs. Let σ be the dual sign of r on x. The Fourier support is now the 64 frequencies (a,0). Put

    δ(a)=4−σ(a) hat(Y)(a,0)/128,     l=Σδ/2,
    R(x)=Σ_z (9−r(x)Y(x,z))/4.

Here δ≥0 by the physical coefficient bound. Each term of R is a nonnegative integer of parity H at the corresponding point. Fourier inversion gives

    R(x)−2 = (1/2) Σₐ r(x) σ(a) (−1)^(a·x) δ(a).

For any nonnegative weights m(x), this implies

    Σ m(x)(R(x)−2) ≤ l · maxₐ σ(a) hat(mr)(a).                  (1)

In particular any nonempty correction independent of z costs at least six in l.

When D=0, **3h/4+l≥66**. Indeed h≥64 by the divided-square bound and h≥88 suffices. Below 88 the correction ignores z by the [rigidity argument](../degree11/last448.md). Its six-variable weight is even by degree, so only h=64,80 occur. At 80 use l≥6. At 64 the eight occupied rows have zero sum and their binary second moment matrix is the inverse polar of C. This follows by pairing the top Γ(C) with the quadratic monomials in paired coordinates and then changing basis. Thus these rows span affinely. Send an affine basis to zero and the six units. The eighth point becomes the all-ones vector. Now the inverse polar is the off-diagonal-ones matrix, which is its own inverse, so use r the sign of the elementary symmetric quadratic. The affine difference from the actual quadratic only reindexes the signed coefficients. For m the indicator of the eight rows, σ hat(mr) takes values 2 and −6. For instance this follows by substituting frequencies of weights 0 through 6 into the two transforms. Equation (1) gives l≥48/2=24.

## A constraint on the two radical slopes

The last two large phase signs must have distinct slopes on z. Coincidence costs at least 128 on the 64 common frequencies by the bound on the sum of the magnitudes, and the corrections alone already cost at least 72. The corresponding two odd and two even labels form an affine plane. If the two even K are independent of z, take a radical direction v on which the odd slopes differ. The polar forms of the differences of the two odd H along v have sum C.

To see this, sum the four spectral slices over that plane. The coefficients on core monomials of degree at least three are divisible by eight, by choosing affine label coordinates and taking the double label difference. In detail the base term multiplied by four and both single differences multiplied by two are also divisible by eight. Modulo eight the two odd slices are rᵢ+4Hᵢ and the two even ones 4Kᵢ. Difference along v flips exactly one sign, whose doubled sign contributes C after division of the quadratic coefficients by four modulo two. All four differences are at most quadratic when their fourth parts use only the six coordinates of C. This proves the assertion.

## Volume D

Each zero-polar even K and the rank-two odd H have weight at least 32. Each large H has weight at least 48, leaving at most 35. In particular each large H has weight at most 94. If D uses a covector outside the six-space, projecting it away gives weight at least 64 on both large corrections. The extra 24 forces D to equal Γ(B), since otherwise the rank-four correction costs at least 24 as well. This is impossible for an outside covector. Thus D uses only the six coordinates.

If either zero-polar K depends on z, it has weight at least 64. Indeed a nonzero difference is at most quadratic on the eight-bit quotient and has weight at least 64 there. The two large corrections must then have weights below 64, so both ignore z by the same argument. They incur losses of at least six each by (1), exceeding the eleven units left. Thus both K ignore z. Each large difference on the eight-bit quotient has weight at most 94, so rank at most two by the quadratic weight formula. They cannot sum in polar to C of rank six.

## Zero D

The two large corrections with losses cost at least 132, and the rank-four correction costs at least 24. A nonzero zero-polar K would be cubic or lower and cost at least 48. Hence both vanish. Let W,W′ be the two large odd differences along v as above. They are quadratic or lower on the eight-bit quotient and their polars sum to C. Each has weight at most its parent correction weight, which is at most 118 by the 179 budget. Thus a nonzero difference has rank two, four or six with weight 64,96 or 112 respectively.

If just one difference is nonzero, its polar is C. Choose a section of the eight-bit quotient and let H₀ be the parent on that section. Its fourth part is Γ(C). The parent weight is

    wt W + 2 wt(H₀(1+W)) ≥ 112 + 2·4 = 120,

since Γ(C)C is the product of three whole pairs and degree six has minimum weight four on eight bits.

Suppose both differences are nonzero, and use the same letters for their polars in exterior products. Whenever Γ(C)W is nonzero the parent costs at least wt W+8 in weight by the same product argument. Also, Γ(C)W=0 forces W to use only the six-space of C. In paired coordinates the terms with two outside factors are detected immediately, and those with one by injectivity of multiplication by Γ(C) on the six linear forms. If one difference has rank six, the other must have rank two by the weight budget. Then Γ(C)W on the rank-six side must be zero. Thus both forms use only the six-space. But Γ(C)W′ on the rank-two side must equal Γ(C)C. This says that the two independent factors of W′ pair to one under the inverse polar of C. In paired coordinates extending this pair, W=C+W′ has rank four, a contradiction.

If both differences have rank four, the sum of the two products with Γ(C) is nonzero. Both products cannot be nonzero, since then the two weights sum to at least 208. Thus both polars use only the six-space. Their unbalanced weights force both difference words to depend on the six coordinates alone. On each row where W is one, four of the eight H values are one. Taking m=W in (1) gives l≥48/12=4, because W has 24 core ones and

    σ hat(rW) = (8−σ hat(r(−1)^W))/2 ≤ 12

by the rank four of C+W. The same holds for W′. The weight cost is at least 3·200/4 and the two losses add eight, exceeding the 155 available.

Finally for ranks four and two the images are direct summands of the six-space of C by equality in rank subadditivity. On these disjoint blocks W,W′ are minimum-weight quadratics of their respective ranks. In computing (1) for each phase, adjust the affine term of its sign to take r=(−1)^(W+W′), which does not affect signed-transform maxima. Since both factor signs have positive Walsh coefficient at zero, σ hat(r(−1)^W) is nonnegative at every frequency, and likewise for W′. Thus the preceding upper bound of twelve improves to four. Equation (1) now gives losses at least 12 and 8 from the 24 and 16 occupied core rows of W and W′. The two large parent weights are at least 96 and 88. This costs at least 3·184/4+20=158, the last contradiction.
