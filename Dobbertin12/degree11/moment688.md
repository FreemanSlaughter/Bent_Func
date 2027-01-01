# Support moments and two unused coordinates

These necessary conditions in the [degree-nine reduction](../spectral/cubic.md) address the correction supports even when there is no convenient inactive eight-flat. The moment bounds depend only on the phase q. They apply at every weight with the same cubic part and phase. All ranks below are binary.

## Products up to degree six

On the support S of the odd correction C, write Vᵢ for the span of evaluations of monomials of degree at most i. Write G(i,j) for the matrix of their dot products in degrees at most i against degrees at most j. Then

    c = |S| ≥ rank G(3,3) + 2(1 + rank G(2,4) − rank G(2,3)).           (1)

The constant vector is nonzero by the [minimum exclusion](../spectral/minimum.md) and orthogonal to V₄ since C has degree at most six on eleven variables. Hence dim V₂ ≥ 1 + rank G(2,4). At least dim V₂ − rank G(2,3) dimensions of V₂ are in the radical of V₃. A subspace W of a nonsingular coordinate space has codimension at least its radical dimension. Thus the ambient dimension is at least the rank of the pairing on W plus twice its radical dimension. Take W=V₃.

Each matrix entry is the moment of C on a monomial with mask J, the union of the two indices. It equals the parity of the ANF terms of C whose union with J is the full mask. Only terms of degrees five and six enter. By the [integer expansion](b21_672.md), those terms are obtained by multiplying all unordered pairs of distinct ANF terms of q and retaining products whose union has at least five coordinates. This follows by expanding the sign as a product of factors 1−2M modulo eight. Terms of the integer Walsh half in degrees at least five vanish modulo eight. The result is independent of affine terms of q and affine-linear in its quadratic coefficients.

The [routine](moment688.cpp) tabulates this dependence in seven bytes. Its 220 rows of degrees two and three give G(3,3) after deletion of zero rows and columns. The initial 55 rows give G(2,3). The 330 rows for degree four, joined to 165 rows for degree three, give the transpose of G(2,4) after deleting irrelevant indices.

## Deleting a flat

For an affine nine-flat L, let Iᵢ be the polynomials of degree at most i vanishing on L. Denote by r the rank of the product matrix for I₃ against all degrees at most three, by s the rank for I₃ against I₃, by u the rank for I₂ against degrees at most four, and by t the rank for I₂ against degrees at most three. Then

    |S outside L| ≥ 2(r+u−t)−s.                                         (2)

All these products vanish on L. On the remaining points the span of evaluations of I₃ has dimension at least r+u−t, since the kernel of its pairing with all cubics contains a subspace from I₂ of dimension at least u−t. Its internal pairing has rank s. The same radical inequality proves (2).

If a,b are independent affine equations for L, the products of a and b separately with all monomials of degree at most i−1 span Iᵢ. Use coordinates starting with the two equations to see this. The [restricted checker](punct688.cpp) uses 134 rows for I₃, the first 24 for I₂. Redundancy does not affect the ranks.

## Energy outside the odd positions

Let D be the even-side defect, e=3c+4z₁ and v the signed time-domain word of weight 1024+D/2. Suppose the transform of r=(−1)^q is divisible by 32, with 512 entries odd after division. The odd positions form a nine-flat L by the [second digit calculation](nineup.md). Put V equal to the perpendicular of the direction of L and take any character χ indexed by a point of L. As in the [endpoint calculation](upper952.md), for g=hat r/32−2v one has

    Σ g²=7680−14D−4e,     hat g=8r(8−ρ),     ρ=rY₁.

At least 512 units of the first sum are on L. Multiplication of the transform by χ shifts L to a subspace. Averaging the shifted transform over translates of V projects onto that subspace's frequencies. Parseval therefore gives

    e ≤ 1792−7D/2−Σ_F VarSum_F(χr(8−ρ))/128,                           (3)

where F runs over the 512 translates of V and VarSum is the sum of squared deviations from the four-point mean. Indeed the squared norm off L is the variance sum times 64/2048.

On a fiber with χr constant the variance sum is at least 12 if C has odd parity, and at least zero otherwise. For a balanced χr the corresponding bounds are eight and four. To see this, use 8−ρ in {−1,3,7,11,15}, with C=1 for 3 and 11. When χr is balanced the two sign groups give distinct residues modulo four, so each of the four cross differences has magnitude at least two. Odd C parity forces a difference of magnitude at least four within one group. Divide the sum of the six squared differences by four. In the constant case odd parity forces three differences of magnitude at least four.

## Application to two periods

For the [census](class688.md) models treated in [the nine-coordinate check](verify_nine688.sh), write the variables as x on nine bits and two periods z,t of T. The third divided power of the cubic part equals the volume on the x coordinates, verified by counting disjoint triples. Thus the alternating second digit has rank two with image the (z,t)-plane. In particular the [general spectral bounds](../spectral/cubic.md) give e≤1792−7D/2 in either parity case, since in the even case p≥512. Also

    D even,    D ≥ 302+3b/4,     b≥4,     D≥306

by the [Gram bound](upper968.md). Apply (1) after the ordinary spectral, inactive incidence and pair tests. The [postprocessor](post_nine688.py) checks the independent coupling form

    q=q₀(x)+zλ(x)+tμ(x)

up to affine terms. It also checks that b≥60 would be impossible, by recomputing the cap at D=348 if necessary. At that D the universal cap is 574. The exact spectral cap is the sum of the largest 1198 magnitudes divided by 32, minus 128+4·348. It decreases for larger D.

The coefficient Q(x) of zt in B has degree at most two by the integer expansion and independence of T from both z and t. Its weight on the zeros of T is at most b. A weight-128 quadratic is a seven-flat indicator. The checker tests all these flats by three nonconstant Walsh coefficients of the nine-bit T and finds at least 60 inactive points on each. Every other nonzero word of degree at most two weighs at least 192. Its sum with T has the same nonzero third divided power and weighs at least 128 by [Kasami–Tokura](cubicfactor.md), since a cubic of lower weight has an affine factor or is the sum of disjoint triples. Hence its inactive weight is at least (192+128−172)/2=74. Thus Q=0.

By equality of fourth coefficients in the two halves and the sign expansion, the coefficient of zt in C is λμ plus an affine function. Its weight is at most c≤240, hence exactly 128. The odd fibers are therefore one level of (λ,μ). They contribute at least 128 to c. Apply (2) off this level and minimize over all four possibilities.

The phase transform is even in units of 16. Summing over z,t restricts x to a seven-flat and contributes a factor four, so cubic divisibility gives a multiple of 32. When p=512 the plane V in (3) is precisely the (z,t)-plane. Exactly 384 fibers have balanced χr and 128 fibers have odd C parity. Hence the variance sum is at least 4·384+4·128=2048. For p≥1024 the ordinary cap is even tighter. In either case

    e ≤ 1776−7D/2 ≤ 705.                                                (4)

Compare (2) with this and the earlier cap. In the last derivative test we require e>677, so D<314 and b<16.

### Final derivative test

The coefficient of each of z and t in B is cubic or lower. Since Q=0, every nonzero such slope on the zeros of T costs at least two inactive ones in its fiber. Multiplication by 1+T gives a nine-bit word of degree at most six and weight below eight, hence zero. The checker verifies that the space of cubics vanishing on the zeros of T has dimension one in each case needing this step. Thus these slopes are 0 or T.

Outside the odd level the fibers of C are affine. Let Fₕ be their slope in a nonzero direction h of the (z,t)-plane. On the three even levels it has the form

    Fₕ=(h₁λ+h₂μ+ε)q₀ + R,     deg R ≤ 2.

Indeed the integer sign expansion contributes (h₁λ+h₂μ)q₀ up to a quadratic. Its remaining cubic part is that of the corresponding B slope by equality of fourth coefficients. Absorb ε(T+q₀) into R. The weight of each Fₕ on the three levels is at most (c−128)/2≤53. The selector takes both values there. If R has nonzero quadratic part on the seven-dimensional direction, a level with selector zero costs at least 32. A level with selector one costs at least 16 since the common cubic part restricts nontrivially to that direction. Otherwise every triple in adapted coordinates would meet two prescribed variables, contradicting the nonzero third divided power. With three levels the cost would be at least 64. Thus R restricts to an affine function on every level.

Each Fₕ costs at least the minimum affine distance δ of q₀ on the four levels, computed by Walsh transforms. The three weights sum to at most c−128, since a nonconstant affine fiber contributes two on each side and a constant fiber contributes zero to the three weights. The final necessary inequality is 3(128+3δ)≤e.

The [replay](verify_nine688.sh) starts from the [phase cover](phasecore672.md) with the flags in the driver. It verifies projection invariance, uses the [pair bounds](high640.md), and checks exact integer moments. The faster screen first tests a few cuts, then all. With no free pair and zero couplings the transform has support at most 512, and Cauchy–Schwarz already gives e<240. With one coupling the two shifted nine-bit transforms are added and subtracted and doubled. With two couplings the four shifted transforms undergo a four-point Walsh transform. A split pair contributes four copies of twice each absolute value. Threshold sums are compared periodically to a full sorted histogram.
