# Eliminating classes 3, 4 and 5 in rank two

Use the notation of [the nine-cell classification](cubic9.md) and [the low-dimensional test](lowdim.md). The following argument excludes three further classes, including the sum of two disjoint triple products. The checker uses [check_small.py](check_small.py), [check_small.cpp](check_small.cpp) and the two low-dimensional check files. Compile both C++ programs with GCC, standard C++17 and optimization enabled, then run `python3 check_small.py path/to/check_lowdim path/to/check_small` with NumPy and assertions enabled.

## Types and charges

For each nine-cell write its exponent as the fixed cubic A plus a quadratic correction q and an affine part. The three classes use respectively the triple masks (19,38,41), (19,44), (35,76,81), after removing gaps among the coordinates. Denote the supporting coordinates by v and the others by u.

Refine the type (g,r) of [lowdim.md](lowdim.md) by adding κ, the minimum half-rank of q modulo contractions of A. This is invariant under the cell reductions there. In particular the shears changing u by linear forms of v fix A and its contractions. The new invariant is subadditive on the quotient, so for each index difference the pair intervals

    [ |κ−κ′|, κ+κ′ ]

must have a common point, as for mixed ranks in the earlier test. We also keep the earlier tests.

On the three active F cells write p for the weight of P=(X−2(−1)^F)/8 modulo two. If an individual profile in the earlier test gives bounds p≥p₀ and E≥e, we may use

    E ≥ max(e+192(p−p₀), 224p).

Indeed the slopes of all the bounds before rounding are at least 192. Both p and p₀ are even, the former by degree and the latter checked directly, so the rounding to multiples of 128 is respected.

In class 3 the degree-six part of P vanishes. Thus below 28 its weight can only be 0,16,24 by the Kasami–Tokura theorem cited in [zero.md](../spectral/zero.md). We also use E≥6144 in this class. Only one profile needs the improvement, and only when p=0. Its sign f on six bits is bent since its peak on nine bits is 64 and it depends on six bits up to affine terms. Now (X−2f)/16 is 0 or ±1. On each parallel six-flat in v its integer coefficient of order six is odd, since the corresponding coefficient of X is divisible by 32 and that of f is a signed Walsh coefficient ±8. Each flat therefore has a point where X=2f. These eight points give at least 8·256 beyond 4∑(18−fX). The latter is at least 4096 by the Fourier absolute sum estimate for this sign.

## Vanishing flats within the odd cells

Put R=(Z−r)/8 modulo two where J=0, extended by (Z−r−4J)/8 modulo two elsewhere. Here the r in the spectral formula is the sign of T. For each odd cell j write bⱼ for the number of R ones where J vanishes. The available cost is

    112(w+h)+∑ Eᵢ+192∑ bⱼ ≤ 106240.

For one such cell let H be an affine seven-flat on which J vanishes. On each of its four parallel flats in an active cell the exponent F is quadratic. Indeed the cubic part vanishes on the direction. Write k for the half-rank on each flat and let C be the sum of the four bounds 8 max(0,k−1).

As in [the earlier averaging argument](split6.md), translate the odd cell internally to align H with a given parallel flat. On that flat P plus the translated R has degree at most four, with quartic part the divided square of the restricted quadratic. This follows since fourth-order coefficients in X and Z divided by eight agree modulo two, independently of the cell, while orders at least five vanish. The quartic weight lower bounds for half-ranks 0,1,2,3 on seven bits are 0,0,8,16. Averaging over aligning translations and summing the four inequalities gives, with B the number of R ones on H,

    p + (512−2p) B/128 ≥ C.

If C>p we therefore have B≥ceil(64(C−p)/(256−p)). Moreover B≥8 in this case since R on H has degree at most four. The checker uses the largest individual lower bound, and also sums the bounds and divides by the maximum multiplicity with which the flats cover a point.

The flats used are all the vanishing codimension-two flats in v extended by all of u. For the indicated weights all cells of interest have zero pure and mixed u parts and are independent of u. Translation reduces their quadratic corrections modulo contractions, and all affine corrections of the indicated weights are included.

| Class | J weight | Representatives | Flats per representative | Maximum multiplicity |
|---:|---:|---:|---:|---:|
| 3 | 128 | 7 | 22 | 9 |
| 4 | 112 | 1 | 49 | 16 |
| 4 | 144 | 49 | 13 | 7 |
| 5 | 128 | 1 | 13 | 7 |
| 5 | 144 | 8 | 7 | 4 |

In class 4 the 49 cases are equivalent. They have a rank-one cross matrix on the two triples, with one minimizing affine correction per matrix. Independent linear maps on the triples act transitively and change the original cubic only by contractions and affine terms. They preserve κ and transport the weight-112 representative to a translate. Thus when several cells of weight 144 occur one can normalize the one with smallest bⱼ and apply its bound to all of them.

For each active cell and possible p, take the weakest bound for bⱼ over the appropriate representatives. Add one third of the resulting charges to that active energy. Summing over the three active cells is valid since each charge is bounded by the actual one. We can stop increasing p at 64 when all the flat charges vanish. The program minimizes over the profiles in each type. In particular three times the bound for bⱼ is stored, so that capping a charge by the cost 112Δ of extra J weight amounts to capping this stored number at 7Δ/4.

Class 3 enumerates the number of actual weight-128 cells, charging at least 160 on the others. Class 5 enumerates the number of actual weight-144 cells among the types with minimum 144, charging at least 160 for each remaining cell of those types. The class-5 weight-128 type has next possible weight 192, so cap the flat charge there by the cost of 64 extra points. In class 4 use the analogous caps with increments 96 and 32 at weights 112 and 144. When all four class-4 types have minimum 112, w≥512 forces at least one increment of 96. Omit the corresponding flat charge.

## Remaining comparisons

The finite type tests leave only g=0 throughout. Each string below lists mixed ranks, putting the zero F cell first and sorting the other three F ranks. The tests in the three verify functions check the additional numerical conditions used in the following arguments.

**Class 3.** The only possible mixed ranks are

| J | F |
|---|---|
| 0000 | 0000, 1111, 2222 |
| 0011 | 0011 |
| 1111 | 0000, 0022, 0222 |

The slack never exceeds 4608. Every rank-zero active F cell has κ=2 and must be the unique six-bit bent correction modulo contractions. Its charged bound is at most 9984, while every other rank-zero correction costs at least 15360 before flat charges. If all active ranks are zero, the zero-cell correction must be the same by the zero sum of the four corrections. Its minimum weight 224 exceeds the available allowance.

For J ranks 0000 and positive F ranks, all four J cells have weight 128. Among the seven corrections of that weight no four distinct ones sum to zero. A repeated pair forces one active F correction to equal the zero-cell correction modulo contractions. The mixed matrices of F are identical, so a common normalization is possible. For each profile the checker charges its minimum weight on the zero cell, its own charged bound on the repeated active cell and the two least charged bounds at that mixed rank. Every sum is too large.

For J ranks 1111, F ranks 0222 would require all pair differences among the four mixed matrices to have rank two. Write each as a product of two nonzero vectors. The four factors on either side would all be distinct, hence span at least three dimensions. Their two spans of coefficient rows in the four-position space must be orthogonal by the zero sum of the matrices, which is impossible.

In the two remaining rows with both mixed ranks zero and positive among F, slack is at most 1152. The zero F cell has weight 128 and the rank-one J cells must attain minimum 160 in their quadratic classes. Their next class minimum is at least 176. Take the index of the rank-zero active cell. At this difference two rank-one J cells have identical mixed matrices, because the corresponding F difference has zero mixed part. Reduce both J corrections further modulo W∧V* as in [lowdim.md](lowdim.md). Their difference would equal the projection of a weight-128 correction plus the unique bent correction. For each W the checker compares all such pairs and finds none.

**Class 4.** The only J ranks are 1111, with κ=1 in every cell. The zero F cell has κ=1, and every active F cell has κ=3. Thus every pair difference of J must have κ≥2. Each J correction is a decomposable two-form modulo contractions. Its mixed rank is one and its pure u form zero, so one can write the two-form as v′∧(u′+v″) with the indicated nonzero v′ and u′ on the two coordinate blocks. Equal v′ factors would give κ≤1 for their difference. Therefore all four v′ are distinct and span at least three dimensions. Orthogonality as above forces all u′ equal. The mixed differences then have rank at most one. This is impossible since F either has ranks 0222 or has zero-cell rank one and some active rank three.

**Class 5.** For J ranks 0111 or 1111 the slack is at most 1024. Each rank-one J correction has class minimum 160, since the next class minimum costs at least 16 more points. Only two W occur, generated by 1 or 64 in the binary mask convention. Every such J cell has κ=1, as does the zero F cell. Two J cells share their v′ factor, contradicting κ=3 for every active F cell.

In the other nonconstant possibility all four J cells have weight 144. Every active κ exceeds the zero F value and at least one exceeds it by two. Thus all four J corrections are distinct modulo contractions. Among the eight weight-144 classes each zero-sum quadruple of distinct classes has all pair differences of κ at most one, again impossible.

## The last six profiles of class 5

All remaining J corrections are zero modulo contractions. Thus the four F corrections agree modulo contractions and can be put in the same normal form. Comparing h and three copies of the charged energy on each possible profile leaves exactly six profiles. Each has minimum weight 224, bound p≥28 and E≥6656. This leaves at most 3840 for all extra costs. In particular all four J cells have weight 128 and ∑bⱼ≤20. Choose one with bⱼ<8. Twelve of its thirteen flats have C=32 for these profiles, giving p≥32 on all three active cells. Thus E≥7424 on each, leaving ∑bⱼ≤8. Since (1+J)R has degree at most nine by direct multiplication, a sharper reason for positive bⱼ to be at least four is needed here.

On each cell the degree-six part of R is the divided square of A, independent of the quadratic correction. For the weight-128 representative the linear calculation below also gives a polynomial R₀ with the same terms of degrees at least five and supported on J. Consequently (1+J)R=(1+J)(R+R₀) has degree at most seven, so each positive bⱼ is at least four. In particular some odd cell has bⱼ=0.

Normalize that J by internal translation. Such translations may be performed independently on the active cells since they leave the fourth-order coefficients of X and Z divided by eight unchanged modulo two. For a Boolean exponent f let L(f) be the sum of all products of unordered pairs of distinct monomials of f whose union has size at least four. On an active cell the terms of P of degrees at least four are L(F)+D, and on the chosen odd cell the corresponding terms of R are L(J)+D, where D is the same homogeneous quartic, by integer expansion.

The checker solves the linear system for R to vanish off J with only terms of degree at most four adjustable beyond L(J). It is consistent, giving the R₀ used above. The possible D lie in

    monomial(51) + { A∧ℓ : ℓ linear }.

Here the wedge denotes the degree-four part of the product. Independent affine terms of F only change L(F) by a member of this same linear space.

For each of the six profiles and all 512 choices of ℓ, the terms of P of orders at least four determine every moment through order five on the p points of its support, by the complementary-coefficient formula in [cubic9.md](cubic9.md). Form the matrix B pairing all monomials of degree at most two with all those of degree at most three. Let G be the square submatrix pairing degree at most two with itself. If U is the span of evaluations of degree at most two, then dim U ≥ rank B and its radical has dimension dim U − rank G. Hence

    p ≥ 2 rank B − rank G.

Every comparison gives at least 64. This contradicts the energy budget and finishes the exclusion.
