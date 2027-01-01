# A common bound on the lightest hyperplane at 680, 688 and 696

Let T be an eleven-bit word of degree at most three, of weight w. Write m for the least weight on an affine hyperplane. The bounds below concern the residue itself and require no assumption on its phase.

| w | Necessary bound | Classes with m ≥ 288 |
|---:|---:|---|
|680|m ≤ 256|None|
|688|m ≤ 288|Only m = 288 is left by these tests|
|696|m ≤ 288|Exactly one, with m = 288|

The single class at 696 is represented on three label bits and four pairs by

    T = r₁a₁b₁ + r₂a₂b₂ + r₃a₃b₃ + (r₁+r₂+r₃)a₄b₄.

Equivalence here allows affine input changes. The result classifies this range before applying any conditions on the odd phase.

## Initial cuts

Let U be a lightest ten-bit section of T and W the opposite one. Take V to be a lightest nine-bit section of U, of weight r, and let t be the least eight-bit section weight in V. All Walsh coefficients below are unnormalized transforms of signs. For a word of weight s and minimum section weight h the largest absolute coefficient away from zero is 2s−4h. At a nonzero frequency of the section space, the absolute coefficients of the two sections sum to at most this bound since both their sum and their difference occur.

Use the [weight and variance cuts](nine648.md) at each indicated weight. Apply the fourth moment bound with **every** gap between consecutive nonzero magnitudes of quadratic derivative sums, also at V. The [checker](check_high680.py) gives the complete list for m ≥ 288.

| w | (m,r) with r < 128 | (m,r,t) with r ≥ 128 |
|---|---|---|
|680|(288,96), (296,112)|(312,136,56), (320,140,56), (320,144,56)|
|688|All in the preceding row and (288,112), (304,112)|All in the preceding row and (320,136,56)|
|696|All in the preceding row and (296,96)|All in the preceding row and (328,144,56), (328,152,64)|

In particular the gap (128,256) at dimension eleven eliminates m = 328 for w = 680. The same cuts also exclude 256 < m < 288 at w = 680. In this table the sections of weight 96 have an affine factor. Those of weight 112, and the eight-bit sections of weight 56, are of disjoint-triples type.

Put A = δ(x)+δ(y) where δ indicates the zero triple. By the [section-sum formula](nine648.md), a quadratic or lower correction to A with j extra bits has sign sum 2^(j−k)s. Here 2k is the pure polar rank on the extra bits and s is a corrected sum on a six-bit affine flat of codimension ℓ ≤ j−2k. With a nonzero sum the word has at least j−2k−ℓ periods in those bits, meaning that many independent directions of translation invariance. On the full six-space the possible s have absolute values 4, 12, 20, 28 and 36.

**Period test.** If one section has a period, differentiation in that direction on the other section gives an affine function, since the sections differ by a quadratic or lower word. A nonconstant derivative repeats the absolute sign sum at a nonzero frequency by translating the sum. A constant derivative one forces zero sum. Thus a sum strictly above the joint nonconstant bound forces the same period. For w = 680 or 696 the whole word has no period, since every ten-bit cubic weight is divisible by eight.

## Excluding all rows with r ≥ 128

For t = 56 the opposite eight-bit sum is 368−2r. At r = 136, 140 or 144 this is 96, 88 or 80 respectively, above the peak 2r−224 of V. Both free directions of the first section must be periods of the opposite section. Divide by four. Neither 24 nor 22 is a full six-bit sum, leaving only r = 144.

For r = 144 the nine-bit opposite section in U has sum 160 at m = 320 and 144 at m = 328. Both sums exceed the respective peaks 64 and 80 of U, forcing the same two periods. The latter sum cannot occur since 144/4 is not a multiple of eight, as required on seven bits.

At m = 320 reduce both nine-bit sections to seven bits. They have sums 56 and 40, with joint nonconstant bound 16. The nonzero frequencies of the first have magnitudes 0, 8, 16. Above each of the 63 nonzero six-bit frequencies, the sum of its two coefficients is twice a coefficient of A, hence 8 modulo 16. Exactly one of the two has magnitude 8. The remaining label frequency has magnitude 36−20 = 16. Parseval then gives multiplicities 28, 63, 36 respectively. Parseval for the second section would require

    128²−40² ≤ 28·16² + 63·8²,

which is false. This removes the need to enumerate any quadratic completion at this cut.

Finally at (r,t) = (152,64) the peak of V is 48. Thus the lightest seven-bit section inside the eight-bit word of weight 64 weighs at least 20 and strictly less than 32. By [Kasami–Tokura](cubicfactor.md) it has an affine factor and weighs 24 or 28, or is of disjoint-triples type and weighs 28. The factor case forces 64 ≥ 3·24 by the zero-flat argument. The latter has a coefficient of magnitude 24 exceeding the eight-bit peak 128−4·28 = 16. This completes the fourth cut.

## The 112 rows at weights 680 and 696

At m = 296 or 304 the opposite nine-bit sum in U is 144 or 128. With j = 3 the triples sum table leaves (k,ℓ,s) = (1,0,36) or, at sum 128, (0,1,16) and (0,2,16). In every case U has a period. The W sum 1024−2(w−m) exceeds 2w−4m at both weights. Thus T would have a period.

At m = 288 and w = 696 the opposite sum in U is 160, above its peak 128. The three periods of A persist in U. In W they must all be used. Regard U as a seven-bit word plus these three extra bits. Its cubic part has no linear factor since restricting to the first six bits gives the top of A, which has no linear factor. Indeed multiplying this sum of two disjoint triples by any nonzero linear form gives a nonzero four-form in the exterior algebra.

Now W has sum 208. Apply the same completion of pairs and summation on three extra bits, this time over a seven-bit core. Full use means 2k+ℓ = 3. For k = 0 the sum is at most 8·16. For k = 1 it is at most 4·48 since the restriction to every six-flat still has degree three, and both levels there have at least eight points. Neither reaches 208.

## A rank-four pencil and its unique extension at 696

For r = 96 a zero eight-flat splits U into four labels. The other three sections are quadratic or lower of weights at least 96. At m = 296 these weights would be 96,96,104, impossible for quadratics on eight bits. At m = 288 their sign sums are all 64. Thus the three nonconstant label frequencies of U have coefficient 192.

The four corresponding sections of W are quadratic or lower as well. Let S = 1024−2(w−288) and E = 2w−4·288−192. The four sign sums lie in [(S−3E)/4,(S+3E)/4] by inverting the label transform. At 680 this gives [48,72], forcing all four to be 64, contrary to S = 240. At 696 this gives [16,88]. The only four quadratic sums adding to 208 are 16,64,64,64.

Relabel by a shear so the sum 16 is opposite the zero section of U. Let B be its nonsingular alternating polar form. The polars at the three other labels of U are P, Q and P+Q of rank four. Those of W are B+P, B+Q and B+P+Q, also of rank four, by degree at most three. Regard B and the P's as maps to the dual space. Then F = B⁻¹P is self-adjoint for B and idempotent since both its zero and one eigenspaces have dimension four. The same holds for G = B⁻¹Q and F+G. Expanding (F+G)² = F+G shows FG = GF. The four simultaneous eigenspaces are mutually orthogonal for B. Their dimensions are each two, by the ranks of F, G and F+G and the total dimension. Choose a symplectic pair in each.

With labels u,v inside U and a third label z selecting W, the four pair coefficients are z, z+u, z+v and z+u+v. For each pair its linear coefficients vanish whenever its pair coefficient L vanishes, since all label sums are nonzero. Each such linear coefficient is a polynomial in the labels of degree at most two, hence equals L times an affine function. Translate the pair variables by affine functions of the labels to remove these terms. The remaining constants are all zero by positivity of the sums. Taking the first three independent coefficients as coordinates gives the stated representative. Its weight is 696 and its maximum nonconstant magnitude is 240, verifying m = 288.

## Two additional checks at 688

Only the following two cases need the [additional checker](extra_high680.py).

**m = 296.** The opposite sum 144 in U forces a single split pair and the six-bit sum 36. The six-bit word is a translate of A by the [weight-664 comparison](nine664.md). Remove this translation by a shear. The shared unused bit persists in W as its sum 240 exceeds 192. On the resulting nine bits U = A+u p q, W has sum 120 and the joint bound is 96. The u coefficient of U is 72. Exactly one u section of W contains pq. Call the paired and unpaired sums y and z. Then y+z = 120 and |y−z| ≤ 24. The unpaired sum is a multiple of 16 by summation over p,q and cubic divisibility on at least four bits.

The paired word is D+(p+f)(q+g) with f,g linear on x,y after constant translations, and D differing from A by a quadratic or lower word. Translations on W independent of U are allowed by a shear. Use them on x,y to remove internal quadratic pairs in D and then on p,q to remove constants in f,g. Independent basis changes on x,y diagonalize the cross matrix without changing A. Trying its four ranks and all affine terms gives only (y,z) = (72,48) and (56,64). Enumerate all ordered pairs f,g and obtain the unpaired word by adding pq and an affine word to the paired one. Testing the joint bound excludes every choice.

**m = 304.** The four nine-bit sums are 288,128,128,128. Indeed the u coefficient of U reaches the full allowance 160, so W has equal sums 128 on its two sections. Every other label paired with the first has joint allowance 160. On each of the last three labels the extra-bit coupling has rank one or two and no pure pair. Every nonzero form in its image repeats magnitude 128. It must mix x and y since A has magnitude 96 at a nonzero frequency supported on only one triple. Rank two would give sum 16 on a four-flat, requiring the cubic part to vanish there. This is impossible since both projections of the coupling plane have rank two. Choose bases to make the two constraints x₁+y₁ and x₂+y₂ fixed. The cubic on the flat contains x₁x₂(x₃+y₃).

The three coupling lines are distinct since two repeated magnitudes would violate Parseval on the labels, as 2·128² > 160². Their rank-one coupling matrices sum to zero by degree at most three. Thus they use the same extra coordinate and their three mixed forms sum to zero. Independent basis changes put the forms at x₁+y₁, x₂+y₂ and their sum. Remove the two unused bits. The joint bound becomes 40 and the last three sums become 32. Translations in the triples linear in the two labels remove all internal quadratic pairs, since these pairs sum to zero across the three words. The three remaining cross matrices also sum to zero. For each coupling try all 512 matrices and the affine completions of sum 32. The pair test with A leaves 640 completions per coupling. Of the 516096 triples with zero matrix sum none meets the full transform bound.

## Verification

Run `python3 check_high680.py` for the common cuts, label sums and representative, and `python3 extra_high680.py` for the two additional checks at 688. Both use the tables in [check_nine648.py](check_nine648.py) and require NumPy 2 with assertions enabled.
