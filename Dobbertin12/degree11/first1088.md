# The profile 41.24.96, 31.28.100, 13.52.76 at weight 1088

Use the [two-label notation and costs](leaf8.md), with projections P,R in the order displayed. This row is impossible. The key extra fact is that a frequency deciding one section's support is independent of the spectrum on the other section.

## Two sections

The two words K=T+P and H=T+R have rank two and weight 64. They have disjoint supports since their sum has weight 128. Their factor planes intersect in a line since their sum has rank two. We can therefore write K=ab, H=(1+a)c with independent affine coordinates a,b,c. For the inverse symplectic pairing of the polar of T the a,b plane is isotropic and a,c is symplectic by the displayed ranks. Replace b by b+a+1 if needed to make it orthogonal to c. Complete to paired coordinates so the polar of T is ac+bd+Q, with Q a sum of two pairs on the last four coordinates.

The common zeros of K,H comprise two six-flats, the first given by a=c=0 and the second by a=1,b=0. On them T has ranks six and four. On the second flat, T is independent of c and has linear coefficient one in d. Indeed on a=b=1 its weight is 40, forcing both free coefficients there to vanish. Thus the second flat has 32 active points. The first has 28 since the total on the two flats is 136−40−36=60. These are precisely the active points with label 11. The 68 inactive points on the flats have zero label.

Let e₁,e₂ count the ones of A on the two inactive sets. Their parities are odd and even respectively, from the volume coefficient of (1+T)A given by the divided cube of the restricted polar. Let b₀,c₀ be the absolute unnormalized Walsh sums of the two active indicators signed by A, evaluated at the same uniformly random frequency. They have second moments 28,32 and residues 2,0 modulo four by the corresponding parities on the active sets, unchanged by affine modulation. Averaging over the frequency of a gives the mean absolute transform m of the signed 60-point group as the expectation of max(b₀,c₀).

The [paired J estimate](pairj1088.md) gives j≥80. The inactive nonzero labels cost 52/2=26. By the [frequency estimate](const960.md),

    28(80+26+e₁+e₂) + 18·60 − 128m ≤ 3264,
    28(e₁+e₂) + 128(7.5−m) ≤ 176.

The magnitudes on the full group have residue two modulo four. The chord through six and ten gives m≤7.5, so e₁+e₂≤5.

## Spectrum bounds

With e₁=1 the distribution of b₀ is 2,14 with probabilities 7/8,1/8 as in [the six-bit calculation](check_sixsign8.py). Thus E b₀=3.5. The inequalities max(2,c₀)≤8/3+c₀²/12 and max(14,c₀)≤14+c₀²/12 imply m≤6.75, excluding e₂≥2.

When e₂=0 write T=t+Q on the second flat with t=d up to an affine change independent of c. Write A=B(y)+tU(y) there, with y comprising c and the four Q coordinates. Its top is the four-bit volume, so U has degree at most two. Vanishing at t=Q gives B=QU. Consequently Q times the polar of U gives that volume. The polar of U has no term involving c since wedging Q with a linear form in the last four bits is injective. Also U and U+Q have equal nonzero rank by expanding their four-bit Pfaffians. Thus the transform magnitudes on the active graph come from two quadratic signs of the same rank, with exponents U and U+Q.

* In rank two, c₀ is 16 on one eighth of the frequencies and zero otherwise. Since b₀≥2, m≤E b₀+14/8. This is at most 5.25 for e₁=1 and at most 6.75 in general, using E b₀≤5 from the chord through two and six.
* In rank four, c₀ is 8 or zero according to the frequency of c alone, since both signs have the same linear coefficient of c. The two outcomes are equally likely and independent of b₀ as the first flat has c=0. Therefore m is the mean of (b₀+max(b₀,8))/2, equal to 49/8 when e₁=1. In general this expression is at most 5+(b₀²−4)/16 on the allowed magnitudes, giving m≤6.5.

All these bounds violate the displayed necessary inequality.

## The remaining error counts 3 and 2

The [integer checker](check_first1088.py) finds two possible histograms for b₀ and four for c₀. Sorting the former increasingly and the latter decreasingly gives an upper bound on the sum of the maxima by the elementary interchange inequality. Both six-bit transforms are repeated the same number of times over the eight-bit frequencies. The largest sum over 64 entries is 448, hence m≤7. Together with five errors this gives 140+64>176.

For reproducibility the first section uses the normal form of a rank-six quadratic of weight 28. On its 36 zeros the cubic-or-lower evaluation has rank 35 by binary elimination. Its kernel consists exactly of the seven-dimensional space of the quadratic times affine words, giving only affine modulations on the active set. The script obtains a representative for each singleton by elimination and xors triples to cover all 7140 choices with three errors.

On the second section the two errors have indicator B+QU in five bits. Their xor is determined by its quartic part, by taking first moments. For each of 1024 polars of U the checker computes this xor, omits zero and sets one error at the origin by translation. Translating y and adjusting t to preserve t+Q is affine and keeps the polar of U fixed. Affine terms in U only modulate the active transform. The active exponent is the error indicator plus U, with an additional Q in the other t frequency. This proves coverage of the histogram test.
