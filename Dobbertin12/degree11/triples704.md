# Disjoint triples at weight 704

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Exactly **65 affine classes** of eleven-bit cubic words of weight 704 have a minimum ten-dimensional affine section of weight 224 of disjoint-triples type. Their essential dimensions and counts are

| Dimension | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|
| Classes | 7 | 12 | 17 | 16 | 13 |

None has a zero nine-flat. This is a classification before imposing the [odd-phase conditions](phase_tri704.md). A section of weight 224 can also be of [factor type](nine648.md). That case is outside this classification.

## Enumeration

Use the [coordinates at 688](triples688.md), two triples x,y followed by u and four bits z. Write δ for the indicator of a zero triple and A=δ(x)+δ(y). Take the designated section at u=0. The other section differs by a word of degree at most two. With ℓ independent linear forms dᵢ on the triples and 2k+ℓ≤4 the normal form is

    T = A + u[Q(x,y) + Σ zᵢ dᵢ(x,y) + Σ z_(ℓ+2j−1) z_(ℓ+2j)].

Here Q has degree at most two. Indeed one can separate the k nonsingular pairs of the polar on the z variables. Translating the paired variables by affine functions eliminates their mixed terms and leaves the first section unchanged. Reduce the remaining affine couplings by basis changes on the other z bits. The sign sum at u=1 is 1024−2(704−224)=64, so the affine couplings have a common zero. A translation of x,y by multiples of u makes them linear. Summing over z yields

    Σ_(d₁=⋯=dℓ=0) (−1)^(A+Q) = 4 · 2^k.

The slope space is determined up to separate changes of triple bases and exchange by its dimension ℓ and the unordered dimensions of its two projections. To see this, take bases of its intersections with the coordinate triples, then pair the remaining independent projections. Use the [twelve lists through dimension three](triples672.md). In dimension four the additional lists, in masks on x followed by y, are (1,2,4,8), (1,2,8,16), (1,2,8,20) and (1,8,18,36).

For positive ℓ try all quadratic and lower terms on the common kernel, with the constant determined by the sign. Two extensions differ by a sum of products of the dᵢ with affine forms, removable by translating the zᵢ. The [kernel moves at 640](check_triples640.py) preserve affine equivalence. The checker reduces 44,948 completions to 64 representatives using these moves. When ℓ=0, translate the two triples on the second section to clear all internal pairs in Q. The three contractions of each triple span its three internal pairs. Make the cross matrix diagonal by separate basis changes. Only k=0 works, since the sign sums for each cross rank avoid magnitudes 8 and 16. Grouping the admissible linear parts by the symmetries of the diagonal cross term reduces 186 completions to nine representatives.

## Exact checks

Keep only words whose largest nonconstant Walsh magnitude is 512, since the minimum section weight is 704/2 minus one fourth of that maximum. The designated section already gives magnitude 512. This leaves 71 candidates.

The signed Walsh support spans the dual of the reported essential space. A linear identification there extends to the full space, and affine equivalence of the words is precisely linear equivalence of their spectra up to multiplication by a character. The [equivalence test](equiv672.cpp) with the constant coefficient changed to 640 exhausts images of a basis chosen from nonzero Walsh coefficients. As each basis vector is added, its sign determines the character value. All coefficients on the extended span must agree. The preliminary colors are invariant under linear changes because absolute coefficients transform by permutation and a Walsh transform exchanges a linear action with its inverse transpose. Color collisions merely retain extra comparisons. The test leaves the [65 representatives](triples704_models.txt), numbered from zero, each line giving the essential dimension and the ANF monomial masks.

A zero nine-flat would require a signed sum of coefficients at three distinct frequencies v,w,v+w to be 2048−640=1408. Each magnitude must therefore be at least 384. All three signed contributions must be positive and the three coefficient signs must multiply to +1. No such triple occurs.

Run `bash verify_tri704.sh classes` for the [classification and transfer check](check_triples704.py). The [transcript](triples704_checks.txt) assigns every representative to its phase comparison.
