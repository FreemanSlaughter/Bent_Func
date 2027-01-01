# Elliptic parity and phase ranks 8,6,2

Continue the [elliptic comparison](elliptic_one.md) in the twelve-variable problem. Let the three odd phase polars A,B,C have ranks eight, six and two. We first show that T on the even slice must vanish.

Use the polar S=A+B+C of T, t=wt T, the even correction K and odd corrections H_A,H_B,H_C. Their fourth parts are respectively D+Γ(S), D+Γ(A), D+Γ(B), D. Let k count K on T=0 only and hᵢ count Hᵢ. Let n₀ count the zeros of X=Y₀ including the origin and nᵢ the occurrences of Yᵢ=rᵢ for the quadratic sign rᵢ. Write σᵢ for the sign of hat(rᵢ) on its support Sᵢ. At each such frequency let δᵢ=2−sign(hat rᵢ) hat(Yᵢ)/256, and put Δᵢ=Σ δᵢ. By [the four-sign rule](elliptic.md), these are nonnegative and at intersections of two supports the two deficits sum to at least two. We require

    7t/16 + 3(k+h_A+h_B+h_C)/4 + n₀+n_A+n_B+n_C + L ≤ 368,
    L=Δ_A/2+Δ_B+4Δ_C.                                          (1)

We use the [rank-eight pair comparison](../degree11/cubicflat.md) for h_A,h_C. If both are positive, their sum is at least 224, and below 248 the only unordered possibilities are (64,160),(64,176),(112,128). In these three cases both words ignore the radical of A. If one vanishes, the other weighs at least 184 and below 216 it weighs 184 and ignores the radical. We also have h_B+h_C≥128, h_A+h_B≥112 from [the divided-square bounds](elliptic106.md). A nonzero ten-bit quartic weighs at least 64. At weight 64 its top is a volume and the next weight is 96. If h_B=0 then n_B≥16 by the [sixth coefficient](elliptic66.md). Similarly if h_A=0 then n_A≥40 by the [eight-bit zero count](../spectral/zero.md) on the four translates of a nonsingular eight-space.

Here is a useful projection involving A. Use a common character to put r_A entirely on its eight polar coordinates. On each four-point coset of its radical put

    G=(9−r_A Y_A)/4,    R=Σ_row G,    I=Σ_rows (R²−Σ_row G²).

Thus G takes values zero through four and is odd precisely on H_A. Write l=Δ_A/2. Then ΣR=256+8l by correlation. Also ΣG²=4ΣR−3h_A−4n_A. By inverting on S_A and applying Parseval on eight bits,

    16 Σ(R−1)² = 256 Σδ_A² ≤ 2048 l.

Indeed 4(R−1) is the sign-adjusted difference of the target row sum 32r_A and the actual row sum. The inequality uses 0≤δ_A≤4. Hence

    7l ≥ 48 − 3h_A/16 − n_A/4 + I/16.                         (2)

If H_A ignores the radical then I≥3h_A so l+n_A≥48/7.

## The two low-weight families

For a ten-bit quartic of weight strictly between 64 and 128, [Kasami–Tokura](../degree11/cubicfactor.md) gives the following fourth parts.

* A sum of two volumes on four-spaces meeting in dimension 2,1,0 at weights 96,112,120 respectively.
* A product J=pq∧R, with R of rank six or eight modulo the two independent factors, at weights 112 or 120 respectively.

At weight 96 the product description with rank four is already a sum of two volumes. The alternatives are distinguished by the number of independent factors and the essential dimension. In particular the weight below 128 is determined by the fourth part.

We record two bounds for the second family. First Γ(B)+J has no linear factor. Reducing modulo a proposed factor would equate Γ of a polar of rank six or four with the image of J. The latter is either zero or a pair times a form of rank at least four modulo that pair. This is impossible since the rank-six divided square has no linear factor and the rank-four one is a nonzero volume. Hence every word with top Γ(B)+J weighs at least 120.

Second a word with top Γ(A)+J weighs at least 128, or at least 152 if J uses a covector outside the image of A. For this, project to the eight polar coordinates of A by assigning linear forms in them to the other two coordinates. Each eight-bit bound counts on four parallel cosets. If a factor of J is outside that image we can kill it, giving 184. Otherwise take the pair pq as coordinates 12 and put A in either of the two forms below by symplectic basis extension. The [checker](check_elliptic862.py) runs through all 2¹⁵ projected alternating forms R′ on the six remaining coordinates. It applies the [Gram bound](../degree11/r10pairs.md) to Γ(A)+12∧R′.

| A | Least bound on ten bits | Choices giving less than 152 |
|---|---:|---|
| 13+24+56+78 | 160 | none |
| 12+34+56+78 | 128 | only R′=34+56+78 |

If J uses outside coordinates, the projected R′ varies. Indeed modulo the pair, an outside generator has nonzero contraction with R. If that contraction uses the other outside generator, choose the image of the latter so the contraction remains nonzero. Varying the first image then changes R′ by a nonzero pair. This proves the stronger bound.

## Positive t outside the minimum

For t≥384 the allowance after the origin and T charge is at most 199. With all three odd corrections positive the required weight is at least 224+64, impossible. At h_C=0 it is at least 184+128. At h_A=0 use h_C≥184 and n_A≥40 in addition to h_B≥112.

At h_B=0 we have h_A≥112, h_C≥128 and n_B≥16. Thus t=384 by the quadratic weight formula, k≤5 and n₀≤4. Here S has rank four. The ten inactive six-flats labelled by its polar coordinates have the same fourth part of K. It vanishes since otherwise each contributes at least four, and each cubic or lower restriction must vanish too by its minimum of eight. On a totally singular eight-flat for T through the origin, 1+X/8 modulo two now has degree at most five and is nonzero at the origin. This gives n₀≥8, impossible. Such a flat exists since T has the smaller weight at rank four and T(0)=0.

## The minimum t=256

Here S is the product of two coordinates whose span we denote by P. We have

    k+h_A+h_B+h_C ≤ 340.

When k<48, D restricts to zero on the direction annihilating P, by the quartic minimum on the three inactive eight-flats. More generally if this restriction is zero and k<64, then D has a linear factor in P unless D=0. Indeed on the four parallel flats the vector of cubic coefficients is affine in the labels. A nonzero vector on an inactive flat costs 32. If two of the three inactive values vanish, this affine vector depends on at most one linear form in P. Thus all terms with one label in D involve that form, and the terms with two labels are divisible by it too. At k<32 all three vectors vanish, D is divisible by S, and k=0 by the quadratic minimum. Whenever k=0, we have n₀≥16. A nonzero common fifth part of 1+X/8 on the inactive flats gives at least 3·8 zeros, and without it the origin flat alone gives at least 16.

At h_A=0 the cost 112+1+3(112+184)/4+40 exceeds 368. At h_C=0, D=0 so h_A≥184, h_B≥128 and k<32. Thus k=0, n₀≥16 and h_A<216. But (2) now requires at least 48/7 more units beyond 112+16+3(184+128)/4.

Suppose all three Hᵢ are nonzero. At k≥32 we must have h_B=64, k≤52, and h_A+h_C<248. Neither h_A nor h_C can be 64. Indeed h_C=64 would give h_B≥96 by the rank-six-plus-volume estimate in [the earlier proof](elliptic_one.md). At h_A=64, Γ(A)+Γ(B) would be a sum of two volumes. This contradicts the degree-two multiplication rank at least 14 on a nonsingular eight-space of A by [the rank comparison](elliptic106.md), since two volumes give rank at most twelve. Hence the pair is (112,128) in some order, so k≤36. Then D has a linear factor, giving h_A≥128 by restricting Γ(A) on the two corresponding hyperplanes. Thus h_C=112. The second low-weight family above would force h_B≥120. Hence D is a sum of two volumes, so h_A≥136 by observation 2 of [the one-large-rank proof](elliptic_one.md).

At k<32 we have k=0, n₀≥16. If h_B≥96 then h_A+h_C≤224, impossible by (2). Thus h_B=64 and Γ(B)+D is a volume on a four-space V. Recall D is divisible by S. Project modulo any nonzero x in P. The projected Γ(B) must be a volume or zero, hence x belongs to the polar image of B. There Γ(B) projects to a nonzero volume since B retains rank four. Thus P lies inside the image of B and is disjoint from V. Projecting modulo the whole P leaves a nonzero volume, so P is nonsingular in the inverse polar of B. But B+S then has rank four, inconsistent with A=B+S+C of rank eight.

## The exceptional case h_B=0 at t=256

Here D=Γ(B), n_B≥16, h_C≥128 and h_A≥112. If P misses the image of B then k≥96 by the rank-six bound on the inactive flats, impossible. Thus B′=B+S has rank at most six, hence exactly six, and C is on an independent pair giving A=B′+C. In particular P meets the image of B′. Write B′=12+34+56, C=78 in paired coordinates. We have k≥48, and k≥64 if D restricts to zero on the inactive direction since Γ(B) has no linear factor.

The following calculation uses the [multiplication ranks](check_elliptic862.py) for Γ(A)+Γ(B) on eight coordinates. If P lies in the image of B′ it is isotropic since B′+S has rank six, so take S=13. The Gram bound gives h_A≥144. If P includes a covector outside the image of A, choose an eight-dimensional direction on which the eight coordinates of A are independent and S projects to 13. This gives the same bound. Both exceed the available h_A≤142.

Otherwise P meets the image of B′ in one line and is contained in that of A. Take S equal to 1 times 7+v where v is in the first six coordinates, determined modulo 1. The stabilizer of 1 in the symplectic group takes v to 0, 2 or 3 modulo 1 according as it is zero modulo 1, paired with 1, or independent and perpendicular. The latter two options give h_A≥160 or 144. Thus S=17.

In this last case k≤78, h_A≤142 and h_C≤158. Use z for the two remaining coordinates and ζᵢ for the odd phase slopes on z. For a direction d in z the differences of K and the Hᵢ have degree at most two. Their polars sum to

    (ζ_A·d) A + (ζ_B·d) B + (ζ_C·d) C.

This is the [cubic carry relation](elliptic_one.md), allowing T in the carry since the signed sum of the four binary phases is affine modulo two and T is independent of z. More explicitly, the sum of the four spectral slices is of degree at most two modulo eight, and modulo eight equals 3+2(T−q_A−q_B−q_C)+4(K+H_A+H_B+H_C). In the quadratic part of a z difference of the carry the signs before the phases do not matter.

On the inactive direction annihilating P, the difference of K has zero polar. Otherwise each of the three inactive sections would cost at least 32 disagreements on a seven-bit quotient. H_C ignores z by the weight-below-160 comparison of [the restriction tools](elliptic844.md), since Γ(B) has no linear factor. The difference of H_A has rank at most two since rank four or more costs at least 192 on a nine-bit quotient. But on restricting the displayed sum to the inactive direction, both A and B give 34+56, and C vanishes. Hence ζ_A=ζ_B. The B support lies inside the A support, costing L≥64. This exceeds the remaining 368−112−1−16−3(112+128+48)/4=23.

This completes the exclusion for every positive t. For t=0, continue with [nonzero D on the eight polar coordinates](elliptic862zero.md), [D using extra coordinates](elliptic862out.md) and [D=0](elliptic862last.md). Together these arguments exclude the full triple (8,6,2).
