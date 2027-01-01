# The seven-variable residue at weight 512

Consider [type I](types512.md). Write the variable names as z,u,x₁,x₂,y₁,y₂,e, followed by four unused bits. Use X=x₁x₂, Y=y₁y₂, so

    T=zX+uY+zue.

Use the [four-section notation](planes448.md) with a,b,c denoting weights, q=T plus a quadratic or lower word, and r=(−1)^q. Here d₀=224+3b/4+j/2+z₀ is even and d₁=3c/4+z₁. We have z₀≥1 and [c≥48](../spectral/minimum.md). The results below reduce the phase to one group of 54 forms, treated in the [uniform rank-six argument](class0.md).

## Thirteen choices of two labels

The central cut fixes z,u. On its inactive flat 00 let a count the ones of B. The other cuts fall into two groups.

* In the x group fix u and a nonzero n on x, or u and n+z. The two inactive flats for these cuts are the levels opposite the value on z=x₁=x₂=1 within u=0.
* In the y group fix z and a nonzero n on y, or z and n+u. Use the corresponding inactive flats within z=0.

Thus each has an inactive nine-flat with B weight m, and four parallel C sections of total weight c. Let βₓ count B on the inactive part of 10, βᵧ on the inactive part of 01. For each n of the x group let bₙ count B at 10 on the level of n opposite its active value. Then

    mₙ+mₙ₊z=a+2bₙ,      Σ bₙ=2βₓ,      b≥a+βₓ+βᵧ.

Indeed the two nine-flats split 00 between them, and take the same eight-flat at 10. The y version is identical. A nonzero bₙ is at least 16 by the quartic minimum.

The fourth parts of B at 00,10,01 are identical, say D, because the three restrictions of T are zero or single pairs. On any cut the fourth part of a C section is the fourth part on the inactive B flat plus Γ(P) for its phase polar P. At the central cut the four polars are P,P+X,P+Y,P+X+Y. On every other cut the pairwise polar differences have ranks two and four. For example for labels u,x₁ the two generators are Y+ze and zx₂. Adding the second to the first leaves rank four. All directions in each x or y plane are equivalent here by changing bases, up to a quadratic correction. The phases in the two different u levels therefore differ by rank four, and those at the same level by rank two.

## Computing the covering list

The [generator](check_typei512.cpp) uses the same elimination of quadratic terms as in [the earlier comparison](planes448.md). Split off k nonsingular pairs on the unused variables, then let ℓ be the dimension of the remaining coupling space in the seven displayed covectors. We require 2≤2k+ℓ≤4 by the [support bound](types512.md). Enumerate each coupling space by adjoining its least unused vector, increasing and minimal in its coset. On the seven coordinates work modulo the span of products of these coupling forms with linear forms and the seven contractions of the cubic. Those terms are removed by shears of the coupled bits and an independent translation of the odd half. Affine terms of q may be dropped by a common sign modulation.

Let S be the prefix sum of the decreasing absolute Walsh coefficients of r. For even d₀≥226 we require

    d₁ ≤ S(1024+d₀/2)/128 − 32 − d₀.

This is decreasing, as before. The bound at 226 must be at least 36. For each surviving form the generator computes the thirteen lists of half-ranks by averaging the sign transform over four frequencies with signs. A nonzero restricted coefficient has magnitude 512/2^i for half-rank i. The [integer checker](check_typei512.py) uses the above inequality to bound b for each even c and each clipped zero count min(z₁,80). The maximum c tested is 378. The checker verifies this suffices from the spectral bound, which is already negative at 598. The clipping only weakens the bound and preserves the four-section zero tests.

The first pass uses the [four-section table](planes448.md) on each cut. If the six lower bounds in each group sum to s,t respectively, then

    b ≥ a + (s−3a)₊/4 + (t−3a)₊/4 ≥ max(s,t)/4+min(s,t)/12.

We also bound b below by every individual table value. The following counts include equivalent records. A group in the table keeps the absolute spectrum and the sorted ranks within cuts and groups.

| Stage | Records | Groups |
|---|---:|---:|
| Cover | 231072 | |
| Spectrum bound | 170464 | 201 |
| First section tests | 11727 | 32 |
| Refined tests | 456 | 3 |

## Refinements

In the 32 groups each cut has at most one polar below rank six, and that one has rank four. Thus at most one C section is zero since Γ determines a rank-six or higher polar. If one vanishes, the others have weight at least 48 except possibly for two rank-six polars. For ranks six and four this follows from the [divided square plus volume estimate](../degree10/elliptic_one.md). When one rank is eight and the difference R has rank four, the fourth-part difference Γ(P)+Γ(P+R) has no linear factor. Indeed modulo such a factor one polar would still have rank at least six, forcing equality of the restricted polars and a rank drop of four in R. If R is a pair the difference is RP, with P still of rank at least four modulo the pair, so it is not a volume either.

When all ranks are eight, order the four C weights. With a zero, the next weight is at least 48 and the last two at least 60 on noncentral cuts, since each polar has two rank-four differences. At the center we require only the last weight to be at least 60, since there is only one rank-four difference per polar. Here every nonzero quartic of weight below 60 has a linear factor by Kasami–Tokura.

With all four weights positive the third must be at least 48. Otherwise among three minimum words there are two whose polars differ by a rank-four R. Thus G=Γ(R)+RP would be the sum of two volumes. Their spaces would have to be disjoint, since G has no linear factor. Contract by a vector in the radical of R. For the sum of disjoint volumes the result uses zero, three or six essential coordinates. But the result is R times a linear form. It uses five if that form is outside the four-space of R, which is impossible. Thus P maps the five-dimensional radical of R into that four-space, hence onto it by rank eight. All these contractions by radical vectors lie in the exterior cube of that four-space, and together span it. For two disjoint volumes each such contraction must come from just one of the volumes since it uses at most four coordinates. By linearity they all come from the same volume, whose space is therefore the four-space of R. But then every such contraction of that volume vanishes, a contradiction.

For four rank-eight polars it suffices to try inactive weights up to 124, since 124 permits every individual C weight in the pair test, including zero. The checker reapplies the table with these bounds, and for each possible central weight a uses the actual three pairs of masks in each group. The two m bounds for a pair give a lower bound on bₙ, rounded up to at least 16 if positive. Bound β by the maximum individual bound and half their sum. When the central polars all have rank six, a=0 forces c≥256 and a=32 forces c≥192 by the divided-square estimates.

| Central ranks | Other cuts | Phase records |
|---|---|---:|
|4,6,6,6|All rank six|102|
|6,6,6,6|Four cuts of rank eight and eight of rank six|300|
|6,6,6,6|All rank six|54|

Each listed noncentral cut has the stated rank on all four sections.

## The 102 mixed forms

On the cut z,x₁ compare every pair of C sections at different z levels. The checker computes multiplication ranks of their fourth-part difference in exterior degrees one and two. The first rank is at least eight. The second exceeds 20 on edges meeting every vertex of this two-by-two comparison.

Consequently c>144. If one section vanishes then the two sections across from it have at most one independent factor, hence weigh at least 56. At least one has weight at least 60, since a weight-56 quartic with at most one independent factor in its fourth part has fourth part a sum of two volumes by Kasami–Tokura, with multiplication rank at most 2·10 in degree two. The last positive section costs at least 32. If all are positive, a total at most 144 requires at least three weights of 32. Two of them would be joined by an edge of rank greater than 20, again impossible for two volumes.

The checker gives b−a<16 when c>144. Thus βₓ=βᵧ=0, so D is zero or XY by divisibility by the four defining covectors. Each central rank-six C section now costs at least 48, and the rank-four one costs at least 32 since its divided square is distinct from XY, as checked. This exceeds the available c (at most 156 in the table).

## A restriction on a common radical

Consider a cut with all polar ranks six. Suppose some common radical direction h has nonconstant derivative of q across the four labels, that is, four constant values gᵢ not all equal. The checker tests this by stacking the four polar maps and testing whether a difference of two slope rows increases the rank. The sum of the four differences ΔₕCᵢ has quadratic part

    Σ gᵢ Pᵢ ≠ 0.

Indeed in coordinates along h the sign term contributes the restricted quadratic when the sign flips. The order-three coefficients of the Y₁ restrictions after division by four have sum zero modulo two, since the corresponding order-five coefficients are divisible by eight. The polar sum above is nonzero because the two generating polar differences are independent, span only forms of rank at most four, and P₀ has rank six.

If m=0, each C section has fourth part Γ(Pᵢ) and weighs at least 64. One varies along h and therefore weighs at least 88 by [rigidity](last448.md). Hence c≥280. If m=32, the common fourth part is a volume and each section costs at least 48. If any weighs less than 64 the volume uses only coordinates in the corresponding polar image, since otherwise on a complementary six-space annihilating an extra covector one gets at least eight per translate. Thus either some weight reaches 64, or all fourth parts ignore h. In the latter case the nonzero difference is quadratic or lower and costs at least 64 on the eight-bit quotient. In either case c≥208.

## The 300 asymmetric forms

Name the all-rank-six side y. On the x side two of the three masks have rank eight on both cuts, the third (n₀) rank six on both. The common radical test just proved applies to the central cut and all six y cuts by the checker. Let Lₓ be the lower bound on βₓ from the three pairs of m bounds. The transform has absolute values 0,64, so d₀+d₁≤480. Here is the information used from the refined table.

* For c≥256 we have a<64 and b−a−Lₓ<16, with the latter relaxed to <32 for a=0. For a>0 we also have c<280. At a=0 and c≥280 we have 225+16+3(c+Lₓ)/4>480.
* For c<256 we have b−a−Lₓ<16. When c≥192 also a<96. For 208≤c<256 the bound is b−a−Lₓ<8, with zero contribution required at n₀ by the two m bounds.

Consequently βᵧ=0 throughout. Indeed when a=0 the fourth part D vanishes, so B on 01 is cubic or lower and the minimum positive bₙ is 32 there. In this case B on 01 is Y times an affine word. On its active seven-flat, correlating Y₀ with the affine sign gives j≥(6·128−512)/8=32 by restriction of the transform. This excludes c≥280 when a=0, and the common radical test excludes c<280.

Since βᵧ=0, D is divisible by Y. Each y cut has inactive weight equal to that of a corresponding half of the central B restriction. These halves are cubic or lower since D vanishes modulo each y mask. If a<64 at least one such weight is zero, forcing c≥280. Thus we need only consider c<256 and a≥64.

For every central polar P the y plane lies in its image, since restriction by each of its masks has rank four by the checker. The plane is isotropic for the inverse polar. Otherwise addition of Y would lower the rank of P from six to four. Modulo both y covectors the projected polar has rank two by a symplectic basis adapted to this plane. Therefore Γ(P)+D vanishes modulo the plane but is nonzero modulo each single mask. It cannot be a volume since the space of such a volume would meet the plane in a nonzero covector. All central C weights are at least 48, so c≥192 and a<96. One of the two halves of the central B word at a y mask thus has weight 32, by the cubic minimum and gap. The common radical test gives c≥208.

The two rank-eight mask pairs on the x side require identical bₙ bounds, and the remaining mask n₀ contributes zero to Lₓ. Hence bₙ₀ positive would add at least eight to Lₓ by summation, impossible. Therefore D is divisible by n₀ as well as Y, so it is zero or a volume. Some central C weight is below 64. For its polar P this forces D to be a volume in the six-space of P, nonsingular for the inverse polar, by the [six-variable Gram calculation](../degree10/elliptic_one.md). But P projects to zero modulo y₁,y₂,n₀, as checked on every form. Thus their span is a totally isotropic three-space for the inverse polar (in a basis beginning with these covectors the lower right three-by-three block of P is zero). Such a space cannot lie in a nonsingular four-space. This finishes the asymmetric group.
