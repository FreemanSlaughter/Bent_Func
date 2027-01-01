# The scalar reduction at weight 1024

Assume the [small-span hypotheses](lowzu8.md). In the notation there,

    T=q+z,     F=A+uM+vN+zH+uz,

and J is affine in the three internal bits. The corresponding labels in J differ from those of F by affine words. Both constants have fourth part C=Γ(q), and F+J has degree at most two. Use the ceiling 6256 in units of 1/56.

**Claim.** No case of polar span one remains. For N of positive rank use the [exterior-label proof](npos1024.md). For N nonconstant affine use the [hyperplane estimate](nlinear1024.md) together with [the earlier affine case](lowzu8.md). A constant one N is also excluded there. We treat N=0 below. The last section gives a separate extension to span zero.

## First reductions for N=0

If M has positive rank, shear u by z if needed so H is affine. Then shear u by H so H becomes zero. Make these changes before defining the new A,B and the parity variables. All are affine coordinate changes. They preserve the bound and the order-divisibility rules. The image of the distinguished origin still has X=0 and never contributes to a parity penalty.

Start with the 19 rows in the [earlier comparison](lowzu8.md). Write ik for the type of M, where i,k are the half-ranks of M,K=q+M. We give two improvements in j=wt(J)/8, applicable also to a sole polar in H. Any nonzero affine label costs at least 80 as in the [hyperplane estimate](nlinear1024.md). This is already impossible in all 19 rows by their [margins](tail_checks.txt). Thus J has just one label L of positive rank, or none in span zero.

* For a rank-two label with j<60 the only possibility is j=56 and its type is 13. The two words B,B+L have the same cubic part and their weights sum to 2j. Both weights are 2 modulo four. If the smaller is 46, the larger is at most 70. Otherwise both are at most 62. These pairs are covered by the [fixed cubic calculation](quartic8.md). The added assertion in [its verifier](check_quartic8.cpp) tests the rank after adding the polar of q as well as the ordinary rank of the difference. For rank two it returns complementary rank six and weight sum 112 in this range.
* For a rank-four label of type 23 or 24 we have j≥62 by the first part of the [four-dimensional section proof](mid1024.md), independent of the other reductions here.

For a sole positive polar in H the types 14 and 24 had margins 120 and 8. Raising their floors by four costs 224 and excludes both. For type 40 of M use the [zero inactive label proof](kzero.md). We now assume M has positive rank, H=0 and K has positive rank. Write J=B+uL.

## Prices for the two spectra

Set a=wt K, s=256−a, e=wt(A on K=0). The inactive price is 14a+28e. Use unnormalized eight-bit transforms of the indicators of K=1 and K=0 signed by A, with magnitudes t₁,t₀. Use primes for the same signs further modulated by q. From the [balanced frequency bounds](manybal8.md) take the following lower bounds for the two frequency prices.

    D₀ ≥ (18a − Σ[t₁+(t₁'−16)₊]/2)₊,
    D₁ ≥ (18s − Σ[t₀+t₀']/2)₊.

The indices of D refer to the u frequency. On K=1 the active u label is zero, so occupying z frequency one costs eight per position. On K=0 the active u label is one. The earlier replacement of A by zero with loss 36e also gives D₁≥18s−128b−36e, where b bounds the sum of the unsigned and q-signed norms as in [the overlap calculation](zu8.md). Use the maximum of the lower bounds.

Let τ be the parity of the weight of KqA, the coefficient of the volume in KqC. This is the symplectic trace of K, the sum of its coefficients on the four pairs in coordinates paired for q. For i+k=4 the two forms split on complementary spaces, so τ=k mod 2. For types 14 and 41 the rank-two form is on an isotropic covector plane and τ=0, since a symplectic plane would split off a pair. Otherwise allow both values. As in the [six-form test](lowzu8.md), both e and the number of active parity errors per v are at least d=2+2k for τ=0 and d=2+2i for τ=1.

The four magnitudes t₀,t₀',t₁,t₁' have respective residues

    2e,    2e+4τ,    2e+4,    2e+4+4τ    modulo eight.

Indeed e is even by degree. Each support size is divisible by eight. Adding an affine sign changes a negative count by a multiple of four by the quadratic weight formula and degree at most seven for the triple product. The weight of q on either support is divisible by four since the weights of q,K,q+K are divisible by eight. Thus adding q changes a negative count by 2τ modulo four. The two levels together have negative count two modulo four by the quartic congruence.

For t₁,t₁' use the upper convex hull of the values of x or (x−16)₊ at the allowed magnitudes x as functions of x², evaluated at mean square a. Testing pairs bracketing a suffices by linearity under the two constraints on mass and second moment. For t₀,t₀' use the following extra information. On the singleton zero frequency t₀ is |s−2e|. On the 4ⁱ frequencies of the quadratic sign of M, the mean of t₀' is at least |s−2e|/2ⁱ by correlation with that sign, since q=M on K=0.

For a magnitude x of residue p modulo eight the product (x−p)(x−p−8) is nonnegative. On a subset of size h with mean at least b>p+8 its sum is at least h(b−p)(b−p−8) by convexity. Thus, with this last expression denoted by g or with g=0 when b≤p+8,

    Σ x / 2 ≤ [256(s+p(p+8))−g] / [2(2p+8)].

Apply this to the two subsets just described with several nonnegative p of the appropriate residue.

## Forcing the quadratic coefficient of the u difference

Choose the cheaper v slice for the combined parity charges of X and Z. Follow [the simultaneous difference calculation](gram8.md), writing the u difference of X as

    4(z+M)+8(L'+zQ) modulo sixteen,     V=L'+M+MQ,   O=1+M+Q.

Use integer addition inside the multiple of four. Here L' has fourth part Γ(M) and Q is quadratic or lower. Write ν=wt V, y=wt(V on K=1), w=wt(V+A+O on K=0), ω=wt(O on K=0). The active u differences charge at least y+w≥d points. The inactive ones additionally charge at least wt(V on K=A=0). Thus the combined count n from X satisfies

    n ≥ max(d, y+w, ν−e+w, ω−e).

For Z write the z difference of Z−r modulo sixteen as 8(G+uY). This is possible because J=B+uL. The fourth part of G is C from lifting the z difference of the sign r, and Y is quadratic or lower with the same polar as Q by order-four divisibility of X+Z. Every one of G+uY off B+uL costs a parity point. The number on this slice is at least

    [wt G + wt(G+B) + wt(G+Y) + wt(G+B+Y+L)]/2 − j.

The first and third weights together are at least twice the scalar floor for a label of half-rank h equal to that of Y. Use 46,56,58,60,66 in order. The other two sum to at least 128−128/2ᵇ for b the half-rank of Y+L. If b>0 minimize over h,b satisfying the rank triangle with i. Charge 24 per point because we use twice the cheaper slice. Evaluating this Z bound at the floor on j is valid since an increase costs 56 per unit and saves at most 24.

The [rational comparison](check_scalar1024.py) excludes every b>0 by adding this last charge and 24d to

    56j + 14a + 28e + D₀ + D₁.

Thus Q has polar M. Now O is affine and V has fourth part Γ(M). Its weight is at least 0,16,32,46 for i=1,2,3,4 by degree, four six-bit sections and the quartic bound. The top of (1+K)(V+A+O) in degree six is KΓ(K), so w is at least 0,0,4,10 for k=1,2,3,4. For type 24 either j≥64 or the restriction of q to the radical of M has positive rank by [the section proof](mid1024.md). In the latter case KΓ(M) is nonzero since Γ(M) is the volume on the four factors of M. Thus y≥4 by degree.

For i=1 a nonzero O has ω≥56 by the quadratic weight formula for the rows left here, and this is too costly. With O=0 we have either V=0 and w=e, or ν≥32 by degree three. The check implements these tests with rational upper bounds for square roots. Six rows remain.

| Type | a | Further argument |
|---|---|---|
|13|112,128|Below|
|22,32|96|[Four-dimensional sections](mid1024.md)|
|31,41|64|[Six-dimensional sections](ktwo.md)|

## The two rows of type 13

Here j≤58, so j=56. Split the coordinates as six bits x and two bits r, with K=Q₆(x)+ℓ(r), L depending on r alone, and Q₆ a nonsingular quadratic of weight 28. Indeed j=wt(L)/2+wt(B on L=0) forces wt L=64. The polar images are complementary. The support of L is one r setting, and ℓ is zero for a=112 and nonconstant affine for a=128. We have q=Q₆+r₁r₂ up to affine terms.

Each of the three sections of B on L=0 has weight at least eight by its top Γ(Q₆). Thus all three have weight eight. They coincide. Their differences have degree at most two, so a nonzero difference would have weight sixteen, the indicator of a four-flat containing both supports. Each support affinely spans six-space by its nonsingular second moment matrix and zero first moments. Consequently on all four r sections A has the form

    Aᵣ(x)=D(x)+pᵣ Q₆(x)+λᵣ(x),

where λᵣ is affine and the four bits pᵣ sum to one modulo two. Indeed the sum of the four B sections is Q₆ plus an affine term by the fourth part, and the quadratic correction A+B changes sections by a common quadratic plus affine words.

On K=0 the four sections of A have odd weights by the product Q₆Γ(Q₆). If a=128 then e=4 by the check. This gives singletons on each section. Taking one section of each level of Q₆ now expresses D as an affine word on each level with one flip per level. Piecing together the affine words gives degree at most three, whereas the sum of two distinct singleton indicators on six bits has degree five. This contradicts deg D≤4.

Let a=112. For e≤8 all four sections on Q₆=0 are identical since they differ by affine words of minimum nonzero weight sixteen there. Each therefore has one error. We show that for larger e the active signs on K=1 still come from a word with one error on each zero section.

For e>8 the check gives 24≤e≤32, n≤15, n+e≤39 and n≤11 if e>24. Then V≠0 since otherwise w=e. Since ν≤n+e−w≤35, V is a minimum cubic word, the indicator of a five-flat by the [low weight theorem](../spectral/zero.md). From n≥ν−e+w we get w≤7. The four sections of A+V restricted to Q₆=0 have odd weights and differ by quadratics. A nonzero such difference weighs at least six by the [six-bit calculation](ktwo.md). Hence these sections are identical singletons and w=4.

Either y=0 or y≥8 by restricting K to the five-flat. The latter requires e=24 and y=8, since y≤n−4 and a quadratic in five variables has no weight strictly between eight and twelve. In that case the flat has 24 points on K=0. On Q₆=0, differences of the four r sections of V equal differences of the corresponding sections of A. Each difference therefore has weight zero or at least sixteen.

Let h be the dimension of the projection of the five-flat onto r. For h=0 the only occupied section is a five-flat in six-space on which Q₆ has rank at least four, giving at most twenty zeros. For h=1 comparison with an empty section forces each of the two occupied sections to have zero or sixteen zeros, incompatible with 24. For h=2 each section has at most eight points, and one has at most six zeros. Its difference on Q₆=0 from any section weighs at most fourteen. Thus all four V sections agree there. The four sections of A on Q₆=0 would then also coincide, impossible since 24/4 is even. This proves y=0.

We can therefore use A for small e or A+V for large e without changing the signs on K=1. The four sections of the chosen word agree on Q₆=0 with a common singleton. Each difference has degree at most two, hence is zero or Q₆ by the same six-bit calculation. The sum of the four sections has polar Q₆, so the four signs on Q₆=1 factor into a single six-bit sign times a two-bit quadratic sign of rank two. Adding q turns the latter factor into an affine sign.

The six-bit magnitudes t on Q₆=1 are 2 or 14 with probabilities 7/8 and 1/8 by [the singleton check](check_sixsign8.py). Consequently t₁=2t and t₁' has one value 4t and three zeros at each six-bit frequency. This gives

    D₀ ≥ 18·112 − 128 mean(2t+(t−4)₊) = 960.

The check used only 512 or 544 and the largest margin was 112. This contradiction eliminates type 13 and completes polar span one.

## Extension to polar span zero

Use the [separate hyperplane argument](zeroN.md) for N nonconstant affine and the [earlier proof](lowzu8.md) for constant one. For N=0 replace z by z+M and u by u+H. Thus T=K+z, F=A+uz and J=B, with K nonsingular and A+B quadratic or lower. In the above notation take M=H=L=0 and q=K. Then d=10, e≥10 even, and the two primed spectra agree in magnitude with their unprimed counterparts. As in [the preceding small-span check](check_lowzu8.py), the moment bound with a common residue gives D₀≥800 for a=120 and D₀≥976 for a=136. These bounds alone with 24d imply e≤34. If j=46 use [the symmetric quartic argument](sym1024.md).

Otherwise j≥54 by [the fixed cubic table](quartic8.md). Even taking D₁=0, the bound

    56·54 + 14a + 28e + 240 + D₀ ≤ 6256

forces a=120 and 10≤e≤18. If Y has positive rank, the Z test gives at least 56+32−j additional parity points on the cheaper slice. This is impossible even at j=54, with any increase in j again costing more than it saves. Thus O is affine and V cubic or lower. A nonzero O gives n≥56−e and a nonzero V gives n≥32−e+w with w≥10. Both are too costly. Thus n≥e. This excludes e≥16. At e=14 the allowance is 24, but the bound for t₀=t₀' with p=4 and a singleton magnitude 108 gives D₁≥128. At e=12 the allowance requires D₁≤128, contrary to the fourth moment bound D₁≥176 from [type 40](npos1024.md).

At e=10 we need D₁≤232. The ten errors on K=0 have xor zero and span the whole affine space by the second moment matrix. Put nine at zero and the eight basis points, so the tenth is the all-ones point. The second moment matrix is the identity plus the all-ones matrix. This is its own inverse, so it is also the polar of K since the second moment is the inverse polar. Since K vanishes at the nine basis points, K=σ₂, the elementary symmetric polynomial of degree two. The signed transform magnitudes on K=0 are 116 once, 20 at 45 frequencies and 4 at the remaining 210. The [check](check_scalar1024.py) verifies these values by direct summation. Thus D₁≥2448−1856=592, a contradiction. This finishes the constant-matrix case at weight 1024.
