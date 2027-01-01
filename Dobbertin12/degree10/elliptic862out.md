# Fourth part outside the eight polar coordinates at ranks 8,6,2

Use [the T=0 notation](elliptic862zero.md). Assume D involves a covector outside U. Then k,c,a,b are all nonzero. Put F_A=D+Γ(A), F_B=D+Γ(B). Recall A=B+C on eight coordinates, with B=12+34+56 and C=78, so F_A+F_B=B∧C. The sum of the four weights is at most 489.

By a projection we mean assigning the two extra coordinates z arbitrarily as linear forms in the eight polar coordinates and retaining the latter. A weight bound for the projected fourth part on eight bits counts four times by translation. The [low-weight alternatives](elliptic862.md) include a volume, a sum of two volumes and a product of two factors with a form of rank six or eight modulo the factors. For a volume or sum of two volumes involving a covector outside U some projection kills at least one of the volumes. Consequently the bound for Γ(A) plus such a fourth part is at least 160. If the extra fourth part is a volume, the bounds after adding Γ(A), Γ(B), B∧C are respectively 184,128,112 by projecting the volume away.

We use [small multiplication bounds](check_elliptic862.py). For Γ(B) plus the volume of any four-space meeting the image of B in dimension two, the Gram bound is 152. For B∧C plus the volume of a four-space contained in the image of B, it is at least 144. For B∧C plus a volume on three B coordinates and one C coordinate the bound is at least 120. These statements follow by choosing paired coordinates in B for the intersection. The respective possible ranks of the inverse polar on the intersection are 0 or 2, 2 or 4, and 0 or 2. In the first statement complete the four coordinates by two extra basis vectors outside the image of B.

Here are two observations about a fourth part J of a weight-96 word. It has the form

    J=pq(rs+uv)

in six independent coordinates, with exactly two independent factors. Suppose J uses a covector outside U.

1. If it uses two independent directions outside U then there is a projection killing J and a projection carrying it to a volume on the four-space M where its support space meets U. Indeed the projections may be chosen arbitrarily on the two outside covectors. For the second choice, regard the coefficient of the volume on M as a multilinear polynomial in the entries of this substitution. Each nonzero monomial involving outside coordinates gives a surviving coefficient by assigning them to the missing coordinates, with distinct original index sets giving distinct terms. The polynomial is nonconstant and so takes both values. If M meets the image of B in dimension three, we may also obtain a volume meeting that image in dimension two. Choose a basis m₁,…,m₄ of M, with m₂,m₃,m₄ in the image of B, and adjoin a covector w independent of M modulo the image of B. Substitute in M+⟨w⟩ so that the projection has a term m₁wmᵢmⱼ, i,j≥2. This is possible if a monomial involves both outside coordinates, assigning them to complete such a term, or if a monomial involves m₁ and one outside coordinate. The same distinct-coefficient argument applies. Otherwise all terms are divisible by m₂m₃m₄, which is impossible. Every nonzero four-form on five coordinates is a volume and this one projects onto both directions modulo the image of B.
2. If Γ(B)+J has a linear factor x, then x lies in the image of B. Otherwise reducing modulo x equates a rank-six divided square to a product with a linear factor or zero. Modulo x the image of J is a nonzero volume. Hence x belongs to the six-space of J and is not in the factor plane pq. Complete x modulo pq to symplectic coordinates in the four-space of rs+uv to write J=pq(rs+xz₁). The four-space pqrs lies in the symplectic perpendicular of x within B and complements x there, since its projection is the support of Γ(B) modulo x. It is nonsingular. Necessarily z₁ is outside U. Thus with B=B₀+xy₁ and B₀ on pqrs we have

       Γ(B)+J=x(y₁B₀+pqz₁).

   In particular this has only one independent linear factor. Indeed the cubic in parentheses has none. Reducing a putative factor by setting z₁=0 would give a multiple of y₁, since B₀ has rank four. Neither y₁ nor y₁+z₁ nor z₁ is a factor. Thus a word of top Γ(B)+J has weight at least 112. If its weight is 112 the cubic after removing x is the sum of two disjoint triples, by the low-weight classification. This requires pq nonsingular on B₀. Indeed for an isotropic pq=13 and B₀=12+34 the divided square of the cubic would be zero, unlike two disjoint triples. For the nonsingular choice B₀=12+34, pq=12, xy₁=56, the projection z₁=7 gives the bound 168 for Γ(A)+J in the checker.

## Small deficits when one direction is unused

If H_A ignores one of the two coordinates in z, then every row sum R in the [projection formula](elliptic862.md) is even. We claim

    a≤169 implies Δ_A/2+n_A>8,    a≤192 implies Δ_A/2+n_A>6.    (5)

Assume one implication fails and denote its upper bounds on a and Δ_A/2+n_A by a₀ and h. Put d=Δ_A≤2h≤16. On the eight-bit frequency space define F=σ_A δ_A. By inversion, hat(F)=4r_A(R−1) after modulation, so every coefficient is four modulo eight. As |hat(F)|≤d we have R in {0,2,4}. Write v for the number of rows with R=4. Then

    v=2(Σ δ_A²−16),       v≥64+d−a₀/4−(h−d/2)/2.

The identity follows from Parseval. For the inequality use ΣR=256+4d, and note that each row of sum two uses two odd entries or a position counted by n_A.

Let e be the affine dimension of the support of F. Then v≤2^e. Indeed hat(F) changes along the orthogonal complement of its direction space by a fixed character. At every point with |hat(F)|=12 the sign is r_A since R−1 cannot be negative three. Thus r_A changes by this fixed character along each of these entire cosets. For a nonsingular quadratic sign this imposes 8−e independent affine conditions by polarization.

Write i,j,k′,m for the numbers of deficits 1,2,3,4. Then d is even. The o=i+k′ odd frequencies form a set orthogonal to every polynomial through degree two by the coefficient expansion of hat(F) modulo eight. In detail a linear coefficient is −2 times a sum of F values, and a quadratic coefficient four times such a sum, so all indicated sums are even. By Reed–Muller duality and minimum distance o is zero or at least eight, with equality eight requiring an affine three-flat. Therefore e≤3+j+m when o=8. When o=0, division by two gives a transform constant modulo four. The j frequencies of deficit two thus have even size and sum to zero as vectors, by the same linear coefficient argument. Hence j cannot be two, and if positive it supplies an affine dependency. Always e≤i+j+k′+m−1. The [short integer check](check_elliptic862.py) compares these bounds for d≤16 and leaves no tuple, proving (5).

For example when D uses only one extra coordinate and is a sum of at most two volumes, H_A of weight below 176 ignores the other coordinate. Indeed F_A has no linear factor. This follows by projecting onto the eight coordinates, retaining a proposed nonzero factor, and using observation 2 of [the one-large-rank argument](elliptic_one.md). Now apply the 176 difference bound to that direction.

## The smaller weights of K and H_C

If k or c is 64 the projection bounds give a≥184,b≥128, so both k,c must be 64. We have n₀+n_C≥32 by the [cell argument](elliptic862zero.md). Hence a≤192. The volume D must meet the image of B in dimension three, since at a smaller intersection a projection with intersection two gives b≥152. Thus in coordinates choosing the fourth factor of D as z₁, the four z sections of H_A each have top Γ(A) and weigh at least 46. Each has weight at most 54. The two sections differing only in z₂ must coincide, since their sum has degree at most two and [the eight-bit table](../degree11/quartic8.md) permits only one word below 58 per cubic part. Thus (5) exceeds the six remaining units.

If k or c is 96, take J=D in the observations. Thus b≥112 and a≥160. We must have k=c=96 since the fourth part is intrinsic to this weight class among weights below 128, and 128+96+160+112>489. The origin gives n₀≥8 by the weight-96 argument of [the 8,4,4 proof](elliptic844.md). J uses only one extra coordinate since otherwise projecting it away gives a≥184, b≥128. By (1) we have a≤176. At a=176 equality forces Δ_A=0, hence exactly one odd G per row by the projection formula, impossible since a≠256. If 168≤a<176, at most six units remain, impossible by (5). Thus a≤164 since the weights are multiples of four, and b≤116 since b≥120 would again leave at most six units. Thus b=112, which has a linear factor and hence a≥168 by observation 2 above.

Suppose one of k,c weighs 112 or 120. Then both are at least 112. If D is a pair times a form of rank at least six modulo the pair, the two bounds in [the low-weight comparison](elliptic862.md) give a≥152 and b≥120, hence a total of at least 496. Thus D is a sum of two volumes and a≥160. We cannot have b=64 since then k,c≥128 by projection. Thus b≥96 and both k,c must be below 128, because 112+128+160+96>489. By their common fourth part these weights coincide, since the types have respectively one and zero linear factors. Therefore k=c=112, b=96 and a≤169. The argument of observation 2 applied to J=F_B shows that D uses only one extra direction since D has a linear factor. Thus (5) gives more than eight units, but (1) leaves at most eight.

## The larger weights of K and H_C

Take k,c≥128. If a=64, projecting away F_A gives k,c≥184 and b≥112. If 96≤a<128 and F_A is a sum of two volumes, projecting as above gives k,c≥160. This forces b=64, so projecting away F_B gives a≥112, and 112+320+64>489.

If instead F_A is a pair times a form of rank six or eight modulo that pair, we have a≥112, k,c≥152 and hence b=64. At a=120 the total is at least 488, leaving Δ_A≤2 by the origin. Thus |4(R−1)|≤Δ_A forces R=1 and a=256, impossible.

At a=112 write F_B=vol(V), where V uses a covector outside U. Every linear factor f of F_A=B∧C+vol(V) belongs to U. Otherwise reducing modulo f equates B∧C to a volume or zero. Modulo f in U the volume must vanish, since a surviving volume would still involve a covector outside U. Thus f divides both terms. The two factors therefore span the C plane, and F_A=C∧(B+J) where J is a pair modulo C. Since B+J has rank six modulo C, J cannot project onto both outside dimensions, which would give rank eight. Hence F_A uses only one extra direction. H_A ignores the other by the quadratic difference minimum 128. Now (5) costs more than eight units and 3(112+152+152+64)/4=360, a contradiction.

Thus a≥128 also and b≤105.

First take b=96 and J=F_B. The other weights are at most 137. If J uses two directions outside U, apply observation 1. Project onto a volume meeting the image of B in dimension two if possible, and otherwise onto a volume contained in the image of B. This gives k≥152 or a≥144, impossible.

Hence J uses one extra coordinate z₁. By (5), H_A must vary along z₂ since the available budget beyond the four correction weights is at most eight. Its difference has polar rank two, with both normals dividing F_A, since a≤137. As in the [two-factor comparison](elliptic862zero.md) D cannot have two independent linear factors as well. Indeed on projecting to U each of the two forms would still have two factors or vanish, but their sum is Γ(A). Thus K and H_C ignore z₂. So does H_B by its small weight. By (4) in this one direction the polar difference of H_A must therefore be C. The carry relation still applies here because no fourth part uses z₂. Hence both F_A and J are divisible by C. As J uses an outside covector, its projection onto U can be made a volume divisible by C. To see this, write J=C∧Q with Q of rank four modulo C. In paired coordinates of Q use three coordinates inside U modulo C and the last outside, then set the last to zero. This gives k≥152, impossible.

Finally let b=64 and F_B=vol(V). If V meets the B image in dimension at most two then projecting to a volume meeting that image in dimension two gives k,c≥152, impossible. Thus write F_B=z₁ vol(R) with R a three-space in the image of B and z₁ outside U. Project z₁ into B to complete R to a four-space. This gives a≥144. If R has rank two under the inverse polar, extend its nonsingular pair and radical vector to take R=123 and set z₁=4, giving a≥152.

Both D=Γ(B)+z₁ vol(R) and F_A=B∧C+z₁ vol(R) have no linear factor. The former assertion follows by reducing modulo that factor. It would have to be in the B image and the projected volume would have to be nonzero and supported there, impossible. For the latter assertion set z₁=0. The proposed factor must be z₁ or a nonzero combination of the C coordinates plus possibly z₁. Reduction modulo such a factor never kills F_A since vol(R) involves only B coordinates. We have a≤169 and k,c≤153, so H_A ignores z₂ by the 176 bound and (5) applies. Similarly K and H_C ignore y and z₂. Their weights are multiples of sixteen since their seven-bit restrictions are even.

The remaining budget forces k=c=128 by

    3(144+128+144+64)/4 + 1 + 8 > 368.

On the seven bits x,z₁ each z₁ section of K has fourth part Γ(B), hence at least eight points of support. Thus both sections weigh eight, and the cubic part of their sum is vol(R). The following elementary six-bit calculation shows that R has rank two and that the support of K avoids a five-flat through the origin on the seven bits. Therefore a≥152 and n₀≥8 by the degree-five zero indicator on the lift of that flat to eight bits. The final inequality is

    3(152+128+128+64)/4 + 8 + 8 > 368.

## Two six-bit minimum sections

The [checker](check_elliptic862.py) starts with the eight points of weights 0,5,6 on six bits. These have fourth part Γ(B) for B the all-off-diagonal polar. Every other minimum with this top is an affine symplectic image. Indeed the supports are affine circuits by the second-moment argument in [the T=0 proof](elliptic862zero.md). Any bijection of such eight-point sets extends to an affine isomorphism. The common second moment, inverse to B, then forces its linear part to preserve B.

The checker generates the affine symplectic orbit of the first circuit using translations and symplectic transvections. For an elementary check of completeness there are 2304 images, agreeing with

    64·2⁹·(2²−1)(2⁴−1)(2⁶−1)/8!.

Here the linear group order counts ordered symplectic bases by choosing each pair in the current orthogonal complement. Exactly 70 images differ from the first circuit by a cubic of top support dimension three. In each the factor plane of dimension three has inverse polar rank two. For each such image and each point outside the first circuit the checker finds a four-flat through the point avoiding the first circuit with a parallel translate avoiding the second circuit. These two flats on their respective labels form the required five-flat. All arguments here are affine-invariant, with the given point corresponding to the original origin.
