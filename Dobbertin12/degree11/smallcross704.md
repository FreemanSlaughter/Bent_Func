# The two small section types for an essential ten-coordinate residue

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**For any cubic residue T in the degree-nine problem of weight w≥704 with exactly ten essential coordinates, if the phase couples to the period t then at least one of U, U+T weighs less than 256 on the quotient.** This applies without a classification of residues or a lower bound on the lightest hyperplane.

Suppose otherwise. Use the [cross-correlation argument](cross704.md), including its notation for the λ levels σ=0,1. Thus J,K are U and U+T in some order. With T independent of t and the phase q=p+tλ up to affine terms,

    V=ΔₜC=J+σp+Q,    deg Q≤2,    V on σ=0 vanishes.

Write v for the weight of the other V section. Write pᵢ and fᵢ for the sections of p and of C at t=0. On level zero C repeats f₀ on both t values. Let Lᵢ denote the absolute Walsh sum of the sign of pᵢ divided by 512. We have

    D ≥ 1+w/4+3(wt J+wt K)/8,        D even,        D ≥ 370,
    D+e/4 ≤ 16(L₀+L₁)−32,           e ≥ 3c,         c ≥ v+2 wt f₀.

The previous result leaves only a three-volume or zero as the common cubic part A of the pᵢ. In either case the divided square vanishes, so P≠512 and

    e ≤ max(1920−4D,1664−7D/2) = 1920−4D.

Here D≤480 since both bounds would be negative above 480. We use the [integer expansion](b21_672.md) on the two sections. In particular fᵢ differs from the sum of products of pairs of distinct monomials of pᵢ by a word of degree at most four whose fourth part is **common** to both levels. This follows by restricting the global correction and choosing σ,t as coordinates before expanding. On σ=1, any duplicate monomial after restriction comes from a term containing σ and has degree at most two. Counting both copies in the pair expansion therefore changes no fourth part. Affine terms in the phase may be retained, or removed by multiplying the odd transform and its phase sign by the same character, which leaves C unchanged.

## A decomposable cubic part on the ten-bit quotient

Whenever the cubic part of T on all ten coordinates is a single volume, we have w≥960. Indeed write T as a cubic on three coordinates plus quadratic and lower terms. On the remaining seven coordinates let the pure quadratic polar have rank 2k. Complete its k pairs by linear shifts in the three coordinates. Let ℓ be the rank of the mixed matrix on the radical of the pure polar. Every direction in the kernel on this radical has constant derivative. A derivative of one would give w=1024, and a derivative of zero contradicts essential dimension ten. Thus for w<960 we would have 2k+ℓ=7 and k+ℓ≥4. As in the [section sign bound](twovol704.md#polar-rank-versus-sign-sum), the sign sum on ten bits is at most 1024/2^(k+ℓ)≤64, again giving w≥960.

Consequently to contradict a ten-bit volume it will suffice to show c≥96. This gives D≤408, whereas D≥1+7w/16≥421.

## Zero cubic part on the levels

Write P₀,P₁ for the polar forms of p₀,p₁. Both have rank eight. Indeed a smaller rank would give L₀+L₁≤8+16, contradicting D≥370. The sum R=P₀+P₁ is nonzero since the cubic part of T is the product of the linear part of σ with R and T is cubic. The fourth part of f₀+f₁ is

    F=Γ(P₀)+Γ(P₁),

where Γ denotes the divided square. If F vanishes on any hyperplane then R vanishes there, since both restricted polars have rank at least six and are [determined by their divided squares](../spectral/cubic.md#a-nonvanishing-obstruction). Thus for rank R≥4, F has no linear factor. If R has rank two, F=R∧P₀, a product of the two factors of R with a two-form of rank at least four on the quotient by these factors. In particular F is nonzero and has fewer than four independent linear factors.

If v is positive then v=128 since V on σ=1 is quadratic or lower and c≤146. Hence f₀ vanishes by the quartic minimum 32. The word V on this level is a product of two affine factors. On a hyperplane where one factor vanishes, a nonzero f₁ would cost at least 2·16 in addition to v, impossible. Thus F vanishes on this hyperplane, forcing rank R=2. Now T has a volume top and c≥128, a contradiction.

If v=0 then c=2(wt f₀+wt f₁). Rank R=2 would force c≥96 by applying [Kasami–Tokura](cubicfactor.md) to f₀+f₁, again contradicting the volume bound. For rank R≥4, the absence of a linear factor gives c≥2·60 by the same classification. Thus D≤390, forcing wt J+wt K≤568.

On each σ level J and K are quadratic or lower. Their two polar sums are respectively P₁ and P₀ by the identity for V and K=J+T. If either word is nonzero on both levels it weighs at least 352. Indeed its two polar half-ranks must sum to at least four. A nonzero affine word costs at least 256, and the remaining lightest possibilities cost 128+224 or 192+192. Adding the other word's weight of at least 256 contradicts the bound 568.

Hence each is supported on just one level. If the levels differ, wt T on the quotient is at least 512, impossible from D≥1+7w/16. On the same level, the restriction of T there is quadratic or lower on nine bits. It has a nonzero polar radical direction. A derivative of zero in that direction on the level contradicts essential dimension, and a derivative of one gives w=512 since T vanishes on the opposite level.

## Three-volume on the levels

Choose coordinates X₁,X₂,X₃ and six further coordinates Y so A=X₁X₂X₃. Every transverse difference of K has rank at least six by [the cross-correlation argument](cross704.md). Thus wt K≥288 by [the two-section sign estimate](twovol704.md#polar-rank-versus-sign-sum), which uses only this rank condition and the common volume. Therefore D≥382 and c≤130.

Write the quadratic polar of pᵢ as

    Pᵢ=Bᵢ + Σₐ Xₐ∧Mᵢₐ + Eᵢ,

with Bᵢ purely in Y, Mᵢₐ linear in Y, and Eᵢ internal to X. Let 2kᵢ be the rank of Bᵢ and ℓᵢ the rank of the three mixed rows modulo the image of Bᵢ. The possible Lᵢ are as follows.

| k | ℓ=0 | ℓ=1 | ℓ=2 | ℓ=3 |
|---:|---:|---:|---:|---:|
|0|5/2|3|4|8|
|1|5|6|8|16|
|2|10|12|16| |
|3|20| | | |

Indeed completing the k pairs and removing affine terms gives those pairs, ℓ products of independent X coordinates with extra Y coordinates, and a three-bit cubic up to lower terms. The pairs give a factor 2^k. Summing first over the ℓ mixed partners gives the sum of the 2^ℓ absolute Walsh ratios of the remaining X sections. For ℓ=0 the three-bit sign has one magnitude six and seven magnitudes two. For ℓ=1 one section is affine and the other is quadratic of rank two. For ℓ≥2 each remaining section is affine. Also k=3 gives odd nine-bit Walsh magnitudes in units of 16, hence P≥1024.

Now v≥64. Since 16(8+20)−32 < 382+3·64/4, both Lᵢ exceed eight. Thus k₀≥1 and the fifth part of f₀ is AB₀, so wt f₀≥16. We have c≥96. Since v≤98 and the cubic top is a volume, Kasami–Tokura forces v=64. Translate X so that V on σ=1 is exactly A. This does not affect the Bᵢ or mixed rows.

### Two consequences of the small weights

When wt f₀<32, f₀ is a product of three affine factors with normals spanning X and a quadratic whose pure Y polar is B₀. Indeed the top AB₀ has five independent linear factors for k₀=1 and exactly three for k₀≥2. In the first case the word has minimum weight 16, so its support has normals spanning X and the image of B₀. In the second the classification below 32 gives the three factors and a quadratic on their common active level. The other forms, with fewer common factors times a sum of disjoint volumes of degree at least three, have fewer than three independent linear factors in their top. It follows in either case that the fourth part of f₀ has no terms with fewer than two X indices. At any fixed pair of X indices its two-Y coefficient is a multiple of B₀.

When c−64−2 wt f₀<32, f₁ vanishes wherever A=0. Indeed on each hyperplane Xₐ=0 its degree is at most four since the phase there is quadratic or lower. A nonzero restriction would cost at least 2·16 beyond the terms already counted. Thus all its monomials contain the three X indices.

If either kᵢ=3 then P≥1024 and c≤109. Hence wt f₀≤22, giving wt f₀=16 and k₀=1. Both small-weight consequences apply. Comparing pure Y fourth parts in f₀+f₁ gives Γ(B₀)=Γ(B₁), which excludes k₁=3.

Thus L₀,L₁≤16. Neither can be at most 12 since 16(12+16)−32 < 382+3·96/4. Hence each (kᵢ,ℓᵢ) is (1,3) or (2,2). In either case Pᵢ has rank eight even after any modification internal to X. Indeed the mixed rows on the radical give ℓᵢ hyperbolic pairs after completing the kᵢ pure pairs, and at most one X coordinate remains.

The polar of the transverse difference of J is P₁, since V on σ=1 and the cubic monomial of p₁ agree and the Q sections have equal quadratic parts. Thus the polar of the transverse difference of K for our coordinate identification is P₀. Varying the translation changes only terms internal to X. Consequently **every** transverse difference of K has rank eight. Repeating the [cross-correlation estimate](cross704.md#averaging-translated-cross-correlations) with N=384 gives

    S₀ S₁ ≤ 512·32,      S₀+S₁ ≤ 384+512·32/384.

Rounding the weight up to a multiple of eight gives wt K≥304, D≥388, c≤122. Hence wt f₀≤29 and c−64−2 wt f₀≤26, so both small-weight consequences apply again.

### Comparing fourth parts

For terms of the fourth part of f₀+f₁ with at most two X indices the answer is Γ(P₀)+Γ(P₁), since products involving the cubic monomial include all three X indices. Comparing terms with zero and one X indices gives

    Γ(B₀)=Γ(B₁),        B₀∧M₀ₐ = B₁∧M₁ₐ   for each a.

The first equality gives k₀=k₁. Suppose both are two. The divided squares are the volumes of the common four-dimensional image H of the Bᵢ. For some a the row M₀ₐ projects nontrivially modulo H since ℓ₀=2. Projecting the second equality to terms with two indices in H and one outside gives equality of nonzero simple tensors, so B₀=B₁. Exterior multiplication by this rank-four form on linears is injective, hence M₀ₐ=M₁ₐ for every a.

Suppose instead both kᵢ are one. In this case the three forms Bᵢ∧Mᵢₐ are nonzero volumes. Their three spaces of normals intersect in exactly the image of Bᵢ since ℓᵢ=3. Thus both images agree, giving B₀=B₁. Denote the common image by H and write M₁ₐ=M₀ₐ+hₐ with hₐ in H. Comparing fourth parts with X indices a,b distinct now gives

    M₀ₐ∧M₀ᵦ + M₁ₐ∧M₁ᵦ   a multiple of B₀.

Indeed the contributions involving Eᵢ are already such multiples, as is the relevant coefficient of f₀. Taking the terms with just one index in H gives

    hₐ ⊗ (M₀ᵦ mod H) = hᵦ ⊗ (M₀ₐ mod H).

The projected rows are independent, so hₐ=hᵦ=0 for every pair.

In both cases P₀+P₁ is internal to X. Thus the full cubic part of T is supported on the four coordinates X and σ. Every nonzero three-form in four dimensions is a volume by duality. This contradicts the volume bound since c≥96, finishing the proof.

Run `bash verify_smallcross704.sh` to check the arithmetic and the nine-bit Walsh table.
