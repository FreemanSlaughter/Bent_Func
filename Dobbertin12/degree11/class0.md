# Type I at weight 512 with all thirteen cuts of rank six

Use the two labels z,u in the order of [type I](types512.md), and write T=zab+ucd+zue. As above b,c as weights refer to the two correction words B,C. In the all-rank-six group the forms have the shape

    q=T+zp+us+Q,

where p,s are two free coordinates, and the four restrictions Pᵢ of the phase polar at fixed z,u have a common six-dimensional image W. These four polars are nonsingular on the six coordinates of W and differ by ab, cd or ab+cd. The primary inactive flat is z=u=0. On any cut write m for the weight of B on its inactive flat. Each of the twelve other inactive flats meets the primary one, and the maximum incidence over those twelve is six. Hence some such m is at most b/2.

## A bound on c

The fourth parts of the primary B restriction and the four C words are K and K+Γ(Pᵢ), with K common. The sums Γ(Pᵢ)+Γ(Pⱼ) on W are dual to Pᵢ⁻¹+Pⱼ⁻¹, of rank equal to that of Pᵢ+Pⱼ. Thus all are distinct, and for the two opposite pairs the rank is four. Such a dual rank-four form uses all six covectors of W, since in a suitable basis it is the product of a pair with a rank-four form.

We claim c≥160. If one C restriction vanishes then K is supported in W. Otherwise at c<160 at least three weights must be 32 by the gap to 48. In particular two opposite fourth parts are volumes. Their sum has support W. Thus both volumes use only W. Indeed for volumes with intersection dimension at most two their sum uses the union of their coordinate bases, by contraction, while meeting in three would give a volume. Consequently K is again supported in W.

In either case p,s are radical directions on each restriction. The differences of each C restriction along p,s and p+s are quadratic or lower. The sums over the four labels of their quadratic parts are respectively cd, ab and ab+cd. To see this, expand the sign of q modulo eight. The degree-five terms involving p come from taking zp with the disjoint triple ucd, and likewise for s with zab. The sixth term does not involve these directions. Thus either at least two C words have weight at least 64 by a nonzero difference on the eight-bit quotient, or one has weight at least 96 by a rank-four difference. At most one restriction can vanish and every other positive weight is at least 32. This proves the claim.

## The forty-five phases ignoring a free bit

In this group the last free coordinate h is absent from q and the sign is bent on the other ten bits. Set D=ΔₕB and E=ΔₕC on the quotient. These are cubic or lower with D+E quadratic or lower. As in the [type II moment](typeii512.md), with j,z₀,z₁ defined there,

    8408−30b−27c−36z₁ ≥ c−wt E + wt(D on T=0) + 9 wt(1+D on T=1)
                        + 12j + 40(z₀−1).                            (1)

First assume E=0. Then D is quadratic or lower. On the quotient wt(T+D)≥256 because the cubic part of T uses seven coordinates and has no linear factor. This excludes all [smaller weights on ten bits](cubicfactor.md). Thus if w=wt D we have wt(D on T=1)≤w/2 and b≥w/2. For w>0, the minimum 256 together with c≥160 already contradicts (1), since the two terms involving D cost at least 2304−4w, whereas 30b≥15w. At w=0 we need 30b+28c≤6104. This implies c<218, so every inactive flat has m≥32. Indeed if m=0, all four C weights must be at least 64, by the divided square and [four-section bounds](planes448.md). Thus b≥64, impossible.

Suppose E is nonzero. On any cut the four parallel restrictions of E have a common cubic part. A zero cubic part means either at least two corresponding C words weigh at least 64, or one weighs at least 128. This follows from the quadratic minimum on eight bits and the cubic minimum on ten bits. A nonzero cubic part means every C restriction varies along h. The following invariance test applies to any cut with weights m,d for B and a C restriction.

If one weighs 32 and the other at most 60 then both ignore h. The mean weight after summing one with all translates of the other is at most 84.5. Each sum has the divided-square fourth part, so weighs at least 64. At least 7/48 of the sums weigh below 88 and ignore h by [nine-variable rigidity](last448.md). If the difference along h of the lighter word were nonzero, its full support would have size at most 64 and thus at most 64 periods. But the matching translations of the two differences form a coset of this period group, contradicting 7/48>64/512.

Consider the following ranges.

* At 160≤c<192 we have m≥64 on every inactive flat. Otherwise all four C restrictions are nonzero, and if all vary along h each weighs at least 48 by the preceding test. With zero cubic part for E on the cut their total is still at least 64+64+32+32. Thus b≥128.
* At 192≤c<224 we have m≥48. Otherwise m=32 and each C restriction weighs at least 48 by the mean bound m+d−md/256≥64 and the quartic gap. If all vary then each weighs at least 64, and in the other case they cost at least 64+64+48+48. Thus b≥96.
* At 224≤c<256 we have m≥32 as before, so b≥64.

In these three ranges D+T is nonzero since otherwise E would equal T plus a quadratic. At c<192, E must be a minimum cubic of weight 128 by Kasami–Tokura, so D+T cannot also have weight 128. Otherwise the cubic part of T would be the sum of two triples on at most six essential variables. Therefore wt(D+T) is at least 192,128,128 respectively. The D terms in (1) cost at least 9 wt(D+T)−8b. Substituting the lower bounds on b and c gives upper bounds −456, −40, −200 on 8408−22b−27c−9 wt(D+T), impossible.

Finally c≥256 implies b≤49. Thus some inactive flat has m=0. On this cut all four C weights are at least 64 and variation in h requires weight at least 88 by rigidity. The cubic part of E on each restriction is zero since the inactive B word vanishes. Consequently c≥304, since either two weights reach 88 or one reaches 128. Now (1) gives b≤6. In particular B vanishes on z=u=0, so K=0. On z=1,u=0 it is cubic or lower since the restriction of T is ab. It vanishes on ab=0 by the minimum-weight bound applied to the three inactive eight-flats whose union is that set. Thus B=ab times an affine word there. On the active seven-flat the correlation of Y₀ with the sign of this word has absolute value at most 512 by restriction of the full transform. Signed entries are −6 or 2, giving j≥(6·128−512)/8=32. But 12·32>8408−27·304, the last contradiction.

## The nine phases using all four free bits

The remaining nine records of the [phase list](typei512.md) have couplings z,u,L,M, where L ranges over a,b,a+b and M over c,d,c+d. The residual quadratic is L′M′. In those same orders the choices of L′ are b,a,b and of M′ are d,c,d. These are complementary basis vectors in each pair. Thus in exterior coordinates, relabeling each pair and writing v,w for the last couplings, all nine have the same model

    X=ab,    Y=cd,    W=⟨a,b,c,d,v,w⟩,
    P=av+cw+bd,      Pᵢ=P+zX+uY,      i=z+2u.

The three remaining coordinates on the primary sections are p,s,e. Their coefficients in q are z,u,zu. The active levels of X,Y may shift under the choice of basis. Their polars suffice below.

Write A=B₀ and use βₓ,βᵧ from the phase list. Put m=wt A and dᵢ=wt Cᵢ. The spectrum consists of 1024 entries of magnitude 64 and 1024 zeros. Thus d₀+d₁ in the **defect** notation of the phase list is at most 480, giving the following budget in our section notation

    m+Σ dᵢ+βₓ+βᵧ ≤ b+c ≤ 340.                                  (2)

The five full words A,C₀,…,C₃ have fourth parts K,K+Γ(P₀),…,K+Γ(P₃). Both B₁ and B₂ have fourth part K. For each nonzero covector n of the first pair, if nK≠0 in exterior multiplication, B₁ on the inactive level of n has nonzero fourth part, hence weight at least 16. If t such products are nonzero, then βₓ≥max(16·[t>0],8t) by double counting. Use the same bound on the second pair.

### A rank comparison on the common radical

Let ρ be the dimension of the projection of the essential covector space of K modulo W. Adding any Γ(Pᵢ) leaves ρ unchanged, as is seen by contraction on the annihilator of W. Let R be the space of directions along p,s,e killing K by contraction, of dimension 3−ρ. For t=(α,β,γ) in R the differences along t of the seven words A,C₀,…,C₃,B₁,B₂ are quadratic or lower. Write Eᵢ,Fᵢ for the polars of the differences of Bᵢ,Cᵢ restricted to the six coordinates of W, with Eᵢ needed only for i=0,1,2. We have

    Fᵢ+Eᵢ = L(t)+(zα+uβ+zuγ)Pᵢ    (i=0,1,2),
    Σ Fᵢ = αY+βX+γP₃.

Indeed in 4(Bᵢ+Cᵢ) modulo eight, the order-three coefficients involving the difference direction from Y₀+Y₁ are independent of i, since the two words have the same fourth-order coefficients modulo eight, each divisible by four. These yield the common L(t). The subtraction of 2T contributes nothing since T is independent of t on these three labels. The sign of q contributes its quadratic polar when the difference flips the sign. For the second relation sum the C differences over the four labels. The Y₁ term vanishes by the divisibility of fifth-order coefficients by eight, leaving the sum of (zα+uβ+zuγ)Pᵢ.

Define H of an alternating form as the least half-rank after adding any element of ⟨X,Y⟩. Then H is subadditive and H(P)=3. For each of the seven words let h be the maximum H for its polar over t in R. Each of the sums in the left column equals the indicated scalar times P modulo ⟨X,Y⟩. Whenever the scalar is not identically zero on R, the four corresponding h values have sum at least three.

| Polar sum | Scalar |
|---|---|
| F₀+F₁+E₀+E₁ | α |
| F₂+F₃+E₀+E₁ | α+γ |
| F₀+F₂+E₀+E₂ | β |
| F₁+F₃+E₀+E₂ | β+γ |
| F₀+F₃+E₁+E₂ | α+β+γ |
| F₁+F₂+E₁+E₂ | α+β |
| F₀+F₁+F₂+F₃ | γ |

For h=0,1,2,3 the corresponding lower bounds for a full weight are 0,64,96,112. A nonzero difference counts pairs with one 1, and on each of four copies of the six-space the quadratic minimum is 32−32·2^(−h). For either β the bounds are 0,32,64,80. Indeed the quadratic difference and its sum with the relevant pair indicator both have rank at least 2h on the six-space. Expanding its weight on the 48 inactive points gives at least 24−32·2^(−h) from the two Walsh bounds, again on each of four copies. For h=0 use only nonnegativity.

### Zero or one outside coordinate

The [Python checker](check_class0.py) takes every h list in {0,1,2,3}⁷ satisfying the applicable inequalities. It maximizes the derivative and fourth-part lower bounds separately for each weight before summing in (2).

For ρ=0 all seven relations apply. Enumerate the 2¹⁵ fourth forms K on W via their dual alternating forms. A nonzero fourth form of dual rank r costs at least 8(2+r) by the [support Gram bound](r10pairs.md) on each six-space. Only K=0 or K=Γ(Pᵢ) survives. When a word whose fourth part is a rank-six divided square has a positive derivative bound, its weight is at least 88 by [rigidity](last448.md). This excludes all five.

For ρ=1 exactly one of the seven scalar forms vanishes on R. If this is γ, some dᵢ is at least 64 by the exact sum of the Fᵢ. Every full fourth part is nonzero. Let f be the dimension of the space of linear factors of K, namely the covectors n with nK=0. Use the following lower bounds, allowing the two β bounds to be exchanged.

| f | m | βₓ,βᵧ | dᵢ |
|---:|---:|---|---|
|4|32|0,16|all ≥64|
|2|48|0,24 or 16,16|all ≥56|
|1|56|16,24|all ≥48|
|0|64|24,24|all ≥32 and one ≥48 in each opposite pair|

On seven coordinates a fourth form with f factors gives at least 2(1+7−f) per translate. Indeed constant and linear evaluations on the support are self-orthogonal and span at least 1+7−f dimensions. There are four translates. Three factors imply four. The β bounds follow by counting factors in the two coordinate planes, which cannot both divide K since ρ=1.

A volume involving an outside covector can be killed by projecting along that factor while keeping W unchanged. The word differing by Γ(Pᵢ) then has weight at least 64 by summing over parallel copies. A rank-six divided square on W has no linear factor. Thus if K and K+Γ(Pᵢ) both have factors, all those factors must lie in W. Otherwise project away one outside factor, leaving the other form equal to the divided square, which cannot retain a factor. Their factor spaces meet trivially. Both cannot have dimension at least two, since contracting in the outside direction would then give the same nonzero cubic divisible by four independent factors. Finally, opposite fourth parts cannot both be volumes by the support argument above. The checker exhausts the 77 combinations of bounds and missing relations, leaving none.

### Two or three outside coordinates

At least one full word has weight less than 64. Otherwise the sum of the two β values is at most 20, forcing three independent factors of K in the two pairs. Such a volume uses at most one outside coordinate.

By Kasami–Tokura the fourth part of this light word is one of the following.

* A volume of weight 32.
* The sum of two volumes whose four-spaces meet in dimension 2,1,0 for weights 48,56,60 respectively.
* The product of two factors with a nonsingular alternating form on six further coordinates, at weight 56.

The [C++ checker](check_class0.cpp) enumerates all these possibilities up to changes fixing W pointwise. The changes are used only to bound weights from fourth parts. The derivative test independently allows every possible R. Try the light word in each of the five positions, which determines the other four fourth parts.

For a volume choose its intersection with W of dimension 4−ρ. Shear its other generators to pure outside coordinates. For two volumes choose intersections U,V with W of dimensions k≥l, allowing an arbitrary tie order. Their projections modulo W span dimension ρ, hence overlap in n=8−ρ−k−l dimensions. Choose a basis adapted to these projections. By shears, take lifts pure outside for the first volume and the unshared projection of the second. The two lifts on the shared directions may differ by elements of W modulo U+V. Only their image subspace is needed by changing the common basis. If this image has dimension j the intersection dimension of the four-spaces is dim(U∩V)+n−j. The checker generates subspaces by increasing least coset representatives.

For the last family choose the intersection H of the eight-dimensional support with W, of dimension 8−ρ. Choose also the intersection of the factor plane with H, of dimension 2−k. The k remaining factors and the other outside generators may be taken pure. Modulo the factor plane the alternating form has six variables, including r=ρ−k outside coordinates. Put the outside block into t pairs, removing mixed terms with those pairs by shears. Its r−2t remaining outside coordinates couple to independent covectors in the fixed part. Enumerate their span, since their basis can be changed freely. Shears remove all fixed quadratic terms involving those covectors. The residual alternating form on a complement is nonsingular. To enumerate such forms recursively, split off a basis covector a, write the form as (a+λ)b+Q with b any nonzero covector in the remaining coordinates, and enumerate λ and nonsingular Q on a complement to b there.

For a nonzero fourth part write rᵢ for its exterior multiplication rank at degree i. On eight coordinates use 2+2r₁+r₂ by the Gram bound. At ρ=2 there are two translates. Round up through the allowed weights below 64. Apply (2) with the two β bounds and the seven rank comparisons for each possible nonzero generator of R.

At ρ=3 first use eight choices of projecting away one outside covector by replacing it by a linear form on W. For each choice sum the bounds on both parallel eight-flats and retain the strongest bounds. For remaining records apply the nine-bit bound 2(1+r₁+r₂) by self-orthogonality of evaluations through degree two. Strengthen each β bound by applying the eight-bit bound, with minimum 16 for nonzero fourth part, on the three inactive hyperplanes and dividing their sum by two. In the implementation the restricted form is stored on nine bits with a dummy coordinate, increasing r₁ by one and r₂ by the original r₁. These increases are removed before using the bound.

| ρ | Light fourth-part records | Positions reaching last comparison | Remaining |
|---:|---:|---:|---:|
|2|5,262,622|33,513|0|
|3|3,398,934|1,301|0|

This finishes the nine phases and hence the uniform rank-six group. To reproduce the checks from this directory, with assertions enabled, run

    python3 check_class0.py
    g++ -O3 -std=c++17 -march=native check_class0.cpp -o /tmp/check_class0
    /tmp/check_class0
