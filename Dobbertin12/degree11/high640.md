# Fifteen phase calculations at weight 640

We exclude all eleven [boundary classes](boundary640.md) and [disjoint-triples models](triples640.md) 6,9,10,11. The latter have prefix x in the [transcript](high640_checks.txt). The labels in this note refer to the checker output, with monomial masks ordered from the low bit.

## Setup

Use the [degree-nine notation](phase576.md) with the signed Walsh halves Y₀,Y₁. Put r=(−1)^q and take the following expressions modulo two.

    B=(Y₀−2T)/4,   C=(Y₁−r)/4,   b=wt(B on T=0),   c=wt C.

Let z₁ count agreements Y₁=r. By [the same defect calculation as at 624](nine624e.md),

    d₀ even,    d₀≥281+3b/4,    144≤e=3c+4z₁≤S(1024+d₀/2)/32−128−4d₀.

Here S sums the largest absolute sign Walsh coefficients of q. Scan d₀ from 282 through 1000. The bound decreases by Parseval and fails by 1000 even using the full sum by Cauchy–Schwarz. For 1024 magnitudes of 64 and the rest zero with an unused coordinate, also use the [moment comparison](typeii512.md) giving 30b+9e≤6168 as in [the smaller cases](smalltriples640.md). In this case scan even b from 0 through 278 with 3b+e≤796. The checker uses only integer bounds.

The [generator](high640gen.cpp) uses the [phase cover](nine576j.md), with linear parts of actual affine automorphisms of T supplied by the [classification](boundary640.md). Split off independent quadratic pairs on the unused coordinates, then couple the remaining coordinates to a subspace of core slopes. The phase must depend on at least nine bits up to affine terms by Cauchy–Schwarz. In the space of quadratic corrections quotient by products with the slopes and contractions of the cubic top. Use a projection onto selected coefficients as in the [two-stage enumeration](phase608.md). The checker verifies preservation of the kernel for every generator used. It uses products of generators with a fixed seed. Any subgroup suffices, since omission of a symmetry only adds representatives. Orbit paths and inverse paths supply stabilizers. For a fixed projected word, take the affine action on the remaining coordinates. Sums and translations of the phase by affine terms preserve the necessary conditions as in [the phase reduction](phase576.md).

## Comparing the eight parallel sections

The [cuts](high640cuts.cpp) are obtained from independent triples of core normals. Use any with a coset where T vanishes. Adjoin all free directions. Let a be the B weight there and dᵢ the eight C weights. As in [class J](nine576j.md) these restrictions are quartic or lower with fourth parts K and K+Gᵢ, where Gᵢ=Γ(Pᵢ) for the corresponding phase polar. All coordinates for a cut use the same direction basis. Use the [individual costs and zero charges](nine624e.md) to get a floor for a at each e cap. If a tested weight range is empty the first scan uses 999 as an infeasible marker. The later scan may relax an empty range to zero.

For clarity the [pair helper](high640pairs.cpp) uses the following generalization of the same comparisons. Let i,j be the exterior multiplication ranks of D=Gᵤ+Gᵥ on linear and quadratic forms. Compute these by contracting the complementary fourth tensor. For D nonzero require weight at least 2+2i+j. Round up to an even weight in the [allowed list](nine624e.md) with possible second rank at least j. The second-rank ceilings at 16,24,28,30 are 6,10,14,12. From 32 onward use weight minus two, a relaxation of the support bound. Call the resulting floor w, with w=0 for D=0.

* If section u vanishes then the fourth part at v is D. Charge the minimum cost at weights at least w, including the possible dip at 30. Test each choice of the vanishing section.
* Otherwise for positive weights A,B require A+B−AB/128≥w by averaging the sum with all translations. Also require the two second-rank ceilings to sum to at least j. Minimize the charge over pairs. Weights above 64 cannot reduce this minimum, since 32,32 always meets the rank and mean tests at cost at most 208, while 66,16 already costs at least 246. Use [the extra charges](nine624e.md) on rank-eight sections of weight 28 requiring second rank at least 14 and of weight 32 requiring at least 16. In particular the latter bound uses the support inequality to force a linear factor and the two cubic restrictions to force an empty side. Take the strongest of the seven matchings by nonzero label differences.

These bounds give a floor on e. For the remaining caps recompute the vector y of lower bounds on the inactive weights a. With incidence matrix A on the core of dimension d, the counts x of inactive B ones satisfy Ax≥y, 0≤x≤2^(11−d), Σx≤b. Check the largest floor, the sum divided by maximum incidence, then the [integer certificates](high640.json) where needed. Each nonnegative row p satisfies

    p·y − 2^(11−d) Σ max(0,(pA)ᵢ−100000) > 100000 b.

Use the largest b for consecutive identical floor vectors. No optimization package is needed to check the inequalities. The same proof as [at 624](last624e.md) justifies them.

## Radical directions and projected derivatives

For a free bit direction h coupled to a nonzero slope v, the derivative of C on its ten-bit quotient has fourth part vT₃ by the [integer sign expansion](last624e.md). The checker tests nonvanishing when needed. Its minimum weight is 64. Split on v. Both restrictions have degree at most three and their sum has cubic top T₃ restricted to ker v. Thus if this top has support dimension at least five the minimum rises to 96. For a factorless top in six coordinates use 112 and for a factorless top using more than six use 128. This follows from [Kasami–Tokura](cubicfactor.md) on nine bits, or from two positive restrictions each costing at least 64. The checker obtains support dimension by contraction rank and tests factors by exterior multiplication. Use μ for any such lower bound when v is a combination of the cut normals. Then h belongs to every radical in the cut.

First take cuts with all eight ranks six. For e<768 use the floors of [the last 624 comparison](last624e.md). In that notation let H bound the number of small partners when a=16, and m be the largest multiplicity of a radical. Two refinements suffice.

* At a=16 each dᵢ<32 equals 24 and ignores h. Thus for k such words we need c≥24k+max(32(8−k),μ), where k≤H.
* At a=24 it suffices to consider c<224. Some dᵢ≤24, so K is supported on that polar image W. Every fourth part ignores h. Consequently any C section depending on h weighs at least 32, since its derivative on the seven-bit quotient is quadratic or lower. Words with polar image different from W cost at least 28, rising to 40 if they depend on h. Indeed for a dependent word of weight below 40 the derivative has weight 32 by the quadratic weight formula. Its support is an affine five-flat. Above that flat the original word already costs 32. A point outside the preimage would give a disjoint seven-flat of positive weight at least eight. Thus the word has two affine support equations, giving two independent factors of its nonzero fourth part. As in [the two-factor argument](last624e.md), these and the two factors of K force the support of K into the polar image, a contradiction. Relax by allowing m labels at the cheaper rates. With k dependent words among them and i among the rest require

      c≥16(m−k)+28(8−m−i)+max(32k+40i,μ).

For e caps at least 768 the records here have b<16 and e<804. Thus a=0. All eight weights are at least 32 and below 44, so by [rigidity](last448.md) with a dummy bit every section ignores its radical. A coupled common direction contradicts the projected derivative directly. Otherwise join all pairs forced equal on each section of every such cut. For the four exceptional records the resulting classes have periods, that is, translations t with every point in the class of its translate by t. See the erratum below for the counts.

To verify this last contradiction form R as the binary sum of products of unordered distinct monomials in q. The degree-five and higher coefficients of C equal those of R. Indeed the lift Y₁ has degree at most four modulo eight, and r is the product of the integer factors 1−2M. After removing 1−2ΣM, dividing the remaining multiple of four leaves exactly R modulo two in those degrees. Hence a period of C gives a derivative of R of degree at most three. The checker finds a period whose derivative of R has a term of degree at least four in each case.

## Two further rank patterns

For x6 and quadratic mask 334390182281216 there are 72 cuts with seven ranks six and one rank four. At a=0 the weights cost at least 7·32+16=240. When e≥720 the checker finds b<16 and e<756. Every rank-six word then has weight below 44, and the preceding identification test, using only those sections, again gives a period whose derivative of R has degree at least four.

For e<720 require a≥16. At a=16 at most five rank-six weights can fall below 32 by the radical subset test. If the rank-four word is positive then c≥5·24+2·32+16=200. Otherwise K is the volume of the rank-four image, contained in at most two rank-six images by the checked ranks. This costs at least 2·24+5·32=208. Thus a≥24 for e<600. At a=24 at most two rank-six weights can be at most 24 by radical multiplicity, so c≥5·28+2·16+16=188. At a=28 or 30 all seven rank-six words cost at least 24 and the other one at least 16. Thus a≥32 for e<552.

For the two outstanding phases of disjoint-triples model 11, also use cuts with six ranks six and two ranks four. A coupled cut here means one on which some free coupling combination ν vanishes, giving a common radical direction h and a projected derivative weight at least 112 by the same test as above.

On coupled cuts for e≤680 we have a≥16. Indeed c≤226, and for a=0 the six C weights in rank six are at least 32 and the other two at least 16. Thus the first six are at most 34 and the others exactly 16. By rigidity in rank six and the volume form in rank four they all ignore h, impossible.

Call the cut strong when every difference D of divided squares from different ranks satisfies 2+2R₁(D)+R₂(D)≥32. In a strong cut at a=16, any vanishing C word in rank four forces all rank-six weights to be at least 32, by the support pairing bound. Otherwise the rank-four weights are at least 16 and the others at least 24, so c≥176.

* In a strong coupled cut with e≤536, hence c≤178, the a=16 case requires all six weights equal to 24 and both rank-four weights equal to 16. The translation argument makes K and every rank-six C word ignore h. Both remaining fourth parts also ignore h, so their weight-16 words do too.
* At a=24 no C word vanishes by the low-weight forms. Some rank-six weight is at most 24, otherwise c≥200. Thus K has support equal to the corresponding polar image, and all fourth parts ignore h. Every C word of weight below 32 then ignores h since the derivative is quadratic or lower, with minimum 32 on the seven-bit quotient if nonzero. If k words have weight at least 32, then c≥16(8−k)+max(32k,96)≥176. The actual projected derivative lower bound is at least 112 on each coupled cut in these two phases, so c≥16(8−k)+max(32k,112)≥192. Hence a≥28.
* On any other strong cut with largest multiplicity of a rank-six radical at most two, for e<528 we get a≥28. Indeed at a=24 at most two rank-six weights can be at most 24, leaving c≥4·28+4·16=176.

## Three coupled bits

The remaining special comparison is the [simultaneous count on three free bits](fibres640.md) for models 3 and 5. Its hypotheses are checked afresh on the relevant records. The [driver](check_high640.py) retains every budget outside the proved ranges for the section and incidence checks.

The 15 models give 474,057 phase records in this cover. The first spectral test retains 385,096. The incidence and pair comparisons reduce this to 561. The remaining checks use 524 strict integer inequalities in addition to the structural tests. These counts concern phase representatives, which need not be inequivalent.

## Erratum (January 2027)

The routine join of the [checker](check_high640.py) identifies each point of a rank-six section with its translates along the radical of the polar. The polar is written in the direction basis of the cut, so a radical vector is the binary sum of the basis vectors selected by its code. The routine formed an integer sum instead. The two differ when the selected basis vectors overlap, which happens on some cuts of every model. So the earlier classes were joined along wrong translations, and the earlier statements that every point is identified with its translate by mask 2, for the four exceptional records and for x6, are false.

With binary sums the checker finds the following. Here a period is a translation t with every point in the class of its translate by t, and good periods are those for which R+R(x+t) has a monomial of degree at least four.

| Model | Quadratic mask | Cuts | Classes | Periods | Good periods | Least good period |
|---|---:|---:|---:|---:|---:|---:|
|4|18014400757661904|80|64|31|31|4|
|4|18014400757729472|80|64|31|31|4|
|8|563096116527112|48|32|63|63|4|
|8|563115443879944|48|32|63|63|4|
|x6|334390182281216|72|21|7|7|128|

Mask 2 is not a period in any of the five cases. One good period suffices. Indeed C is constant on the classes, so a period t of the classes is a period of C. Since C+R has degree at most four, as shown above, R+R(x+t) would then have degree at most three. So the conclusion at 640 stands, and all fifteen calculations of this note hold with the corrected check. The checker now forms binary sums, asserts that every translation is a nonzero direction of its cut, and runs a known-answer test on a cut whose first two basis vectors 3 and 5 overlap. There a radical code selecting both must give the direction 6, whereas the integer sum gives 8. A separate run with the integer sum restored fails this test. It prints one line for each record above, including whether mask 2 is a period.

## Verification

Run **bash verify_high640.sh** in this directory with NumPy 2 and GNU C++17. It takes about two minutes on one core, and its output is the [transcript](high640_checks.txt). The optional flag **--generate** regenerates the nonnegative multipliers with SciPy and verifies every inequality in integers before writing them.
