# Weight 680 and a common exclusion at nine weights

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Previous result](finish672.md) · [Section cuts](high680.md) · [Phase orbits](phase680gen.md) · [Reproduction](verify_680.sh)

**Theorem.** In the [degree-nine reduction](../spectral/cubic.md) for a balanced Boolean function on twelve variables of nonlinearity at least 2012, let T be the eleven-variable cubic residue. Its weight cannot be 680. More generally, whenever its weight is eight modulo sixteen, **every ten-dimensional affine section has weight between 256 and 768**, inclusive.

The computation below excludes the disjoint-triples section at all nine possible weights above 664 at once. It does not exclude every section type at those weights. Together with the earlier [exclusions through 672](finish672.md) it raises the lower endpoint to 688.

## The classification before testing the phase

At 680 there is exactly one affine class of cubics nonconstant on every hyperplane. At 696 there are exactly five. Equivalence uses affine changes of the eleven inputs only. The following table gives all classes, with m denoting minimum hyperplane weight.

| Weight | m | Representative |
|---:|---:|---|
|680|224|T₁ with L=1+x₁+y₁|
|696|224|T₁ with L=x₁|
|696|224|T₂ with L=x₂+y₁|
|696|224|T₃ with L=1|
|696|256|[The single nine-flat model](boundary680.md)|
|696|288|[Four pairs](high680.md)|

The [section calculation](check_680.py) checks the initial cuts of [the 648 proof](nine648.md) for both weights. For m below 288 the only possibilities are disjoint triples at 224 or a nine-flat of weight 64 at m=256. For the latter, [subadditivity of the three polar ranks](boundary680.md) forces weight at least 696 and gives a unique model at equality. The [higher-section argument](high680.md) treats all m≥288 and also proves m≤288 at weight 688.

## A disjoint-triples section

Suppose a ten-bit section has weight below 256. By [Kasami–Tokura](cubicfactor.md), it has an affine factor or is a sum of two disjoint triples. This also allows the zero section in the first case. An affine factor gives a zero nine-flat. On its four parallel translates all words are then quadratic or lower because their cubic parts agree. Each weight is divisible by sixteen, impossible here.

In the remaining case let δ be the indicator of a zero triple and set A=δ(x)+δ(y). Take u=0 as the section that carries A, with four further variables z. At u=1 the section differs by a quadratic or lower word and has sign sum 1472−2w, where w is the weight of T. This is 16 modulo 32. The polar rank on z must be four. Indeed with no split pair the sum would be sixteen times a sum on at least two free triple coordinates, hence a multiple of 32. With one pair it would be eight times a cubic sum on at least four bits, also a multiple of 32. This is the [section-sum formula](nine648.md).

Complete the two pairs by translating z by affine functions of x,y. Translate x,y on u=1 by constants to remove all internal quadratic pairs on the respective triples, using the three independent contractions on each. The translations extend to shears of the whole space. Independent linear changes on x and y diagonalize the remaining cross matrix. Thus for k=0,1,2,3 the models are

    Tₖ = A + u(Q + Mₖ + L),      Q=z₁z₂+z₃z₄,     Mₖ=Σ_{i=1}^k xᵢyᵢ,

where L is affine on x,y. If s is the sign sum of A+Mₖ+L on six bits, then w=736−2s. Enumerating the 128 affine words gives the table.

| k | Possible weights | Linear masks at s=28 | Linear masks at s=20 |
|---:|---|---|---|
|0|664, 712, 728, 744, 760, 808|none|none|
|1|680, 696, 712, 728, 744, 760, 776, 792|9|1, 8|
|2|696, 712, 728, 744, 760, 776|none|10, 17, 27|
|3|696, 712, 728, 744, 760, 776|none|0|

Masks use x₁,x₂,x₃,y₁,y₂,y₃ from low bit to high. The constant is forced by positivity. The rank-one choices at 696 differ by interchange. At rank two the two nonzero linear terms form a vector and covector with zero pairing on a two-space. Simultaneous inverse-transpose changes act transitively on these three choices. At 696 the three ranks have respectively 6, 4 and 0 Walsh magnitudes of 240. This separates the classes. The [checker](check_680.py) verifies all the claimed minima, including the peak 464 for the weight-680 model. All representatives in the classification have nonzero Walsh coefficients everywhere. The section minima also guarantee nonconstancy on every hyperplane, since w−m<1024.

## One phase test per rank

The [four phase lists](phase680gen.md) cover the whole family. For fixed k the cubic part does not depend on L. Thus we may take **one reference word** and run through its quadratic modifications, modulo affine summands and the stated symmetries. Our reference takes L=1+x₁+y₁ at k=1 and L=0 otherwise. It need not itself have the weight used for the inequalities. Coordinate changes may move L, but preserve the family, the actual weight and the cuts below. The program uses the reference word to generate phase polars and spectra only.

Let D be the even defect, and use the [notation for corrections B,C and costs b,c,e](phase576.md). The third divided power of the cubic part is the product of the two disjoint triple tops, u, and the two-form Q. Every other candidate product of three triples repeats a coordinate. Its dual has rank four. The [Gram estimate](upper968.md) gives b≥6 and the [nine-flat estimate](../spectral/cubic.md) gives c≥80.

For any lower bound w₀ on the actual weight, every solution must satisfy

    D even,    D ≥ 1 + 7w₀/16 + 3·6/4,
    b ≤ floor((4D−4−7w₀/4)/3),
    240 ≤ e ≤ floor(S(1024+D/2)/32)−128−4D.

Here S(j) sums the j largest absolute Walsh coefficients of the phase sign. The upper bound on e decreases by Parseval and is below 240 by D=1000 even using the full absolute sum. For k=1 use w₀=680 and D≥304. For all other k use w₀=696 and D≥310, since the only smaller applicable weight there, 664, was [already excluded](nine664.md). The same argument at one fixed w₀ covers every larger weight in the row.

For each pair of nonzero three-bit masks a,b′, use the inactive eight-flat

    u=0,    a·x=1,    b′·y=1.

The 49 flats are independent of L. A point lies on at most sixteen, since each nonzero triple satisfies four of the seven tests. On a flat and its translates use the [individual and pair bounds](high640.md). In detail, the eight phase polars determine a floor for the inactive B weight on that flat at each e cap. The maximum floor must be at most the b cap and the sum must be at most sixteen times that cap. For each mask passing this test retain the largest admissible e cap. Every cut's lower bound from the eight odd words, obtained by checking a possible zero word and the seven pairings, must fit this cap. The pair test uses no knowledge of L or the active values of T.

| k | Orbit representatives | Spectral | Incidence | Pair tests |
|---:|---:|---:|---:|---:|
|0|66,840|66,722|41,952|0|
|1|2,215,742|2,215,331|1,776,029|0|
|2|11,746,768|11,745,466|8,481,507|0|
|3|6,429,676|6,429,263|4,724,982|0|

This rules out every section of weight below 256. A section of weight above 768 would give one below 256 in the complement. That complement also has weight eight modulo sixteen, so the same structural calculation would give 2048−w≤808, contradicting [w≤952](finish672.md). This proves the theorem. A separate [first-moment estimate](inactive680.md) improves b≥6 to b≥22 at 680 and b≥24 at the other positive cross ranks. The phase table does not rely on that improvement.

## Verification

Run with GNU C++17, Bash, Python 3.11 or later and NumPy 2. Keep assertions enabled.

* `bash verify_680.sh classes` checks the section classification at 680 and 696, the extra cuts at 688 and the first-moment bounds.
* `bash verify_680.sh 680` adds the orbit count and the phase comparison needed for weight 680.
* `bash verify_680.sh` checks all the above and all four phase rows. The two largest rows can each take several minutes.
* `bash verify_phase680gen.sh` separately reproduces just the orbit traversals and the independent Burnside counts.

The [original screen](screen_t672.cpp) now accepts the lower weight as a second argument. Its default and the older ten-bit branch retain the weight-672 formulas.
