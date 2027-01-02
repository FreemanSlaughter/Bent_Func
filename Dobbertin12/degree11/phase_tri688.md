# The odd phases of the disjoint triples at weight 688

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Classification](triples688.md) · [Verification](verify_tri688.sh)

**Result.** The 18 disjoint-triples classes of minimum section weight 224 fail the odd-phase tests. There is a uniform extension to heavier words. Write

    T = δ(x)+δ(y)+u[Q(x,y)+Σ zᵢdᵢ(x,y)+Σ z_(ℓ+2j−1) z_(ℓ+2j)]

in the coordinates of the classification. Suppose the weight is at least 688. The same exclusions apply to **every** affine part of Q in the following rows. They do not require the section at u=0 to be minimum.

| Pairs k | Slopes d up to changes of triples and basis | Quadratic terms of Q |
|---:|:---|:---|
|1|none, (1), (9)|arbitrary|
|1|(1,2), (1,10), (9,18)|zero after the reduction below|
|0|(1,2,4), (1,2,12), (1,10,20)|arbitrary|

This extends beyond weight 688 in actual minimum-224 cases. The [weight checks](transfer_tri688.py) exhibit words in the first row with minimum section weight 224 at each of 704, 720, 736, 752, 768, 784, 800, 816, 832, 848 and 880. For example, take d=(1) and Q=1+x₂x₃+x₃y₁+x₂y₂ for weight 704. Only the indicated families at those weights are excluded by this result.

## A transfer principle

A phase test on the following 49 inactive flats uses only the cubic part of T and a lower bound for its weight, given that its first section is δ(x)+δ(y) and that its unused coordinates stay unused.

    u=0,   a·x=1,   b·y=1,        a,b both nonzero.

Indeed fix a reference T₀ with the same cubic part and the same first section. The odd phase is T₀+g modulo affine terms, with g ranging over **all** homogeneous quadratics. This follows from [the common cubic part](../spectral/cubic.md). Use affine automorphisms of T₀ fixing u. These preserve the first section and send the actual T to a word satisfying the same assumptions. Split off quadratic pairs and coupling slopes on unused coordinates, which remain unused by the actual T. Odd-half translations permit quotienting by contractions, as in [the phase calculation at 576](phase576.md). Thus the reference phase list covers all possibilities even if the actual lower terms change.

On any of the 49 flats the actual T vanishes. The [incidence inequalities](high656hi.md) compare the weight of the even correction B there with the costs of the eight parallel odd restrictions. They use the common fourth form K and the phase polars. They require no information about T on the other translates. Every inactive point contributes to at most sixteen of the 49 inequalities. The pair, derivative, period, volume and [moment](moment688.md) bounds depend on the phase or its cubic part. The quotient-bent moment test in earlier computations uses an unused direction common to T and the phase. All budget bounds are monotone in the weight. In particular increasing the weight increases the required even defect and decreases the [pair moment allowance](cubicfactor.md). This permits transfer whenever all cuts of the reference comparison are among the 49 displayed ones.

The [transfer checks](transfer_tri688.py) use these earlier comparisons.

| Target | Reference | Shear by u in x |
|---:|:---|:---|
|3|[672, model 9](high_t672.md)|x₁|
|4|[672, model 10](high_t672.md)|x₁ and x₂|
|17|[656, model t2](high656hi.md) with [its final comparison](finish656.md)|none|
|15, 16|688, model 14|none|

The shear is applied to the reference to compare cubic parts. Equivalently apply it to the target before using the old comparison. For each row the two words differ after the shear by at most quadratic terms, the reference has u as the unique peak normal away from zero, and its complete list of inactive core cuts consists of the 49 displayed flats. Thus its affine symmetries preserve the section u=0.

## Why entire families are covered

The following reduction concerns cubic parts. Terms of degree at most two introduced during it need only vanish at u=0 and use the core coordinates. Translate x and y by multiples of u to clear all internal pairs in Q. A shift of zᵢ by a linear form absorbs the product of dᵢ with that form. Consequently the cross matrix between x and y matters only on the quotient of the x covectors by the projections of the dᵢ, and likewise for y. Indeed the cross terms from dᵢ times any y form give its x projection times that form, plus an internal y term. The latter can again be cleared by translating y by a multiple of u. The argument for the other projection is identical.

The two complementary coordinate spaces admit independent basis changes fixing the projections. The surviving matrix is therefore determined by rank. For k=1 and no slopes the ranks 0 through 3 occur in models 12, 13, 14, 17. For one slope (1) the matrix has size 2 by 3, and models 0–2 give the three ranks. For (9) it has size 2 by 2 and models 3–5 give the three ranks. For the three two-slope lists in the table models 6–8 represent rank zero. For all three lists with k=0 the x projections span the full triple, so no cross terms remain and models 9–11 suffice. This proves the extension from the individual computations.

## Reproducible phase tests

The [preparation](prepare_tri688.py) checks the reference words, rank of the two-form dual to the third divided power, and the 49 cuts. Only checked affine symmetries fixing u are used. On model 7 replace x₂ by x₂+y₁. On 8 replace both x₁,x₂ by x₁+y₁,x₂+y₂. These changes put the two coupling forms first.

Use the [two-block phase cover](high_t672.md), including two unused coordinates in core dimension nine as in [the earlier cover](high640.md). The [generator](gen_tri688.cpp) verifies invariance of the kernel of the projection. On each fibre some stabilizer elements are pure translations. The code checks their linear parts against every basis vector of the fibre, then quotients by the span of their translations and the images of that span under the chosen stabilizer generators. Each such image is available by conjugation. Model 6 uses the [original generator](gen_t672.cpp) without the translation shortcut. In model 8 the new generator also checks the shears zᵢ ↦ zᵢ+u+1 among the symmetry generators and tests their action on each fibre. The resulting affine orbits give a cover. The counts are records, with no claim that they are pairwise inequivalent.

Use the notation and inequalities of [the preceding disjoint-triples test](high_t672.md). At weight at least 688, for each even defect D use

    D ≥ 302+3b/4,   e ≤ floor(S(1024+D/2)/32)−128−4D.

Here b counts inactive B ones, e=3c+4z₁ is the odd cost, and S sums the largest absolute phase Walsh coefficients. For models 9–11 use D≥302 and e≥144. In the other models the dual two-form has rank two. The [Gram bound](upper968.md) gives b≥4 and the [nine-flat comparison](../spectral/cubic.md) gives c≥80. Use D≥306, e≥240. As before the upper bound decreases and is insufficient at D=1000.

The [first pass](screen_tri688.cpp) checks the spectrum, individual floors, the largest and total incidence inequalities, and all [pair charges](high640.md). It reuses the [threshold sums](screen_boundary680.cpp) and tests three of the pair charges early. The [second pass](check_phase_tri688.py) requires e at least three times the [moment floor](moment688.md). It restores all defect steps in the remaining interval, then uses the rank-six and coupled-direction incidence refinements and the common derivative bound from [the previous test](high_t672.md).

## Counts and verification

The last three columns partition the records surviving the pair comparisons. Rows 3, 4, 15, 16 and 17 are covered by transfer and require no new masks.

| Model | Masks | After spectrum | After pairs | Moments | Incidence | Derivative |
|---:|---:|---:|---:|---:|---:|---:|
|0|260,650|222,382|513|218|295|0|
|1|3,058,044|2,654,805|7,333|3,660|3,673|0|
|2|4,385,067|3,856,484|12,928|6,818|6,110|0|
|5|7,862,691|6,927,837|22,227|3,848|18,362|17|
|6|1,743,239|1,741,673|7|2|5|0|
|7|20,414,922|20,403,673|10|2|8|0|
|8|6,752,048|6,750,853|0|0|0|0|
|9|33,488|31,071|26|19|7|0|
|10|1,026,085|956,158|348|212|136|0|
|11|3,657,964|3,422,246|952|363|589|0|
|12|40,333|28,153|181|55|126|0|
|13|674,400|465,853|2,718|1,612|1,106|0|
|14|280,784|193,637|1,128|835|293|0|
|Total|50,189,715|47,654,825|48,371|17,644|30,710|17|

With assertions enabled, NumPy 2 and GNU C++17, run `bash verify_tri688.sh`. The driver compares the classification and [phase counts](phase_tri688_checks.txt) and checks each transfer against its reference. It uses the earlier phase exclusions as lemmas. Run `bash verify_tri688.sh classes` to check just the classification and transfers, or pass selected new model numbers, for example `bash verify_tri688.sh 12 9`. The earlier exclusions used as inputs have separate drivers [at 672](verify_t672.sh) and [at 656](verify_656hi.sh).
