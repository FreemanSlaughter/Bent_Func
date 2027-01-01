# Completing the switching case at weight 572

Use the [biased notation](b572.md) and the [switching normalization](b572switch.md). We take m=512, R=Q+τ(e), M=v·y+ε(e), with v nonzero. We finish the proof for both n=496 and n=528. Here D+H and K+A+e₁P+H have degree at most two. Throughout, D′ is the restriction of D to M=0. Let j=I−i, the weight of DK on q=M=0. Put r=C−j, and subscript counts by e for individual labels. Inequality (1) becomes

    224r+192d+32i+192W′+Δ ≤ B(n,u).

| n | u=480 | u=512 | u=544 |
|---|---:|---:|---:|
|496|20288|17216|14144|
|528|25152|22080|19008|

## Three estimates

**The spectral loss is at least 1024.** Put N=q(1−M). Expand hat U in products of the frequency bits using the integer characters as in [the digit calculation at 560](b2scan.md). The lift of N modulo four has degree at most six and U≡N−2NF₀ modulo four. In degree eight the product NF₀ has exterior part

    (pol Q + p) p Γ₂(pol Q) = p Γ₃(pol Q),     p=e₁e₂.

This uses the fourth part Γ₂(pol Q+p) of F₀ and p²=0 in the exterior algebra. In four pairs of coordinates on y the complementary two-form has rank eight. The constant term of hat U is divisible by four since wt N=(n+u−512)/2 is divisible by eight and NF₀ has even weight. The linear coefficients are divisible by eight. Modulo sixteen the quadratic part is eight times that complementary two-form, and higher terms vanish. Hence all values are 4 modulo 8, or at least 480 are 8 modulo 16 by quadratic weights. By Parseval,

    Δ = Σ min(|hat U|²,(|hat U|−32)²)/16 ≥ 1024.

**Projection.** On each label the support of K on R=0 spans the eight-space affinely, has zero vector sum and has cardinality Cₑ≥10 by [the Gram calculation](anchor.md). Thus rₑ≥2. When D′ on that label vanishes, rₑ=Cₑ. When its support lies in an f-flat, rₑ≥9−f by projecting along the flat.

**Coordinates.** In the [earlier switching calculation](switch_high.md) the eight-bit words are Q₀(w)=⌈wt w/2⌉ mod 2 and A₀(w)=[wt w≤2 or wt w≥7]. Define the invertible affine change

    w=y+(y₁+y₂)1⁸+(1,1,0,…,0).

Then Q₀(w)=Q and A₀(w)=A+P+Q(1+y₁+y₂), checked on all 256 points. When counting either level the change beyond P is affine there. For R=Q we may add Q times a common affine word to K freely in the tests on C,j and Δ. Indeed it vanishes on R=0 and only modulates U by a character on R=1, where its sign exponent is K+D+L on M=0. The [four-sign calculation](b572switch.md) also shows that independent label sign changes do not affect Δ.

## A nonzero cubic part in y

Suppose the common cubic part of H[e] in y is nonzero. Then **W′≥39**. The lower bound 38 in [the biased comparison](b572.md) could be attained only at three parallel five-flats on the ordinary labels 0,1,3 meeting B there in 16,16,26 points. The [checker](check_cubic572.py) takes every three-space of normals by its increasing greedy basis and all eight offsets. Of 97155 spaces only seven ordered choices of space and offsets meet these intersection counts. The special label contributes at least the affine Gram rank of E₂+B[2]·(H[0]+H[1]+H[3]) since H[2] differs from that sum by an affine word. Each rank is positive.

If D′ retains a cubic term on the seven-bit direction, each label has weight 16 or at least 24 by the cubic gap. At 16 it is a four-flat. Hence every label contributes at least min(192·16+224·5,192·24)=4192. Four such contributions exceed 25152−192·39−1024.

Otherwise the common cubic is s times a nonzero two-form Λ on ker v, where s=v·y. The four D′ polars sum to Λ since substituting s=ε(e) adds ε(e)Λ and the remaining polars are affine in e. Thus at least one label is nonzero. Each nonzero label costs at least 192·32+224·4=7040 since weight 32 means a five-flat and the next weight is at least 48. Each zero costs at least 2240. Two nonzero labels exceed the allowance. With one, weight 48 already costs 192·48+224·2+3·2240>16640. Therefore d=32, Λ has rank two, r≥34 and the table forces n=528,u=480,r≤46.

The common cubic is a product of three independent forms. Apply the [eight-bit switching enumeration](switch_high.md) after the change to w. The nonexceptional cubics cost at least 16 on Q=0 for each of the three zero-D′ labels, impossible. In the remaining orbit take the common cubic to be w₁w₂w₃, and v in the new variables to have mask 1 or 7. Each of those three K sections costs at most 46−20−4=22. The [extended checker](check_cubic572.cpp) raises the previous uniqueness cutoff to 23. Each such section must be A₀+w₁w₂w₃ up to adding Q₀, after removal of a common Q₀ times an affine word.

The fourth section differs from this same word by at most an affine term and a multiple of Q₀ since its quadratic difference is the sum of the other three. A nonzero affine term has at least 64 ones on Q₀=0. After removing at most ten ones of the common word and 32 ones of D′ this leaves at least 22, exceeding 46−30. The D′ five-flat is specified by the three normals of the cubic since v is one normal and the other two give the polar Λ on ker v. Permute the labels to put this section last. The checker tries both masks, all eight five-flats and every odd-weight offset vector ε, imposing only compatibility with the exceptional flat and n=528. Using W′≥39, the minimum excess over 25152 is 2816.

## No cubic part in y, positive d

The four polars of D′ are now affine in e, so if any polar is nonzero then at least two labels have nonzero polars. Thus d≥64. Each nonzero quadratic restriction weighs at least 32 and each nonzero affine restriction weighs at least 64. If d≥96, either at most two labels are nonzero giving r≥20, or three are nonzero with d≥96 and r≥16. In the latter case d=96 forces three five-flats, giving r≥22, and the next possible d is at least 112. Four nonzero labels cost at least 128 in d. These alternatives all fail with W′≥7.

Thus d<96. When W′≥38 the allowance requires r≤20, but with at most two nonzero labels r≥24. Otherwise H=Lα or e₁P+Lα by the small-cost lemma. The D′ polars are now all zero or a pair of zeros and a pair of copies of the restricted polar of P. In the first case the only nonzero section has weight 64 on a six-flat. In the second case both nonzero sections have weight 32 on five-flats by the rank-two weight list. In either case d=64.

For H=Lα only the six-flat is possible. The K[e]+A polars are g+e₁ pol P. Call a polar special when it is pol P or pol(P+Q). At most two of the three labels with D′ zero have special polar. Their three weights sum to at least 40 by the [level minima](b572labels.md), forcing n=528 and u=480. Then they sum to at least 10+10+24=44, giving r≥47 with the six-flat, above the cap of 46.

For H=e₁P+Lα we have W′≥23 and the four K[e]+A polars agree. The bound r≥28 forces n=528,u=480,r≤33. The common polar must be special and all four restrictions are A+P up to adding Q. Indeed any alternative for that polar costs at least 54, from which even a six-flat removes at most 40 points on Q=0 by the rank-four minimum for the restricted polar. With a single six-flat r≥33, leaving at most 1056 for Δ. On M=0,Q=1 the sign exponent equals A₀ plus a label-dependent affine word in w by the coordinate change. The [shift comparison](anchor.md) gives Δ≥3520.

For two five-flats the polar of P on ker v is nonzero, so v is outside the first two coordinates' span. After relabeling the last two labels are the ones with D′ nonzero. Each five-flat is obtained by prescribing y₁,y₂ in M=0 since these span the image of the restricted polar. The [checker](check_tail572.cpp) tries all 252 masks v, all odd offsets and both independent prescriptions of the two bits. With n=528 the 16128 tests have minimum excess 5120.

## No cubic part in y, d=0

The [small-cost switching test](b572switch.md) already settles W′≤37. Take W′≥38. The four y polars of H[e] restrict to the same polar on ker v. At least one of H[0],H[1] vanishes since either nonzero one costs at least 42 by the six-flat count and quadratic weights, and W′≤79 by C≥40. Thus every H[e] polar vanishes on ker v and is a product of v with a linear form, possibly zero.

Write gₑ for the polar of K[e]+A. These four polars are an affine family in e. At least two are special since C≤75 and 10+3·24>75 on Q=0. For u=512 the bound is C≤61, so both Q=0 labels must have weight 10 since the Q=1 labels cost 20 each. For u=544 even C≥80 is impossible. Two special polars must be equal because any difference gᵢ+gⱼ has rank at most four by the preceding paragraph. Hence the four values are constant or occur in two equal pairs.

If all agree, the H polars differ by e₁ pol P. Then H[0]=H[1]=0. Indeed one vanishes and the other has zero polar, so if nonzero it would cost at least 128−46=82. The common-polar scan in [the switching test](b572switch.md) applies since v lies in the plane of P. It allows all affine corrections and gives W′≤51. Now H[3] has polar P. The three other six-flats with that polar cost 56 outside B[3], and weight at least 128 costs at least 62. Thus H[3]=P and H=e₁P+Lα, already excluded.

If the two distinct polar values differ by pol P, a label permutation gives exactly the other polar pattern of that scan. It permits every v, all offsets and all affine corrections. Its maximum allowance forces W′≤22. This argument uses only Δ and the counts before any simultaneous masks are imposed.

It remains to handle a different pair difference. If H[3] has zero polar, pairing label 3 with a zero H label among 0,1 gives difference pol P, impossible. Thus H[3] has nonzero polar and costs at least 22. If H[0] or H[1] is nonzero then W′≥64, forcing u=480 and C≤53. But a nonspecial pair costs at least 48 in addition to 20, impossible. Consequently H[0]=H[1]=0. Denote the polar of H[3] by λ. The pair difference is pol P+λ with λ nonzero and different from pol P.

If u=512, then C≥60 and W′≤39. The Q=0 pair must be special and the Q=1 pair must each have weight 20. We treat this possibility explicitly below.

For u=480 the two nonspecial labels have weights at least 24. Hence C≥68 and W′≤46. In both cases n=528 and the two special labels have the unique minimum 10, since the next weight is at least 54. Permute labels to place them first. For computing Δ the first two exponents K are A+P up to adding Q. The remaining two are A plus a fixed representative of λ and arbitrary independent affine corrections, again up to adding Q. Adding Q on one label only changes a constant sign on the active level.

The [final scan](check_tail572.cpp) takes all 10794 rank-two polars λ different from pol P via their two-dimensional normal spaces, every nonzero v in this space, and every odd ε. Charge W′ at least 38 and at least the smallest outside weight of the four six-flats of polar λ against B[3]. Any other word with this polar has weight at least 128 and already costs at least 62. Try all affine corrections of weights through 30 on Q=0 for u=480 or through 20 on Q=1 for u=512, imposing the budget with Δ≥1024 before computing Δ exactly.

| u | Tests reaching Δ | Least excess |
|---:|---:|---:|
|480|504|3456|
|512|252|5280|

This exhausts m=512. The [verification script](verify_progress624.sh) reproduces the counts, including the two smaller switching tests.
