# The last four cubic models at weight 656

**Result.** All 728 quadratic phase masks in [the phase list](high656hi_survivors.txt) fail. Together with the boundary model in [the first phase test](high656hi.md) and [the seven models with lighter sections](progress656lo.md), this excludes **all twelve classes** at 656 in degree nine. This weight is that of the eleven-bit residue T. The original function is balanced on twelve bits.

## Which allowances must be tested?

Use b for the available number of inactive B ones and e for the cap on the total cost of the odd sections. At fixed phase the [incidence test](high656hi.md) compares b against a vector of floors Y(e). For a consecutive run of identical Y the largest b suffices for that test. Its paired e is the **smallest** in the run. A later test depending on e must cover the earlier members too. The [exploratory joint comparison](joint656hi.md) used only the endpoints. We do not use its residual list or its counts.

The [checker](check_finish656.py) reconstructs the absolute Walsh histogram directly from each phase and uses the same budget function as the phase test. For each listed endpoint it walks backwards while Y is unchanged. It restricts to the least listed e and largest listed b for that mask, omitting e≥768 already settled upstream. This covers the original runs even if it includes extra steps beyond the initial pair filter. The 1,231 endpoints give **9,269 steps**. For each step we first apply the two incidence inequalities and the [nonnegative multipliers](finish656.json), checked by integer arithmetic. For b<16 we can also use the period test below. For each mask the rest of the argument uses only the **largest** remaining e.

## One coupled cut

Use the [cuts and projected derivative bound](high640.md). Each cut gives eight parallel eight-flats. On them the odd correction C has degree at most four, weights dᵢ, phase polars Pᵢ and fourth parts

    Fᵢ = K + Gᵢ,      Gᵢ = Γ(Pᵢ),      e ≥ Σᵢ (3dᵢ + 4zᵢ) ≥ 3 Σᵢ dᵢ.

Here Γ is the divided square and K is common to the eight flats. Choose a free direction h whose nonzero coupling slope v is in the span of the cut normals. Then h is in every polar radical. The checker verifies this directly. Thus contraction by h kills every Gᵢ. The derivatives of all eight words have the **same cubic part** H = ιₕK.

The derivative on the ten-bit quotient has weight at least μ, using the projected cubic of T on ker v as in the linked bound. The eight derivative weights on seven-bit quotients sum to this weight. Each is at most dᵢ.

Write R₁,R₂ for the exterior multiplication ranks of a fourth form on linear and quadratic forms. A nonzero fourth part gives weight at least 2+2R₁+R₂ by [support pairing](nine624e.md). By [Kasami–Tokura](cubicfactor.md) the possible nonzero weights below 32 and their top forms are as follows. Juxtaposition denotes exterior product, with independent letters within each row.

| Weight | Fourth part | R₁ | R₂ |
|---:|---|---:|---:|
|16|abcd|4|6|
|24|ab(cd+ef)|6|10|
|28|ab(cd+ef+gh)|6|14|
|28|a(bcd+efg)|7|12|
|30|abcd+efgh|8|12|

The letters here are covectors unrelated to the chosen direction. The ranks follow by multiplication on the standard monomials. Let w(F) be zero for F=0, the indicated weight for a listed rank pair, and otherwise the support bound rounded up to an even weight at least 32. Only necessity is used. Call a nonzero product of independent linear forms a volume.

## When H is nonzero

All eight weights are positive. First suppose dᵢ=16. Then H is a three-volume and Fᵢ is H times a linear form. For each j set D=Gᵢ+Gⱼ=Fᵢ+Fⱼ.

* At dⱼ=16 the difference is zero or a volume.
* If Fⱼ is of two-factor type abω at 24 or 28, h must annihilate both factors. Otherwise take the basis of the plane so only a evaluates to one and choose the remaining covectors to annihilate h by adding a. The contraction bω is then nonsimple. Thus a,b belong to the three-space of H. They divide D, so R₁(D)≤6 and R₂(D)≤14 by the possible ranks of a two-form on the six remaining coordinates.
* For a(bcd+efg) the two volumes can have only one nonzero contraction. If a evaluates to one, projection modulo a gives a sum of independent triples, impossible for a three-volume. If a evaluates to zero and both contractions are nonzero, their sum is a times a rank-four two-form, again impossible. For the disjoint volumes at 30 two nonzero contractions would have disjoint three-spaces. In both cases the contributing volume shares H with Fᵢ. Their sum is zero or a volume, so D is a sum of at most two volumes and R₂(D)≤12.

Use the least allowed weight in each position, defaulting to 32, and minimize the sum over i.

If no weight is 16, two words of weight 24 must have a common factor. For H simple their factor planes lie in the same three-space. Otherwise each contains the unique factor line of H, since H then has the form bω with ω of rank four modulo b. Consequently R₁(D)≤7 for any two such words. If the largest clique for this condition has size m, the sum of weights is at least 24m+28(8−m).

## When H vanishes

Call this the stationary case. Let I be the nonempty set of sections depending on h. Each such derivative is now quadratic or lower on seven bits, so it has weight at least 32. Given section floors wᵢ, a lower bound on the sum of weights is therefore the minimum, over I, of

    Σ_{i outside I} wᵢ + max(μ, Σ_{i in I} max(32,wᵢ)).

If any word is zero we can try K=Gᵢ for each i, with wⱼ=w(K+Gⱼ). We also use the independent [cost bound](nine624e.md) including charges for zeros. Otherwise the labels of weight 16 form a clique for R₂(Gᵢ+Gⱼ)≤12 by subadditivity. For each possible clique size use that many floors 16 and the others 24. This test only needs the number of such labels because the minimum runs over all I.

Where necessary we strengthen the test. For a word depending on h with dᵢ<40, the derivative must have weight 32 by the quadratic weight formula. Its support is an affine five-flat, and the word already contributes 32 points on the six-flat above it. Any further point would lie in a disjoint hyperplane parallel to one of its two defining equations, where a nonzero restriction has weight at least eight. So the word is confined to that six-flat. After factoring out the two affine constraints the remaining function is quadratic or lower and has constant derivative one along h. Its polar has rank at most four since h is in its radical. Consequently Fᵢ is zero, a volume or of the type at 24. Thus on I we can replace 32 by 40 whenever wᵢ>24.

Try the eight K=Gᵢ first. For the other candidates the first minimum above forces at least ℓ labels of weight 16 whenever we use this enumeration, where ℓ is the least count compatible with the cap. If i is the first such label then K=Gᵢ+V with V one of the 11,811 four-volumes on the annihilator of h. These are enumerated by reduced row echelon bases. Discard candidates without ℓ volumes at or after i, and apply the strengthened bound with wⱼ=w(K+Gⱼ). Equal Gᵢ give identical candidate sets, so the first occurrence suffices.

## Two exceptional masks

When b<16 the inactive weight on each eight-flat must vanish, forcing K=0. On cuts of polar ranks at most six the basic charge is 96 per rank-six section and 48 per rank-four section. If less than 36 remains, each rank-six word weighs less than 44 and [ignores its radical](last448.md). Join the resulting pairs along the radicals, with binary sums of the direction vectors. The binary sum R of pair products of distinct phase monomials agrees with C above degree four, so C+R has degree at most four, and C is constant on the joined classes. An earlier version excluded the four steps with b<16 by the period test of [the pair comparison at 640](high640.md). That test joined the points with integer sums where binary sums are needed, see its [erratum](high640.md#erratum-january-2027), and with binary sums the classes have no period. The four steps are instead excluded by [a linear system over F₂](linsys656.md) for the coefficients of C. For each of them the linear five-flat spanned by 1, 2, 8, 128, and 1028 meets every class in an even number of points, so C and C+R both have even weight on it, while R has 13 points on it. The checker calls that note's routine in place of the period test.

This settles the large caps on masks 36292490493952 and 36292624711680 of t3. At the remaining cap 552, some word must have weight below 24, since 8·24·3=576. On cut 13 (zero based), try all K=Gᵢ and K=Gᵢ+V for all 200,787 four-volumes in eight dimensions. The sum of the eight individual cost floors always exceeds 552.

## Verification

[Recorded checks](finish656_checks.txt) · [Driver](check_finish656.py) · [Section tests](finish656.cpp)

Of the 9,269 budget steps, incidence excludes 3,631 and [the linear system](linsys656.md) excludes four, counted as linear in the [transcript](finish656_checks.txt). For the other 5,634 steps we test each mask at its largest surviving cap. The first two comparison columns below count masks settled by the two H cases together, with or without the longer stationary enumeration.

| Model | Masks | Recovered steps | Direct | Stationary enumeration | All volumes |
|---|---:|---:|---:|---:|---:|
|t0|16|81|16|0|0|
|t1|6|42|6|0|0|
|t2|564|8128|431|133|0|
|t3|142|1018|136|4|2|
|Total|728|9269|589|137|2|

Run `bash verify_finish656.sh` for the last stage, or `bash verify_656hi.sh` to regenerate the classification and check all earlier phase inequalities as well. The latter uses the 728-mask file only after reconstructing it exactly. The light-section cases have their own [driver](verify_656lo.sh).
