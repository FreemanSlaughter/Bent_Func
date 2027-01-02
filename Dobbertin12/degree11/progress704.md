# Degree nine at weight 704

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Previous result](progress688.md) · [Joint census](census704_checks.txt) · [Final 29 models](full704.md) · [Verification](#verification)

## What is proved in this draft

Suppose that a balanced Boolean function on twelve variables of algebraic degree nine has nonlinearity at least 2012. The [cubic reduction](../spectral/cubic.md) gives an auxiliary eleven-bit word T. Its first possible weight after the [688 exclusion](progress688.md) is 704. The original function would have weight 2048.

**The computer-assisted argument excludes all 692 admissible affine classes at weight 704.** The [last 29 exclusions](full704.md) cover the 27 boundary models and two high models of full cubic dimension that remained after the [ten-coordinate stage](#the-127-new-exclusions). This raises the lower endpoint of the remaining degree-nine weights to **712**.

Dobbertin’s conjecture in twelve variables remains open. The [known construction](../lower_bound.py) gives nonlinearity 2010. A [constructive search](lift704.md) realizes all 692 residues in balanced degree-nine functions, each with Walsh peak above 72. The exclusions require additional conditions on the Walsh coefficients. The proofs are drafts for independent review.

## Classification

Use equivalence under affine changes of inputs. Let m be the lightest hyperplane weight and d the dimension after removing all translation periods. The [section cuts](nine648.md) at 704 and the fourth moment test at each available gap are replayed in the [joint checker](census704.py). Below m=288 the possible families are the following.

* A [zero nine-flat](pencil704.md) gives 149 classes.
* A [disjoint-triples minimum section](triples704.md) gives 65 classes at m=224.
* For m=256,264,272 the next minimum is 64. The [boundary calculation](boundary704.md) gives 368 classes, none at 264.

For m≥288 the [high-section calculation](high704.md) gives 110 further classes. The joint checker tests all four lists together by [signed Walsh equivalence](equiv672.cpp), verifies degree and weight, and computes d by the rank of the Walsh support. Every representative remains distinct. Each identifier is a lower-case family initial followed by a zero-based row number in the corresponding list. The first number on a model row is d and the rest are squarefree monomial bitmasks, including 0 for a constant term.

| m | d=6 | 7 | 8 | 9 | 10 | 11 | Classes | Open |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|128|1|2|1|1|0|0|5|0|
|192|2|11|17|20|23|22|95|0|
|224|0|7|16|30|31|30|114|0|
|256|2|10|67|135|96|25|335|0|
|272|0|0|0|18|13|2|33|0|
|288|0|0|16|61|23|1|101|0|
|296|0|0|0|0|0|1|1|0|
|304|0|0|0|4|0|0|4|0|
|320|0|0|0|3|1|0|4|0|
|All|5|30|117|272|187|81|692|0|

## Exclusions and reusable arguments

| Disjoint group | Excluded | Proof |
|---|---:|---|
|All [p models](pencil704_models.txt)|149|[Zero nine-flat comparison](pencil704.md)|
|All [t models](triples704_models.txt)|65|[Disjoint-triples comparison](phase_tri704.md)|
|[Boundary](boundary704_models.txt) and [high](high704_models.txt), d≤8|95|[Three or more periods](period704.md)|
|Boundary and high, d=9, no vanishing seven-space for the cubic part|202|[Derivative ranks](rank704.md) and [three-level comparison](flat704.md)|
|Boundary and high, d=9, a vanishing seven-space|19|[Exceptional cases](exceptional704.md) and [small cubic test](flat704.md)|
|High, d=10, zero third divided power|6|[Common period and spectral bounds](common704.md), then [quadratic modifications](even704.md)|
|High, d=10, P=512|18|[Transverse Walsh and spectral inequalities](dc704.md)|
|Boundary, d=10|109|[Small derivatives](dc704.md), [hyperplane factors](factorbound704.md), [large derivatives](cross704.md)|
|Boundary and high, d=11|29|[Moment ranks, dual Walsh comparison and section bounds](full704.md)|
|**Total**|**692**||

The following four restrictions apply at **every weight from 704 onward** under their stated hypotheses.

1. If T vanishes on a nine-flat and the three other label polars are nonzero with at least one of rank four or more, the [polar comparison](pencil704.md) applies without enumerating all phases. Four additional zero-polar cases at 704 have a separate argument.
2. No ten-dimensional affine section can be a sum of two disjoint triple indicators. The [uniform proof](phase_tri704.md) covers 55 profiles, including the balanced opposite section at weight 736. It uses 119,132,362 phase masks in the 38 new comparisons. The section need not be lightest.
3. If the cubic part has a nonzero contraction radical, the Walsh coefficients of the phase sign must be divisible by 32. The [odd-spectrum exclusion](common704.md#a-uniform-odd-spectrum-exclusion) allows arbitrary lower terms in T and uses the earlier [integer certificate](nineup.md) with a stronger defect count.
4. If T uses exactly ten essential coordinates and the phase couples to its period, the lighter of ΔₜB and ΔₜB+T must have weight below 256 on the ten-bit quotient. The [proof](smallcross704.md) treats even the two smallest cubic section types. At 704 the [distance bound](dc704.md) already rules out those types.

The derivative-rank test is also independent of the lower terms. It bounds the distance of a cubic from **all** quadratics by summing upper bounds on derivative correlations. Its use here combines this distance on a core and on each of its hyperplanes with the cost of large phase Walsh coefficients. The numerical cutoffs in the nine-coordinate application use weight 704.

## The 127 new exclusions

The starting point is the [common-period calculation](common704.md). Each residue in this step has a period t. Write the phase as p(x)+tλ(x) modulo affine terms. The previous proof excludes λ=0 and ensures divisibility by 32 of all Walsh coefficients of the phase sign. Let P count the odd quotients. Use the [defects and correction words](phase576.md) and write U for the lighter of ΔₜB and ΔₜB+T on the ten-bit quotient, V=ΔₜC. Then V=U+σp+Q for one of the two affine choices σ=λ+ε, with Q of degree at most two.

**18 high models.** The [earlier comparison](even704.md) leaves only P=512. Exactly one of the two phase sections has 256 odd Walsh coefficients in units of 16, while the other section has none. Comparing the two sections separately gives the [bound](dc704.md) 56D+45c≤27776. The earlier floor c≥160 forces D≤366 and wt U≤252. A transverse correlation and the two stronger inequalities for the separate sections then exclude every possible U. The final rank-six comparison requires 3090≤3088.

**109 boundary models.** The same [transverse comparison](dc704.md) excludes weights below 192. For weights 192, 224 and 240 the [factor argument](factorbound704.md) uses three words with the same cubic part to bound the Walsh sum on a phase section. The 111,507 directions give 130 distinct parameter lists after the odd directions are removed and duplicates are merged. Counting a quadratic pair as two extra coordinates is important. The [five-coordinate refinement](factorbound704.md#a-five-coordinate-refinement) deals with 18 comparisons that need a separate argument. They are parameter tests within the boundary family, distinct from the 18 high models.

Finally, if both derivatives weigh at least 256, the [two-section argument](twovol704.md) forces V to vanish on at least one level. Switching the choice of derivative shows that every transverse quadratic difference of the other derivative must have rank at least six. Summing its cross-correlations bounds the product of the two section sign sums by 32768. The [consequences](cross704.md) contradict the verified distance of at least 96 from quadratics on every hyperplane. This completes the proof for all 109 models.

## The final 29 exclusions

The [last list](full704_models.txt) contains 27 boundary and two high models. Each has an injective cubic contraction map. A [minimum nine-flat bound](ff704.md) gives an additional cost of at least 16 for every boundary model. On the other side, a [dual Walsh inequality](dual_fl704.md) adds pointwise transform constraints to the earlier spectral and moment tests. The [complete comparison](full704.md) covers 693,739,061 quadratic masks in 28 runs. The [table](full704_bounds.txt) records the two independently calculated defect thresholds for every model.

For 20 of these models, represented by 19 runs, the same cubic parts are excluded at every weight from 704 onward with **arbitrary lower terms**. The [higher-weight comparisons](full704.md#other-weights) give sufficient thresholds between 752 and 792 for the other nine. These results do not classify the cubic parts that first occur at later weights.

## What remains

The 31 possible degree-nine residue weights left by these arguments are 712,720,…,952. The [degree-ten and degree-eleven cases](../README.md#current-results) remain separate. None of the remaining weights is asserted to be attainable.

## Verification

Run in this directory with Bash, GNU C++17, Python 3.11 or later and NumPy 2, with assertions enabled. The faster phase drivers use x86-64 with BMI2 and AVX2. The quick check compares identifiers, totals and stored records and reconstructs all 692 Boolean functions. It does not regenerate the searches.

    bash verify704.sh quick

For a full replay of the new calculations run `bash verify704.sh`. The large phase computations are expensive. The earlier inputs they cite retain their own verification scripts. The [driver](verify704.sh) also lists the independent commands in order.

| Step | Command |
|---|---|
|Joint classification using the four stored lists| `bash verify_class704.sh` |
|Classification and proof for zero nine-flats| `bash verify_pencil704.sh` |
|Classification for disjoint triples, without the phase rerun| `bash verify_tri704.sh classes` |
|Boundary and high-section lists| `bash verify_boundary704.sh`, `bash verify_high704.sh` |
|At least three periods| `bash verify_period704.sh` |
|Two periods| `bash verify_rank704.sh`, the [six-flat check](flat704.md), `bash verify_exceptional704.sh` |
|One period and the all-weight odd-spectrum result| `bash verify_common704.sh`, `bash verify_even704.sh` |
|All 127 new exclusions, starting from the earlier lists and proofs| `bash verify_ten704.sh` |
|Final 29 models, including the higher-weight checks| `bash verify_full704.sh` |
|Reconstruct and check the 692 functions| `bash verify_lift704.sh` |
|Optional replay of both counterexample searches| `bash verify_lift704.sh search` |
|All disjoint-triples phase runs| `bash verify_tri704.sh` |

The calculations were checked in stages. The disjoint-triples and full-dimensional phase jobs ran in batches. The transcript gives their aggregate counts. The scripts verify the finite comparisons, while the accompanying arguments explain why the comparisons cover the cases in question.
