# Dobbertin’s conjecture in twelve variables

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Research notes and finite checks. The general existence question remains open in these notes. The arguments are drafts for mathematical review. The scripts verify the finite calculations only.

## Current results

[New proof guide and verification](degree11/progress712.md) · [Joint spectral bounds](degree11/upper712.md) · [Family rank argument](degree11/family712.md) · [Earlier summary](Progress664.pdf)

* **Degree nine.** The **24** remaining auxiliary weights are **720** and the multiples of eight from **736 through 912**. The last type at 920 is excluded by a [lemma on rank two](degree11/top9_even920.md), confirmed by a referee. Four budget steps of the proof at 656 first rested on a period test with a [bug](degree11/high640.md#erratum-january-2027). They are now excluded by [a linear system over F₂](degree11/linsys656.md), and [verify_finish656.sh](degree11/verify_finish656.sh) passes again with the corrected routine. The [new calculation](degree11/progress712.md) excludes all 16 classes at 712 and all 73 at 728. [Spectral inequalities](degree11/upper712.md) exclude every weight above 920. At 920 only rank two with p=512, D=412, c=100 and b equal to 4 or 8 remains. The [low-section calculation](degree11/lowodd712.md) and [phase comparison](degree11/family712.md) also exclude 2,388 classes across sixteen weights. See the earlier [692-class proof at 704](degree11/progress704.md) and [balanced examples](degree11/lift704.md).
* **Degree eleven.** The correction must [vary along the radical](degree11/fixedrad_end.md). The [balanced exclusion at 584](degree11/end584.md) raises the balanced minimum to **588**. The [biased cases](degree11/status584v.md) still require at least **584**.
* **Degree ten.** Sixteen parity types remain open in the [rank framework](degree10/allranks10.md).
* **From the top down.** [Work in progress](degree11/topdown.md) on the largest open weights. In degree nine the even and odd types at 912 are being attacked. In degree eleven the rank-pair bounds at rank ten drop from 948, 800, and 984 to **844, 800, and 888** at t=992, 1024, and 1056, through the cells (5,0) and (4,1). All of these are confirmed by referees, see the [review page](degree11/reviews.md).
* **Independent checks.** [Referee reports](degree11/reviews.md) on later notes. The exclusion of every fixed radical with w≥600 is confirmed.

The sections below record earlier stages. Statements of open cases in those sections refer to the stage in question.

## Weight 648 in degree nine and the next weights in degree eleven

[Two-page summary](Progress648.pdf) · [LaTeX](Progress648.tex) · [Proof guide, open cases, and verification status](degree11/progress648.md) · [Run the calculations](degree11/verify_progress648.sh)

* In degree nine the [residue weight 648 is impossible](degree11/nine648.md): every cubic of that weight on eleven bits vanishes on an affine hyperplane. At 656 [seven classes with a light section](degree11/progress656lo.md) fail, and among the [five other classes](degree11/class656hi.md) one fails and four leave [728 phase records](degree11/high656hi_survivors.txt). The [corrected comparison](degree11/finish656.md) subsequently excluded all 728. Four of its budget steps in class t3 first rested on the period test whose bug is described in the [erratum at 640](degree11/high640.md#erratum-january-2027), and they are now excluded by [a linear system over F₂](degree11/linsys656.md). A [second-digit bound](degree11/nineup.md) lowers the upper end from 1016 to 1008.
* In degree eleven the fixed-radical weights [584 and 592 are excluded for both biases](degree11/fixedrad_uniform.md), using the [26 classes at 292](degree11/form292.md) and the [61 classes at 296](degree11/form296.md). With a varying radical there are [two classes at 580](degree11/vary580.md) and [three at 584](degree11/vary584v.md). Balanced parity fails for both classes at 580, the first class at 584 fails for every parity weight, and the [second fails for balanced parity](degree11/close584v.md). At this stage the biased cases at 580, the biased cases of the second class at 584, and the third class at 584 were open.
* The [rank-pair linear program](degree11/r10lp.md) now has a generator and a sharper table. No cell closes.
* In degree ten the [framework for all seventeen parity ranks and types](degree10/allranks10.md) is set up, with [first results for hyperbolic rank four](degree10/rank4.md). No new case is excluded.

The guide states which of these pieces have been rerun and which have had a second reader. The sections below record earlier stages.

## Degree nine at 640 and degree eleven at 576

[Two-page summary](Progress640.pdf) · [LaTeX](Progress640.tex) · [Proof guide and recorded checks](degree11/progress640.md) · [Run the calculations](degree11/verify_progress640.sh)

* All **65 cubic classes** at weight 640 fail the Walsh conditions. The [boundary case](degree11/boundary640.md) accounts for eleven of them. The next possible weight of the degree-nine residue is 648. A bug was later found in the period test used in the [pair comparison](degree11/high640.md). With the corrected test the conclusion stands, as its [erratum](degree11/high640.md#erratum-january-2027) explains.
* All **17 quartic classes** at weight 576 fail, including [16 fixed-radical classes](degree11/form288.md) and [one varying-radical class](degree11/vary576.md). The next possible weight of the degree-eleven correction is 580, or 584 if the radical is fixed.

The sections below record earlier stages. Their numerical bounds reflect the stage at which they were written. The [previous guide](degree11/progress624.md) describes the correction to the balanced calculation at 532.

## Five cubic classes and one quartic class

[Two-page summary](Progress624.pdf) · [LaTeX](Progress624.tex) · [Proofs and open cases](degree11/progress624.md) · [Run the checks](degree11/verify_progress624.sh) · [Recorded output](degree11/progress624_checks.txt)

* In degree nine the [five weight-624 classes](degree11/nine624.md) all fail the Walsh conditions. The next possible residue weight is 640.
* In degree eleven the [unique weight-572 quartic](degree11/vary572.md) fails for balanced parity and both biases. The next possible auxiliary weight is 576.
* The [corrected weight-532 calculation](degree11/cells532.md) replaces a faulty decoder and retains the exclusion. Degree ten is unchanged.

## Earlier results at 608, 564 and 568

[Two-page summary](Progress608.pdf) · [LaTeX](Progress608.tex) · [Proofs and open cases](degree11/progress608.md) · [Run the checks](degree11/verify_progress608.sh) · [Recorded output](degree11/progress608_checks.txt)

* In degree nine, all [nine affine classes at weight 608](degree11/nine608.md) are excluded. The next possible residue weight is 624.
* In degree eleven, [weight 564 is impossible](degree11/gap564.md) from the fourth part alone. At 568 the quartic must ignore the radical, and [all five core classes fail the remaining conditions](degree11/biased568.md). The auxiliary weight must now reach 572.
* Degree ten is unchanged. The earlier summaries below retain the bounds known at each stage.

## Earlier bounds at 592 and 560

[Two-page summary](Progress592.pdf) · [LaTeX](Progress592.tex) · [Proofs and open cases](degree11/progress592.md) · [Run the checks](degree11/verify_progress592.sh) · [Recorded output](degree11/progress592_checks.txt)

* In degree nine, both cubic residues at weight 592 are excluded. The next possible weight is 608.
* In degree eleven, both biased cases at weight 560 are excluded. The bound w≥564 now holds for every remaining t.
* Degree ten is unchanged. The earlier summaries below retain the bounds known at each stage.

## Previous exclusions in degrees eleven and nine

[Two-page summary](Progress576.pdf) · [LaTeX](Progress576.tex) · [Proofs and open cases](degree11/progress576.md) · [Run the checks](degree11/verify_progress576.sh) · [Recorded output](degree11/progress576_checks.txt)

* In degree eleven with balanced T, [the unique remaining model at 560](degree11/j8balanced.md) is excluded. The auxiliary weight must be at least 564. Both biased cases still permit 560.
* In degree nine, [all ten residue classes at 576](degree11/progress576.md#degree-nine) are excluded. The next possible weight is 592, with [two classes](degree11/nine632.md).
* The earlier degree-ten cases remain open. Earlier summaries below retain the bounds known at each stage.

## Remaining cases at the previous stage

[Two-page summary](Progress560.pdf) · [LaTeX](Progress560.tex) · [Proofs and open cases](degree11/progress560.md) · [Run the checks](degree11/verify_progress560.sh) · [Recorded output](degree11/progress560_checks.txt)

* Degree nine now requires residue weight 576, 592, 608, 624 or a multiple of eight from 640 to 1016. There are [ten possible cubic residue classes at 576](degree11/nine576.md).
* In degree ten with balanced rank-two parity and quadratic or lower odd phases, [at least three odd polar ranks are six or eight](degree10/balanced_two.md).
* In degree eleven [balanced T forces J to vary along the radical](degree11/bal560.md). At weight 560 only the rank-eight variation remains for balanced T. The two biased values also permit rank-two variation.

## Weights 552 and 556 excluded in degree eleven

[Two-page summary](Weight552.pdf) · [LaTeX](Weight552.tex) · [Proof guide](degree11/weight552.md) · [Run the checks](degree11/verify_552.sh) · [Output](degree11/checks_552.txt)

The necessary lower bound is now **560 for all three parity weights**. At 552 the quartic has exactly two affine classes, both with fixed radical. Neither is compatible with the Walsh conditions. At 556 the prescribed fourth part alone gives an obstruction. At 560 the [varying-radical classification](degree11/vary560.md) leaves two models. Whether either extends to a pair of Walsh halves is unresolved.

## Weight 548 excluded in degree eleven

[Summary](Quartic.pdf) · [LaTeX](Quartic.tex) · [Proof guide](degree11/quartic.md) · [Run the checks](degree11/verify_quartic.sh) · [Output](degree11/quartic_checks.txt)

The unique quartic at 548 is incompatible with the two Walsh halves. This raises the necessary lower bound to **552 for all three parity weights**. The argument covers the biased cases u=384, 512 and 640 and separately excludes t=1024. The twelve-variable conjecture remains open in these notes.

## Earlier reduction at 544 and 548

[Two-page summary](Endpoint.pdf) · [LaTeX](Endpoint.tex) · [Earlier proof guide](degree11/endpoint.md) · [Run the checks](degree11/verify_endpoint.sh) · [Output](degree11/endpoint_checks.txt)

The preceding arguments exclude the remaining u=448 cases at 544, including the decomposable cubic. At 548 they give a [single quartic model](degree11/model548.md) with radical difference of rank six. The [subsequent exclusion](degree11/quartic.md) rules out the model.

## Two weight-512 residues, the varying radical at 544 and elliptic ranks (8,6,2)

[Two-page summary](Models.pdf) · [LaTeX](Models.tex) · [Previous proof guide](degree11/models.md) · [Run the checks](degree11/verify_models.sh) · [Output](degree11/models_checks.txt)

* In degree nine both cubic residues at 512 are excluded, giving 520 ≤ wt T ≤ 1016.
* In degree eleven balanced parity requires w≥548. The earlier reduction at w=544 left only biased cases with u=448. The [case table](degree11/models.md) gives the restrictions on their cubic parts.
* In degree ten the elliptic quadratic triple (8,6,2) is excluded.

The summaries below retain their earlier bounds and case lists.

## Earlier bounds in degrees nine through eleven

[Two-page summary](Next.pdf) · [LaTeX](Next.tex) · [Proof guide](degree11/next.md) · [Verification](degree11/verify_next.sh) · [Output](degree11/next_checks.txt)

* In degree nine the cubic residue T has weight 512 through 1016 and takes both values on every affine hyperplane. This excludes the last weight-448 type and every affine factor of T. At weight 512 just [two residue types](degree11/types512.md) remain.
* In degree eleven all three parity weights require w≥544. At equality J belongs to one varying-radical class. If J is constant along the radical then w≥552.
* In degree ten with rank-two parity and all odd phases quadratic or lower, at least two odd polars must have rank at least six. Seven elliptic rank triples are excluded in the new proofs.

These are necessary conditions. The [proof guide](degree11/next.md) identifies the remaining cases. Earlier summaries below give the status at each stage.

## Excluding the 266 weight-384 profiles and both biased cases at 532

[Two-page summary](Boundary.pdf) · [LaTeX](Boundary.tex) · [Results and proofs](degree11/boundary.md) · [Checks](degree11/verify_boundary.sh) · [Log](degree11/boundary_checks.txt)

The degree-nine case below 512 is reduced to one cubic residue type of weight 448. In degree eleven the first possible rank-ten weight of J rises to 536 for t=992 and t=1056, while the bound for t=1024 stays at 544. At 536 the problem reduces to a single ten-variable quartic class. The unrestricted conjecture remains open.

## Earlier restrictions in degrees nine through eleven

[Two-page summary](ThreeDegrees.pdf) · [Proofs and open cases](degree11/progress.md) · [Checks](degree11/verify_progress.sh) · [Log](degree11/progress_checks.txt)

At that stage balanced T required w≥544 and only five weights remained if J ignored the radical. In degree nine, only weight 384 and one of the two weight-448 forms survived below 512. In degree ten, the balanced and elliptic parity arguments further restrict the quadratic odd phases at polar rank two. The unrestricted problem remains open.

## Previous lower bound at rank ten

[Two-page summary](RankTen.pdf) · [LaTeX](RankTen.tex) · [Proof and dependencies](degree11/ten.md) · [Verification log](degree11/ten_checks.txt) · [First remaining case](degree11/boundary532.md)

In degree eleven let w count Walsh coefficients of magnitude 12, 20, 44 or 52. The new draft excludes w=464, 520 and 528 for every rank-ten parity weight. It also gives upper bounds of 948, 800 and 984 at parity weights 992, 1024 and 1056 respectively. At w=532 a single affine form of J remains. Run `bash degree11/verify_ten.sh` to reproduce the new finite checks. The general rank-ten case is still open.

## Earlier exclusion of rank eight

[Two-page summary](RankEightComplete.pdf) · [LaTeX](RankEightComplete.tex) · [Proof guide](degree11/rank8complete.md) · [Verification log](degree11/lines_checks.txt) · [Remaining cases](degree11/allranks.md)

**The last 51 rank-eight profiles at weight 1088 are excluded in the new draft.** The proof treats 27 profiles where the matrix of J reaches zero and 24 where it misses zero. These cover 97 ordered rows. Together with the earlier reductions, this leaves only polar rank ten at weights 992, 1024 or 1056 in degree eleven. Degree nine with cubic odd phase and parts of degree ten also remain open. Run `bash degree11/verify_lines.sh` for the new finite checks.

## Previous exclusion at weight 1024

[Two-page summary](FullVariation.pdf) · [LaTeX](FullVariation.tex) · [Proof guide](degree11/fullvariation.md) · [Log](degree11/full_checks.txt) · [Input to the final comparison](degree11/open1088.csv)

The full-variation calculation excludes 21 symmetry representatives at weight 1024. Run `bash degree11/verify_full.sh` to check its finite steps.

## Earlier line and plane exclusions

[Summary](Determinant.pdf) · [LaTeX](Determinant.tex) · [Proofs](degree11/determinant.md) · [Verification log](degree11/determinant_checks.txt)

The earlier comparison left 21 symmetry representatives at weight 1024 and 51 projected rank profiles at 1088. Run `bash degree11/verify_determinant.sh` from this directory.

## Previous reductions

[Research summary](Frontier.pdf) · [LaTeX](Frontier.tex) · [Guide and next steps](degree11/frontier.md) · [Verification log](degree11/frontier_checks.txt)

**Every degree-nine candidate must have cubic odd phase.** The new argument uses a [ten-bit quartic weight gap](degree11/quartic10.md), [translation and moment bounds](degree11/phase10.md), and a [splitting obstruction on twelve points](degree11/split10.md). The same gap restricts degree-eleven rank ten.

**At degree-eleven rank eight, three-dimensional matrix variation is excluded at weight 1088.** The [last contradiction](degree11/full1088_end.md) compares a single coefficient on two halves. At weight 1024 the [new guide](degree11/frontier.md) lists one further exclusion and three smaller sets of necessary data. Run `bash degree11/verify_frontier.sh` from this directory.

## Earlier rank-eight results in degree eleven

[Four-page summary](RankEight.pdf) · [LaTeX](RankEight.tex) · [Rank-eight proof guide](degree11/guide8.md) · [Verification log](degree11/eight_checks.txt) · [Remaining weights](degree11/allranks.md)

**The proposed proof excludes weight 960 at polar rank eight.** For balanced functions of degree eleven on twelve bits with nonlinearity at least 2012, that step left five rank and weight combinations. The parity function T is W/8 modulo two on the kernel of W/4 modulo two. At that stage its possible weights were 1024 and 1088 at rank eight, and 992, 1024 and 1056 at rank ten.

**The proposed rank-eight reduction now forces both internal matrices to vary.** The common radical cubic vanishes. At 1088 the [two-flat estimate](degree11/first1088.md) and [simultaneous first differences](degree11/blocks1088.md) exclude the last eight constant-matrix profiles. At 1024 the [small-span argument](degree11/scalar1024.md) excludes polar spans one and zero, completing the constant-matrix case. The [guide](degree11/guide8.md) describes the varying cases that remain. For the subsequent degree-nine exclusion see the new guide above.

For the new finite comparisons run `bash degree11/verify_variation.sh` and compare the [saved output](degree11/variation_checks.txt). The guide lists the earlier checks on which these depend.

## Earlier polar rank bound in degree eleven

[Three-page summary](RankSix.pdf) · [LaTeX](RankSix.tex) · [Rank-six proof guide](degree11/guide6.md) · [Verification log](degree11/six_checks.txt) · [Remaining weights](degree11/allranks.md)

**A balanced degree-eleven function on twelve bits with nonlinearity at least 2012 would have polar rank eight or ten for T.** Here T is the parity of W/8 on the kernel of W/4 modulo two, where W is the unnormalized Walsh transform. The proposed proof excludes rank six at weights 1024 and 1152. Together with the earlier weight-896 proof this would eliminate the entire rank. The rank-eight guide above updates the list of open cases from that report.

This is a computer-assisted argument for review. The finite comparisons are reproducible. Their reduction from the original problem and the remaining analytic steps require independent review.

## Previous rank-two and rank-four results

[Three-page summary](RankReduction.pdf) · [LaTeX](RankReduction.tex) · [Complete proof guide](degree11/guide.md) · [Remaining weights](degree11/allranks.md)

**A balanced degree-eleven function on twelve bits with nonlinearity at least 2012 must have polar rank at least six for T.** The proof draft excludes all nineteen remaining rank-two cubic classes and all four internal cubic types at rank four, weight 1280. The earlier reductions cover the other lower ranks and weights. Here T is W/8 modulo two on the kernel of W/4 modulo two, for the unnormalized Walsh transform W.

At that stage the possible ranks were 6, 8 and 10. Degrees 9 and 10 also remain. The proof is computer-assisted and has not been independently refereed. The logs certify the stated computations to the extent of the checks implemented. The reductions are mathematical arguments in the linked notes.

## Previous cubic reduction

This section records the intermediate cases before the rank-two and rank-four exclusions above.

[Three-page research summary](CubicReduction.pdf) · [LaTeX source](CubicReduction.tex) · [All remaining parity weights](degree11/allranks.md) · [Nineteen cubic representatives](degree11/cubic9.md)

Suppose a balanced degree-eleven Boolean function on twelve bits has nonlinearity at least 2012. Its unnormalized Walsh transform W has peak at most 72. Let T be W/8 modulo two on the kernel of W/4 modulo two, and let t be the weight of T. On the other half of the spectrum let w count Walsh magnitudes 12, 20, 44 or 52. Ranks refer to the polar form of T.

* **Rank two.** The common nine-bit cubic part of the four slices lies in at most **19 of the 348 nonzero equivalence classes**. Four remaining classes require all nine internal variables. Read [the classification and comparison](degree11/cubic9.md), [the rank-six factor proof](degree11/factor6.md) and [the rank-eight factor proof](degree11/factor8.md). The tables give [all orbit sizes](degree11/orbits.txt) and [all minimum weights](degree11/weights.txt).
* **The new interval is 512 ≤ w ≤ 784** in rank two. The full eleven-variable residue J [cannot have an affine factor](degree11/nofactor.md). The two remaining weight-448 cases are covered by [the disjoint-triple calculation](degree11/split6.md) and [the intersecting index plane calculation](degree11/overlap448.md). For the common cubic consisting of disjoint triples, the upper endpoint drops to 640. These results strengthen the [earlier bounds](DegreeEleven.pdf).
* **Balanced rank four is excluded.** Here t=1024. After [the initial reduction](degree11/six.md), the two nonzero cases are excluded by [the decomposable case](degree11/h1.md) and [the five-coordinate case](degree11/h2.md). For the zero cubic, first [bound the variation of the quadratic matrices](degree11/notes2.md), then treat [constant matrices](degree11/const.md) and [one varying coordinate](degree11/vary.md). The proof also uses [the index restriction](degree11/index.md).
* **Rank four now requires t=1280.** Of twelve [seven-bit cubic types](degree11/elliptic4.md), only zero, abc, a(bc+de) and abc+def remain. For the last, the two [quadratic quotient maps](degree11/elliptic_pair.md) must have distinct images and be nonconstant.

## Previous degree-eleven results

[Earlier report](DegreeEleven.pdf) · [LaTeX source](DegreeEleven.tex)

The [rank-two reduction](degree11/ranktwo11.md), [four-slice proof](degree11/quadraticcells.md), [minimum exclusion](degree11/minimum11.md) and [upper bound](degree11/upper11.md) establish the initial interval 384–784. [Weight 768 in rank four](degree11/weight768.md) and [weight 896 in rank six](degree11/radical6.md) are excluded. For the latter see also [the last matrix cases](degree11/finish6.md). The table in the earlier PDF is superseded by the latest report.

## Earlier degree update

[Three-page summary and selected proofs](Progress.pdf) · [LaTeX source](Progress.tex)

Suppose a balanced twelve-bit function has unnormalized Walsh peak at most 72. The following exclusions use no prescribed construction or symmetry. The degree is that of the original Boolean function. Ranks are those of alternating polar forms of auxiliary quadratics on frequency space. All bounds below are necessary conditions.

* **Degree 9, quadratic phase.** Write Y = W/8, and let Y₀,Y₁ be its even and odd halves. The [coupled estimates](spectral/coupled.md) and [first reduction](spectral/degree9.md) force the odd phase q = (Y₁−1)/2 mod 2 to have polar rank ten if q has degree at most two. The [last rank-two exclusion](spectral/rank2.md) now forces T = Y₀/2 mod 2 to vanish. Every coefficient on the even half is divisible by 32. The number of odd-half coefficients with magnitude 24 or 40 lies between [256](spectral/zero.md) and [536](spectral/upper.md), inclusive. The lower bound uses the Kasami–Tokura classification cited in its proof.
* **Degree 9, cubic phase.** If q has degree three, T has weight between 256 and 1016. The odd half contains at least 48 coefficients of magnitude 24 or 40. Read the [cubic estimates](spectral/cubic.md), [minimum-weight exclusion](spectral/minimum.md) and [odd-residue argument](spectral/odd.md) in order. [The weight-256 case](spectral/smallT.md) leaves two possible parameter pairs with phase Walsh magnitudes 0 and 64. Both degree-nine arguments use the [quartic lemma](lift/reduction.md).
* **Degree 10.** The quadratic parity W/8 mod 2 cannot have [weight 1024](degree10/hyperbolic.md). The [weight-3072 argument](degree10/elliptic.md) excludes the case of three quadratic phases all of rank at most four. The other cases remain open.
* **Degree 11.** On the kernel of W/4 mod 2, the restricted parity T₁₁ = W/8 mod 2 [cannot be affine](degree11/linear11.md). If it has rank two, [only weight 1536 survives](degree11/ranktwo11.md). In that case write T₁₁ = x+y+xy and use the normalized X = W(a,0)/4 of the proof. The next residue F = (X−2T₁₁)/4 mod 2 must be genuinely cubic. The [large-rank calculation](degree11/largecells11.md) and [last quadratic case](degree11/uncoupled.md) complete this restriction. The [initial cubic estimates](degree11/cubic11.md) are strengthened in the latest results above.

## Earlier degree bound

[Read the two-page proof](DegreeBound.pdf) or [open the LaTeX source](DegreeBound.tex). Every balanced twelve-variable Boolean function of algebraic degree at most eight has nonlinearity at most 2010. The proof is analytic. In particular, a function attaining 2012 must have degree 9, 10 or 11. Balanced functions have even weight and hence no monomial of degree 12.

The Walsh transform here is unnormalized, with signs (−1)^f. A balanced function must have W(0)=0. Nonlinearity 2012 is equivalent to a maximum absolute coefficient of 72. The construction in lower_bound.py implements Dobbertin’s iteration, starting from x₁x₂+x₃. It verifies nonlinearity 26 at six variables and 2010 at twelve. Its Walsh peak is 76.

## Further results

1. **All eight-dimensional affine modifications.** If a balanced function agrees with any bent function off an affine eight-flat, its nonlinearity is at most 2010. This includes modifications on all lower-dimensional flats. The proofs in [plateau.md](eight-flat/plateau.md) and [nonplateau.md](eight-flat/nonplateau.md) split according to whether the restriction of the original bent sign has Walsh values only 0 and ±64. The latter uses [check_blocking.cpp](eight-flat/check_blocking.cpp). Its output columns are the nonzero point count, span dimension, candidate count, survivor count, and minimum critical-point count (999 when no candidates survive). These counts include equivalent representatives. [Shittu’s flat-modification paper](https://doi.org/10.5281/zenodo.25400268) provides the earlier subspace and small extremal-set cases.

2. **A ten-variable lifting route is impossible.** No ten-variable Boolean function has Walsh magnitudes at most 36 everywhere and at most 4 throughout an affine five-flat. Read [the reduction](lift/reduction.md), then [the rank-two branch](lift/rank2.md) and [the common conclusion](lift/finish.md). The reduction uses the ten-variable balanced upper bound of [Xu and Wang](https://eprint.iacr.org/2026/2797), also reported with an independent proof by [Shittu](https://doi.org/10.5281/zenodo.24546078). This rules out the sufficient condition in [Theorem 6 of the 2-adic spectral preprint](https://isitsolved.com/journal/2611.00524/unrestricted-2-adic-spectral-barriers-for-balanced-boolean). That theorem does not assert that every candidate arises this way.

3. **Symmetric constructions.** [Diagonal multiplicative actions](symmetry/diagonal.md) include all exponents k for the simultaneous maps (x,y) ↦ (ax,a^k y) over the field of order 64. [The 3-spread result](symmetry/spread.md) treats nine slices each independently bent or one point away from bent, with an arbitrary origin slice. Both proofs use short finite checks.

## Reproducing the checks

Use Python 3.10 or newer with NumPy, and g++ with C++17 and 128-bit integer support. Keep assertions enabled. All six suites run offline from the extracted project directory.

1. Run `bash verify.sh` for the construction, lifting, symmetry, blocking-set, earlier spectral, rank-four and low-weight checks. See [the main log](verification.txt).
2. Run `bash degree11/verify_cubics.sh` to regenerate the orbit and minimum-weight tables and check the joint slice comparisons. See [the cubic log](degree11/cubic_checks.txt). This is the more memory-intensive calculation.
3. Run `bash degree11/verify_remainder.sh` for all nineteen remaining rank-two cases. See the [rank-two log](degree11/remainder_checks.txt). This uses the tables regenerated in step 2.
4. Run `bash degree11/verify_four.sh` for the rank-four completion. See the [rank-four log](degree11/four_checks.txt).
5. Run `bash degree11/verify_six.sh` for the two remaining rank-six weights. See the [rank-six log](degree11/six_checks.txt).
6. Run `bash degree11/verify_eight.sh` for the rank-eight comparisons at all three weights. See the [rank-eight log](degree11/eight_checks.txt).

Build the latest summary with `pdflatex RankEightComplete.tex` twice. The earlier reports use the same procedure with their own source filenames.

## Scope

The outstanding question is whether a balanced twelve-variable sign of degree 9, 10 or 11 can have all Walsh values between −72 and 72. A counterexample must differ from every bent function on a set whose affine span has dimension at least nine. The proofs do not establish that such a function exists or that the remaining possibilities are exhaustive constructions. No priority claim is intended.
