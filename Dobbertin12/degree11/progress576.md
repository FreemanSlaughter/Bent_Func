# Two exclusions for Dobbertin’s conjecture in twelve variables

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Progress576.pdf) · [Run the checks](verify_progress576.sh) · [Recorded output](progress576_checks.txt) · [Previous guide](progress560.md)

A balanced twelve-variable Boolean function of nonlinearity at least 2012 would have Walsh peak at most 72. The [known construction](../lower_bound.py) attains 2010. We exclude two previously possible endpoint weights in degrees eleven and nine. **The existence question remains open.** These are computer-assisted proof drafts, conditional on the earlier reductions linked below. The two degrees use different residue words.

## Degree eleven

Use [the rank-ten normalization](allranks.md) with halves X,Z of the signed Walsh transform divided by four. Put T=X/2 modulo two and J=(Z−(−1)^T)/4 modulo two. Let t=wt T and w=wt J. The latter counts Walsh magnitudes 12,20,44,52. In J=B+zL, the coordinate z is the radical direction of the polar of T. The [previous exclusions](progress560.md) together with the new result give

| t | Necessary w, step four | When L=0, step eight | Possible ranks of the polar of L at 560 |
|---:|---:|---:|---:|
|992|560–948|568–648|2,8|
|1024|564–800|none|none|
|1056|560–984|568–680|2,8|

At t=1024 and w=560 only the [rank-eight model](rank8_560.md) remained. The [main argument](j8balanced.md) compares two integer lifts, classifies 207 types of affine seven-flats and scans the allowed low-weight quartics. Two subsidiary arguments cover [the minimum sum correction with V=0](j8minimal.md) and [large V with equal core words](j8heavy.md). This excludes the model for balanced T. The two [varying models](vary560.md) still require treatment for each biased value of t.

## Degree nine

Here Y=W/8 has parity halves Y₀,Y₁. Put T=Y₀/2 modulo two and q=(Y₁−1)/2 modulo two. Their cubic parts coincide and are nonzero. The [previous weight gap](nine544.md), [exclusion at 544](nine544last.md), [divisibility through 632](nine632.md) and the exclusions below leave

    wt T ∈ {592,608,624} ∪ {640,648,…,1016}.

There are [ten affine classes](nine576.md) of possible residue words at 576. The [phase enumeration](phase576.md) treats A–I and the [separate proof for J](nine576j.md) treats the disjoint-triples model. Counts refer to covering lists and can include repetitions.

| Classes | Main obstruction | Proof |
|---|---|---|
| A–E | Directions coupling the odd phase to the section labels. The last seven C records reduce to one phase. | [Derivative comparisons](phase576last.md) |
| F | Incidence of inactive sections eliminates all 399 records passing the first joint cost test. | [Section costs](phase576.md) |
| G,H | The same points must meet constraints from both eight- and nine-dimensional sections. The final 18 H records use both label choices. | [Incidence and derivatives](nine576gh.md) |
| I | Of 5794 spectral records, only 20 reach the common-direction test. | [Common direction](nine576i.md) |
| J | The last 23 records require at least 160 correction points but allow at most 152. | [Pairing sections](nine576j.md) |

The next [two classes at 592](nine632.md) have smallest hyperplane intersections 128 and 224. Neither class is known here to lift to a balanced function. Larger residue weights are open as well.

## Scope and reproduction

Degree ten is unchanged. The [earlier guide](progress560.md) lists the outstanding low-rank patterns, common cubic phases and higher ranks. The [degree bound](../DegreeBound.pdf) rules out degrees through eight, and balance excludes degree twelve.

Run **bash degree11/verify_progress576.sh** from the repository root with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. Keep assertions enabled. Compare standard output with [the recorded run](progress576_checks.txt). The phase generator also writes coverage counts to standard error. The checks rebuild the phase lists and use integer arithmetic to verify the stored inequalities. No optimization package is required. The script checks the new finite steps, including the classification at 576. Earlier results have their own reproduction instructions. The analytic reductions, including the applications of the [Kasami–Tokura classification](cubicfactor.md), still require mathematical review.
