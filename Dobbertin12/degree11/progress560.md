# What remains for Dobbertin’s conjecture in twelve variables

**Subsequent result.** The [new exclusions](progress576.md) raise the degree-nine lower bound to 592 and the balanced degree-eleven lower bound to 564.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Progress560.pdf) · [Verification script](verify_progress560.sh) · [Recorded output](progress560_checks.txt) · [Previous guide](weight552.md)

The construction in [lower_bound.py](../lower_bound.py) attains nonlinearity 2010. To prove optimality one must exclude a balanced Boolean function f with Walsh peak at most 72, equivalently nonlinearity at least 2012. Balance makes the nonlinearity even and rules out degree twelve. The [degree bound](../DegreeBound.pdf) excludes degrees through eight. **All three degrees below remain open.** The reductions are computer-assisted proof drafts. Numerical ranges are necessary conditions, and weights refer to different words in different degrees.

## Degree nine

On the even half of Y=W/8 put T=Y/2 modulo two. On the odd half let q=(Y−1)/2 modulo two. Both have the same nonzero cubic part by the [quadratic exclusion](frontier.md). The [previous lower bound](models.md) was 520. We obtain

    wt T ∈ {576,592,608,624} ∪ {640,648,…,1016}.

1. The [fourth-moment gap](nine544.md) leaves only 544 and 576 through 584. At 544 there is one candidate T up to affine equivalence. The odd phase reduces from 899 records to six, counting a covering list.
2. The [unused coordinate](nine544unused.md) is impossible. The [coupled derivative bounds](nine544five.md) and [comparison across opposite sections](nine544mixed.md) exclude four more records. The [last phase](nine544last.md) needs a weight-56 word with exterior multiplication rank at most twenty. The final 1152 tests all give rank 23.
3. A [second hyperplane cut](nine632.md) forces divisibility by sixteen through 632. In particular 600, 616 and 632 are excluded.
4. At 576 there are [ten affine classes](nine576.md) of residue words before testing the coupled spectra. At 592 the [two classes](nine632.md) have smallest hyperplane intersections 128 and 224. These are the next small cases. A proof for unrestricted T must also cover the larger weights.

## Degree ten

Write Q=W/8 modulo two on all twelve bits. Its quadratic part is nonzero. The [hyperbolic parity](../degree10/hyperbolic.md) Q=ab was previously excluded.

* For Q=ab+c, if the four odd phases are quadratic or lower, **at least three polar ranks are six or eight**. The [exceptional tuple](../degree10/balanced1233.md) and the [other two-large-rank cases](../degree10/balanced_two.md) are excluded. If an odd phase is affine, only the following [two rank patterns](../degree10/balanced_aff.md) remain, up to simultaneous reordering. The common fourth part D in that notation vanishes in both.

| Odd ranks | Even ranks |
|---|---|
|0,6,6,6|6,0,0,0|
|0,8,8,8|8,0,0,0|

* For Q=a+b+ab, at least two ranks must be at least six if all three odd phases are quadratic or lower. See the [earlier exclusions](next.md) and [elliptic triple (8,6,2)](models.md). The surviving quadratic triples still need treatment.
* For both parities the common cubic case remains. Parity polars of ranks four and higher require a separate analysis. The two rows above only concern one subcase.

## Degree eleven

Use the [normalization and earlier rank exclusions](allranks.md). The polar of T on eleven bits has rank ten with radical coordinate z. Let t=wt T and let w=wt J count Walsh magnitudes 12,20,44,52. Write J=B+zL. The following table incorporates the [preceding lower bound](weight552.md).

| t | Necessary w, step four | If L=0, step eight | At w=560, possible ranks of pol L |
|---:|---:|---:|---:|
|992|560–948|568–648|2,8|
|1024|560–800|none|8|
|1056|560–984|568–680|2,8|

* At w=560 with L=0, the [ten-bit classification](form280.md) matches 2489501 records with repetitions to three models by verified affine isometries. The [biased comparison](biased560.md) excludes all three for both t=992 and t=1056.
* For t=1024 the [sparse reconstruction](bal560.md) and [correlation obstruction](corr568.md) exclude all three remaining weights with L=0, namely 560,568,576. **The whole fixed-radical case is closed for balanced T.**
* With L nonzero at 560 the [two models](vary560.md) have polar ranks two and eight. The [balanced rank-two proof](j2balanced.md) excludes the first at t=1024. Each of the last two choices has total energy at most 2081360 against a required 2097152. The rank-eight model, the two biased cases of the rank-two model, and the higher weights remain. At larger weights the [rank-sum restriction](r10b54end.md) continues to apply.

## Reproduction and scope

Run **bash degree11/verify_progress560.sh** at the repository root on Linux with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. Keep assertions enabled. The checks use earlier source files from this repository. The dual inequalities use integer arithmetic and need no optimization package. Compare standard output to [the recorded run](progress560_checks.txt). Some class counts are covering counts and include repetitions. The degree-ten rank tables are intermediate data for the written case arguments.

These notes extend the earlier reductions in this repository, using in particular the Kasami–Tokura classification of low-weight Reed–Muller words cited in [the cubic argument](cubicfactor.md). The [degree paper](../DegreeBound.pdf) gives background on Dobbertin’s recursion. The scripts verify finite steps. Correctness of the analytic reductions and earlier lemmas still requires mathematical review. The results concern twelve variables only.
