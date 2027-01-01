# Degree nine at weight 704

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Previous result](progress688.md) · [Joint census](census704_checks.txt) · [156 remaining models](remaining704.txt) · [Verification](#verification)

## What is proved in this draft

Suppose that a balanced Boolean function on twelve variables of algebraic degree nine has nonlinearity at least 2012. The [cubic reduction](../spectral/cubic.md) gives an auxiliary eleven-bit word T. Its first possible weight after the [688 exclusion](progress688.md) is 704. The original function would have weight 2048.

**At 704 there are exactly 692 affine classes of cubic residues nonconstant on every hyperplane. Necessary conditions exclude 536.** Every remaining class uses at least ten essential coordinates. For a ten-coordinate residue, the odd phase must vary along the remaining period of T even after removal of affine terms.

Weight 704 stays open, as does Dobbertin’s conjecture in twelve variables. No witness has been found. The [known construction](../lower_bound.py) gives 2010. The counts below concern auxiliary residues, and surviving these tests does not establish realizability. The proofs use computer-assisted case analyses and await independent review.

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
|256|2|10|67|135|96|25|335|121|
|272|0|0|0|18|13|2|33|15|
|288|0|0|16|61|23|1|101|19|
|296|0|0|0|0|0|1|1|1|
|304|0|0|0|4|0|0|4|0|
|320|0|0|0|3|1|0|4|0|
|All|5|30|117|272|187|81|692|156|

## Exclusions and reusable arguments

| Disjoint group | Excluded | Proof |
|---|---:|---|
|All [p models](pencil704_models.txt)|149|[Zero nine-flat comparison](pencil704.md)|
|All [t models](triples704_models.txt)|65|[Disjoint-triples comparison](phase_tri704.md)|
|[Boundary](boundary704_models.txt) and [high](high704_models.txt), d≤8|95|[Three or more periods](period704.md)|
|Boundary and high, d=9, no vanishing seven-space for the cubic part|202|[Derivative ranks](rank704.md) and [three-level comparison](flat704.md)|
|Boundary and high, d=9, a vanishing seven-space|19|[Exceptional cases](exceptional704.md) and [small cubic test](flat704.md)|
|High, d=10, zero third divided power|6|[Common period and spectral bounds](common704.md), then [quadratic modifications](even704.md)|
|**Total**|**536**||

Three exclusions apply at **every weight from 704 onward** under their stated hypotheses.

1. If T vanishes on a nine-flat and the three other label polars are nonzero with at least one of rank four or more, the [polar comparison](pencil704.md) applies without enumerating all phases. Four additional zero-polar cases at 704 have a separate argument.
2. No ten-dimensional affine section can be a sum of two disjoint triple indicators. The [uniform proof](phase_tri704.md) covers 55 profiles, including the balanced opposite section at weight 736. It uses 119,132,362 phase masks in the 38 new comparisons. The section need not be lightest.
3. If the cubic part has a nonzero contraction radical, the Walsh coefficients of the phase sign must be divisible by 32. The [odd-spectrum exclusion](common704.md#a-uniform-odd-spectrum-exclusion) allows arbitrary lower terms in T and uses the earlier [integer certificate](nineup.md) with a stronger defect count.

The derivative-rank test is also independent of the lower terms. It bounds the distance of a cubic from **all** quadratics by summing upper bounds on derivative correlations. Its use here combines this distance on a core and on each of its hyperplanes with the cost of large phase Walsh coefficients. The numerical cutoffs in the nine-coordinate application use weight 704.

## What remains

The [remaining list](remaining704.txt) partitions the 156 open cases. P counts the odd magnitudes after dividing the Walsh transform of the phase sign by 32, when integral.

* **18 high models** require a nonconstant coupling to the period and P=512. These have the narrowest phase conditions.
* **109 boundary models** in ten coordinates require a nonconstant coupling and an even spectrum in units of 16. The [all-even comparison](even704.md) would need sharper costs for the lower hyperplane minima here.
* **29 eleven-coordinate models** comprise 27 boundary and two high classes. No direction is a period of the full residue. The radical of the cubic part can still be tested separately.

The 32 remaining degree-nine weights are still 704,712,…,952. The count of open cases is relative to the proofs recorded here. None is asserted to pass all possible necessary tests.

## Verification

Run in this directory with Bash, GNU C++17, Python 3.11 or later and NumPy 2, with assertions enabled. The faster phase drivers use x86-64 with BMI2. The following quick check compares identifiers, totals and stored records. It does not regenerate the searches.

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
|All new disjoint-triples phase runs| `bash verify_tri704.sh` |

The calculations were checked in stages. The disjoint-triples phase jobs ran in batches. The transcript gives their aggregate counts. The scripts verify the finite comparisons, while the accompanying arguments explain why the comparisons cover the cases in question.
