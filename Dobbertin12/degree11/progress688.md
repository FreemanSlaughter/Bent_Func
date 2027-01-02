# Degree nine and the 89 cubic classes of weight 688

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Previous stage](progress680.md) · [Classification](class688.md) · [Verification](#verification)

## Result

Suppose a balanced Boolean function on twelve variables has algebraic degree nine and nonlinearity at least 2012. In the [degree-nine reduction](../spectral/cubic.md) the weight of its eleven-variable cubic residue T belongs to

$$\{704,712,720,\ldots,952\}.$$

This is a computer-assisted exclusion of weight **688**, reducing the list from 33 to **32 possible weights**. The residue is an auxiliary word. The original balanced function has weight 2048. The [known lower bound](../lower_bound.py) is 2010, and the unrestricted twelve-variable question remains open.

## Proof by cases

The reduction requires T to be nonconstant on every affine hyperplane. The [joint census](census688_checks.txt) gives exactly 89 classes of weight 688 up to affine changes of inputs. The least weight of a hyperplane section is denoted by m. The [classification proof](class688.md) and the following cases exhaust this list.

| Property | m | Classes | Exclusion |
|---|---|---:|---|
| A zero nine-flat | 128, 192, 224 | 22 | [Nine periodic cases](pencil688.md) and [thirteen without a period](class688.md#exclusion-of-the-thirteen-full-dimensional-pencils) |
| Two disjoint triples on a minimum section | 224 | 18 | [Phase comparisons and transfer](phase_tri688.md) |
| A nine-flat of weight 64 | 256, 272 | 36 | [Boundary classification](boundary688.md) and the two comparisons below |
| Maximum possible m | 288 | 13 | [Ten cases with two periods](moment688.md) and [three with one period](h10_688.md) |

For the boundary list, the [two-period calculation](nine688_checks.txt) covers b2–b5, b13–b18 and b31–b35. The same calculation covers n0–n9 from the last row. Across these 25 models, 304,330,831 phase records reduce to 543,274 after the pair tests, 69,431 after the support bound and 109 after deleting a flat. The [last derivative test](moment688.md#final-derivative-test) excludes those 109.

The remaining 21 boundary models use the [phase table](b688_checks.txt) and [phase proof](b688_phase.md). Of 305,204,483 phase records, 16,959 reach the final checks. Model b23 alone accounts for 3,160 of these. Every row with a positive value in the **left** column is followed through in the [list of retained masks](b688_remaining.txt). The [transverse derivative comparison](b619_688.md) excludes 16,919 of these. The [shorter argument for b26](b26_688.md) excludes 15, and the [cubic coefficient comparison for b9](b9_688.md) excludes the last 25.

The record counts measure the calculations. Phase covers may contain repetitions. The count of 89 for the underlying cubic residues is a count of distinct affine classes.

## What extends to other weights

* The [support inequality](moment688.md) bounds the weight of the odd correction from binary ranks of three matrices determined by the phase. A version on the complement of a flat can account separately for a set of forced odd fibers. The [equality test](b688_phase.md#the-last-phase-of-b24) uses linear equations on seventh moments to exclude the last phase for the cubic part of b24 at weight 704.
* For all choices of terms of degree at most two, the [cubic parts of b24 and b25](b688_phase.md) give ceilings **696** and **728**, respectively. These statements are invariant under a change of linear coordinates.
* A [ten-coordinate bound](cap_h10_688.md) gives a ceiling of **840** for the cubic parts of fourteen listed models, with arbitrary lower terms. The proof does not require the residue to keep its original period.
* The [disjoint-triples comparison](phase_tri688.md) excludes specified families at eleven higher weights, including 704. The [thirteen pencil comparisons](class688.md#exclusion-of-the-thirteen-full-dimensional-pencils) transfer at all weights at least 688 if the cubic part and the designated zero nine-flat are preserved. Other classes at those weights remain to be checked.

## Relation to two papers on APN functions

Lukas Kölsch, [*The Walsh Spectrum of the Dobbertin APN Function*](https://arxiv.org/abs/2611.18907), Theorem 2.2, reduces a specific monomial Walsh sum over a degree-five extension to a point count on an elliptic curve. Here the unknown is a balanced Boolean function on twelve bits. Its cubic residue and odd phase carry no prescribed degree-five field action.

Kaimin Cheng and Jie Hu, [*On the APN Property of $x^{2^t-1}$ over $\mathbb{F}_{2^n}$*](https://arxiv.org/abs/2612.01066), Theorems 1.1 and 2.7, use cancellation for Frobenius traces to classify an APN power family in odd extension degree. Applying that technique here would require a family of point counts over extensions and a corresponding cancellation identity. The reduction provides a single binary space. Neither paper is used as a premise of this proof.

## Verification

Run in this directory with Bash, GNU C++17, Python 3.11 or later and NumPy 2, with assertions enabled. The accelerated phase drivers use an x86-64 CPU with BMI2. The complete searches are compute intensive. The short coverage check only checks consistency of the stored records.

| Command | Coverage |
|---|---|
| `python3 check_coverage688.py` | Compare the disjoint lists with all 89 identifiers and check recorded counts |
| `bash verify_class688.sh` | Section bounds, high-section enumeration and joint equivalence census |
| `bash verify_pencil688.sh` and `bash verify_p11_688.sh` | Zero nine-flats, periodic and full-dimensional |
| `bash verify_tri688.sh` | Disjoint triples, including the transfers from previous calculations |
| `bash verify_boundary688.sh` | Boundary classification |
| `bash verify_nine688.sh` | 25 two-period models and direct controls for the moment ranks |
| `bash verify_h10_688.sh` | Three ten-coordinate models with m=288 |
| `bash verify_b688.sh` | Remaining boundary phase covers, quantitative bounds and exact retained records |
| `python3 cap_h10_688.py` | Bounds at higher weights for the cubic parts of fourteen models |
| `bash verify_b619_688.sh`, `python3 check_b26_688.py` and `bash verify_b9_688.sh` | Final checks on retained records |

For a shorter replay of one case use `bash verify_b688.sh 9` followed by `bash verify_b9_688.sh`. The arguments depend on the earlier spectral and low-weight results linked in the proofs. The finite checks do not independently establish those results.
