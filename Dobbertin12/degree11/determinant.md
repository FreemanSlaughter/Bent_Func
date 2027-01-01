# Line and plane reductions at polar rank eight

**Subsequent result.** The [weight-1024 proof](fullvariation.md) and the [last weight-1088 exclusions](rank8complete.md) complete the proposed rank-eight exclusion. The counts below describe the earlier stage.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Determinant.pdf) · [Definitions and earlier reductions](guide8.md) · [Verification script](verify_determinant.sh) · [Log](determinant_checks.txt)

The question concerns a balanced twelve-variable Boolean function with Walsh peak at most 72, equivalently nonlinearity at least 2012. The results below are computer-assisted proof drafts in **degree eleven**. The ranks and weights belong to the auxiliary parity word T on eleven bits. They are not parameters of the original truth table.

## Proposed restriction

Let F and J be the next binary residues of the normalized Walsh halves, as defined in [the rank-eight guide](guide8.md). The internal variables are the three coordinates in the radical of the polar of T. The coefficients on their three pair products form the entries of an alternating matrix in each residue. The two matrix functions have the same linear part. Let d denote its rank, so a line has d=1 and a plane has d=2.

| Weight of T | d=1 | d=2 | d=3 |
| --- | --- | --- | --- |
| 1024 | Excluded | Excluded | 74 ordered assignments in 21 symmetry classes |
| 1088 | 51 rank profiles | Excluded | [Excluded earlier](full1088_end.md) |

The [earlier work](guide8.md) excludes constant matrices, weight 960 and nonzero internal cubic terms. Consequently **weight 1024 requires d=3, and weight 1088 requires d=1**. At 1088 F must meet the zero matrix. These lists describe necessary data in different coordinates. Neither list establishes realizability. The overall problem, including [other degrees and rank ten](frontier.md), remains unresolved.

## Route through the proofs

The [earlier determinant contradiction](full1088_end.md) used equality of a particular mixed coefficient across two parallel sections. Here the linear variation has fewer directions. We transport the mixed coefficients of the normalized integer Walsh halves before reducing the signs to separate scalar comparisons. The equalities on each section constrain ranks, the parity of signs and, in the last plane cases, the sign transforms themselves.

1. **1024 on a line.** The [varying free-pair case](uvline.md) is already excluded. When both free-pair coefficients vanish, the [first line comparison](bal_line.md) and [independent case](bal_line_end.md) leave 223 dependent rows. The [lines through zero](detline1024.md) give a minimum comparison of 6270 against 6256 on 95 rows. For [lines missing zero](detline_tail1024.md) the new checker reduces 128 rows to four. The final two use a bound of seven for the absolute Walsh mean on a particular six-flat.
2. **1024 on a plane.** The [free-pair zero case](balplane.md) is already excluded. For varying free-pair coefficients the [earlier 150 assignments](uvrefine.md) reduce to rows 6, 12 and 319. The [new proof](detplane1024.md) excludes all three. On 319, a Walsh estimate over an affine graph forces the sign on its complement to have absolute Fourier sum 3/2 in normalized units. This costs at least 48 with at most eight available.
3. **1088 on a plane.** After the [residual rank-six exclusion](sixplane1088.md), the [coupled comparison](detplane1088.md) starts with 139 profiles where J reaches zero and 12 where it misses. The [first branch](detplane_zero.md) ends with 91 slope tests. The [second branch](detplane_off.md) leaves three rows over two polar tuples. The [last sign estimates](detplane_tail.md) force 248 and 196 more units where only 48 and 16 remain.
4. **1088 on a line.** The [new line comparison](detline1088.md) reduces 400 and 273 projected profiles to 27 and 24. The checker prints 70 and 27 finer rows. The [projection check](check_detline_counts.py) verifies that the 51 keys all belong to the original lists. The next step is to realize the seven scalar projections on a common set of forms. The paired discrepancy and its affine-class correction must come from a single polynomial.
5. **1024 with full variation.** The [new restriction](detthree1024.md) reduces the [prior 228 ordered profiles in 54 classes](bal3.md) to 74 in 21. Restriction to a matrix class leaves an index polar of rank two or four. Rank four has only four symmetry representatives and each has a one-dimensional residual polar span. This is the smaller case to examine first.

## Input to the subsequent comparisons

Download the [21 representatives at weight 1024](open1024.csv) or the [51 profiles at weight 1088](open1088.csv). Each two-digit type gives the half-rank before and after adding the residual polar Q. Import type columns as text to retain leading zeros. In the second table, J offset zero means J reaches zero. The allowance is the difference between 3264 and the smallest comparison cost among detailed rows with the same key. It bounds what can still be charged in that comparison. The [extraction script](determinant_profiles.py) regenerates both files from the verification log.

## Reproduction

Run **bash degree11/verify_determinant.sh** from the project directory, with Python 3.10 or newer and a C++17 compiler supporting the GNU headers. The three parts can also be run separately by giving one of the arguments **lines1088**, **lines1024**, **planes**. The script compiles in a temporary directory, regenerates the inputs and checks the finite steps with assertions enabled. The script output includes intermediate rows whose exclusion is mathematical. In particular the printed rows for the two plane cases and the four hand cases at weight 1024 on a line are addressed in the linked proofs. The archive also contains the earlier verification scripts. Mathematical coverage and hand arguments require independent review.
