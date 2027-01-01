# Weight 672 is excluded in degree nine

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Prior stage](progress672.md) · [Classification](class672.md) · [Reproduce the new comparisons](verify_finish672.sh)

**Result.** Suppose a balanced Boolean function on twelve variables has algebraic degree nine and nonlinearity at least 2012. Then the weight of its eleven-variable cubic residue T must satisfy

$$680\leq \operatorname{wt}(T)\leq 952,\qquad \operatorname{wt}(T)\equiv0\pmod 8.$$

The [previous reduction](progress672.md) left 20 of the 99 affine classes at weight 672. The calculations below exclude all 20. The lower endpoint increases by eight. This eliminates one entire residue weight in the search for a balanced function with Walsh peak at most 72.

**Dobbertin’s conjecture in twelve variables remains open.** The [lower bound](../lower_bound.py) is 2010. There are still 35 candidate weights in the degree-nine interval. The [degree-ten parity types](../degree10/allranks10.md) and [degree-eleven cases](status584v.md) also remain. In degree eleven the balanced correction has weight at least 588, and both biases require at least 584.

## The twenty exclusions

The labels refer to [the pencil list](pencil672_checks.txt) and [the boundary generators](class672_checks.txt). The column m gives the minimum hyperplane section weight. The dimension d counts essential variables of T. The counts for P rows are phase records reaching the final geometric comparisons, with possible repetition among equivalent phases. All rows end with zero surviving records.

| Class | m | d | Last comparison |
|---|---:|---:|---|
| P02 | 192 | 11 | [Walsh support and section bounds](pencil11_672.md) |
| P03 | 192 | 10 | [1,627 records, coupling and volumes](p672ten.md) |
| P04 | 192 | 11 | [7,848 records, volumes](pencil11_672.md) |
| P05 | 192 | 11 | [Walsh support and section bounds](pencil11_672.md) |
| P06 | 192 | 11 | [Walsh support and section bounds](pencil11_672.md) |
| P07 | 192 | 10 | [219 records, coupling](p672ten.md) |
| P08 | 192 | 11 | [4 records, volumes](pencil11_672.md) |
| P15 | 192 | 10 | [877 records, coupling and volumes](p672ten.md) |
| P24 | 192 | 11 | [Walsh support and section bounds](pencil11_672.md) |
| P25 | 192 | 11 | [Walsh support and section bounds](pencil11_672.md) |
| P27 | 192 | 10 | [128 records, coupling](p672ten.md) |
| P28 | 192 | 10 | [21 records, coupling](p672ten.md) |
| P29 | 224 | 11 | [1,484 records, volumes](pencil11_672.md) |
| P30 | 224 | 11 | [10 records, volumes](pencil11_672.md) |
| P31 | 224 | 10 | [202 records, coupling and volumes](p672ten.md) |
| P32 | 224 | 10 | [38 records, coupling](p672ten.md) |
| b21 | 256 | 10 | [17 masks, 219 allowances, cubic compatibility](b21_672.md) |
| b22 | 256 | 10 | [Incidences of affine four-flats](mixed_b672.md) |
| b23 | 256 | 10 | [Unused direction](boundary10_672.md) and [36 final coupled masks](mixed_b672.md) |
| b24 | 256 | 10 | [51 masks, 160 allowances](#checking-every-b24-allowance) |

These rows add 12 exclusions at m=192, four at 224 and four at 256. Together with the prior exclusions the totals at m=128,192,224,256,288 are respectively 5,29,31,30,4.

## Why the tests work across classes

The [spectral reduction](../spectral/cubic.md) attaches an odd phase q to T. They agree in degree three. This leaves a quadratic difference up to affine terms. The [section bounds](phase576.md) give simultaneous upper bounds on the even and odd costs, denoted b and e. Each pair of bounds is an allowance. The proof must exclude every allowance for every phase representative.

For the 16 classes vanishing on a nine-flat, phase enumeration can start with the quadratic restricted to that flat. The ten-dimensional case uses the one free direction. In dimension eleven the four translated Walsh supports give a bound that eliminates most extensions before a full transform. The two covers leave 3,112 and 9,346 records for geometric comparison, respectively.

For the four classes at m=256, the same correction word is measured on many intersecting flats. Its highest coefficients give a weight bound even **after removing any one inactive flat**. The odd sections share a fourth-degree term. This makes their low weights dependent. The b21 argument also checks whether the cubic terms could arise from one global word. The final b24 argument uses two forced zero regions to reduce an exterior-algebra search from 70 coefficients to 15.

## Checking every b24 allowance

The [initial b24 cover](b24_672.md) leaves the [51-record list](b24_masks672.txt). Indices start at zero. The [ledger](coverage_b24_672.tsv) identifies the proof used for each of its 160 pairs.

| Disjoint part | Pairs | Proof |
|---|---:|---|
| All pairs with b cap 33 and e cap 672 | 20 | [Radical span](coupled_b24_672.md) |
| 6, 21, 22, 26, 27 above 611 | 12 | [Coupled cut 1](coupled_b24_672.md) |
| 14, 15, 23, 24, 44, 49, 50 up to 644 | 45 | [Rank-seven pair](edge_b24_672.md) |
| 26, 27 at 582 | 2 | [Forced periods](b24pair672.md) |
| 45 through 48 | 14 | [Two vanishing nine-flats](b24_joint672.md) |
| All remaining pairs | 67 | [Empty joint lists](b24_joint672.md) |

The direct joint test covers 79 pairs. Twelve are already counted in the rank-seven row. The [coverage check](coverage_672.py) verifies the union and identifies every overlap.

## Reproduction and scope

These are computer-assisted research proofs. The scripts check the finite parts. The mathematical reductions, orbit coverage arguments and implementations remain subject to independent review. The calculation builds on the [prior stage](progress672.md), the [Kasami–Tokura classification](cubicfactor.md), and the [fourth-part and derivative comparisons](finish656.md). No publication-priority claim is made.

Run from this directory with GNU C++17, Bash, Python 3.11 or later and NumPy 2 on a 64-bit machine. Keep assertions enabled. The phase covers can take several minutes per group.

| Command | Scope |
|---|---|
| `bash verify_finish672.sh ledger` | Check class counts and b24 coverage only |
| `bash verify_finish672.sh pencils` | All sixteen P rows |
| `bash verify_finish672.sh boundary` | b21, b22 and coupled b23 |
| `bash verify_finish672.sh b24` | Regenerate the 51 records and run all b24 comparisons |
| `bash verify_finish672.sh` | Run all new checks |
| `bash verify_progress672.sh classification` and `bash verify_progress672.sh phases` | Earlier classification, exclusions, b21 input list and unused b23 branch |
