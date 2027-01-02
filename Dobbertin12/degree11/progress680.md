# Degree nine excludes residue weights 680 and 696

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Previous stage](finish672.md) · [Classification and common proof](nine680.md) · [Reproduction guide](#verification)

**Result.** If a balanced Boolean function on twelve variables has algebraic degree nine and nonlinearity at least 2012, its eleven-variable cubic residue T satisfies

$$\operatorname{wt}(T)\in\{688\}\cup\{704,712,\ldots,952\}.$$

This leaves 33 candidate weights, down from 35. The weights refer to the auxiliary word T. The balanced twelve-variable function itself has weight 2048.

**The unrestricted conjecture remains open.** The [known example](../lower_bound.py) has nonlinearity 2010. This work narrows the search for nonlinearity at least 2012, equivalently absolute Walsh peak at most 72. Neither an example meeting that target nor a proof excluding all degrees is known in these notes.

## Which classes were eliminated

The [classification](nine680.md) is up to affine input changes with no affine addition to the output. It counts cubics nonconstant on every hyperplane, before the phase constraints. The column m gives the minimum hyperplane weight.

| Weight | m | Classes | Method |
|---:|---:|---:|---|
|680|224|1|[Common comparison on 49 eight-flats](nine680.md)|
|696|224|3|[Same comparison](nine680.md)|
|696|256|1|[Rank obstruction and two incidence bounds](boundary680.md)|
|696|288|1|[Common fourth parts and compatible cubic terms](net696.md)|

The unique class at 680 has a short representative. Write x,y for triples, z for four bits, u for one bit and δ for the indicator of the zero triple. Then

    T = δ(x)+δ(y)+u(z₁z₂+z₃z₄+(1+x₁)(1+y₁)).

The phase enumeration visits 2,215,742 orbits for this case. The [independent fixed-point count](phase680gen.md) verifies this number. Every representative fails a necessary Walsh or section inequality.

## Results covering several weights

**The [cubic-part comparison](top680.md) also works after arbitrary changes to all terms of degree at most two.** For the four disjoint-triples forms and the four-pair form, it forces the weight to be at most 704. For the boundary form it gives 736. These ceilings apply only to the listed cubic parts and their linear images.

* For every remaining weight congruent to eight modulo sixteen, each hyperplane section of T has weight from 256 through 768. The [disjoint-triples test](nine680.md) handles all nine affected weights from 680 through 808 with four phase lists. Its 20,459,026 representatives include the 680 calculation. This is a family exclusion at the other weights.
* The [section and period argument](high680.md) gives m≤288 at 688. The [rank obstruction](boundary680.md) forces weight at least 696 for a nine-flat of weight 64 when m≥256 and the total weight is eight modulo sixteen.
* Two lower bounds on the inactive correction are [sharp at 680](inactive680.md) and [sharp for the four-pair model at 696](net696inactive.md) under the polynomial conditions alone. The latter calculation supplies the extra constraint needed to eliminate that class.

## Verification

These are computer-assisted research proofs for independent review. They use the earlier [spectral reduction](../spectral/cubic.md), [minimum-weight and section results](nine648.md) and [odd-section bounds](high640.md). In particular the orbit counts and transcript comparisons check the finite calculations. They do not independently verify all earlier mathematical reductions.

Use GNU C++17, Bash, Python 3.11 or later and NumPy 2 on a 64-bit machine. Run from this directory with assertions enabled. The full traversals may take tens of minutes.

| Command | Coverage |
|---|---|
| `bash verify_680.sh classes` | Classifications, supplementary 688 checks and first-moment bound |
| `bash verify_680.sh 680` | Above plus the phase test for weight 680 |
| `bash verify_680.sh` | Above plus the simultaneous disjoint-triples exclusion |
| `bash verify_boundary680.sh` | The 60,313,463 phase records at 696 and m=256 |
| `bash verify_net696.sh` | The 4,472,472 phase records at 696 and m=288 |

For the two full exclusions use the last three commands. The separate cubic-part bounds have a [full replay](verify_top680.sh) and a shorter check of all 783 recorded groups via `bash verify_top680.sh joint`. The next unresolved degree-nine weight is 688. [Degree ten](../degree10/allranks10.md) and the [degree-eleven cases](status584v.md) also remain open.
