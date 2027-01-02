# Realizing the 692 residues by balanced functions

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Each of the 692 [weight-704 classes](progress704.md) occurs in the Walsh transform of a balanced Boolean function of degree nine on twelve bits.** In every example the transform W is divisible by eight, W/8 has parity equal to the last bit, and W(a,0)/16 modulo two is an affine copy of the listed residue T. Thus even for the 29 final classes, an obstruction must use more than these conditions. All 692 saved examples have peak above 72. None improves on [Dobbertin’s construction](../lower_bound.py).

Run `bash verify_lift704.sh` to reconstruct all 692 truth tables from the [certificates](lift704_words.txt) and verify the claims directly. The [checker](check_lift704.py) computes degree by the binary Möbius transform, counts ones and calculates all 4096 Walsh coefficients. It uses the original four lists as input. The [report](lift704_checks.txt) also records the ranks of the cubic parts in the 29 final cases.

## A construction by disjoint switches

Write the coordinates as eleven bits and one last bit. Translate the given residue so its constant term is zero. In h107 first replace coordinate 3 by its sum with 8, and in h108 replace 0 by its sum with 1, numbering from zero. The precise target used is T(L(a+s)), with L this shear or the identity, and s the translation stored in the certificate. Pair the twelve coordinate indices so that no monomial of this target contains a full pair. The [generator](lift_full704.cpp) finds such a matching for every model.

Start with the quadratic bent function given by the sum of the six pair products. Pick one axis from each pair, including the last bit, to form a coordinate six-flat. On the flat the original function is zero. Replace it there by

    x₁x₂ + x₃x₄ + x₆,

where the axes are in increasing order and x₆ is the last bit. The new restriction is balanced. Its Walsh transform takes values 0 and ±16, with all nonzero entries on the odd half. Removing the old restriction subtracts multiples of 64. Thus the full function is now balanced, with even half divisible by 64 and odd half divisible by 16.

For each nonconstant target monomial of degree k choose an affine flat with the following free coordinates.

* The k axes of the monomial have their paired partners fixed at one.
* Another 3−k complete pairs are free.
* Fix all remaining coordinates to place the flat disjointly from the base six-flat and all previously chosen flats.

Complement the function on this flat. The restriction is affine in the k singleton coordinates, with all their linear coefficients one, plus 3−k independent pair products and a constant. Its sign sum against a character vanishes unless all k specified frequency bits are one. There it has magnitude 2^k times 2^(3−k), or eight. Thus the flip changes W by ±16 on exactly the desired monomial and by zero elsewhere. It preserves balance. For one additional switch use only the last axis as singleton, again with its partner fixed at one, and just one free pair. The change now has magnitude eight exactly on the odd half. This supplies the required parity. All switches are disjoint in the input space, so their changes add. A switch for a cubic monomial has codimension nine, and none has higher codimension.

The independent truth-table check establishes exact degree nine and all Walsh assertions even without using the switch argument. Each row contains the identifier, shift, count of complete switch trials, peak, mask of the base six-flat, six pair masks and then successive free-axis and offset masks of the switched flats. A flat with masks F and b consists of x with all bits outside F matching b. The rows start with the 29 full-dimensional boundary and high models.

## Counterexample search

For the 29 full-dimensional boundary and high models, 48 starts per model and repeated changes to one switch at a time gave **562,287** complete placement trials, including repeats. Each placement preserves the exact residue. The search minimizes the sum of fourth powers of positive excesses over 72, measured in units of eight, retaining the lowest peak seen. The saved peaks were 104 in 14 classes, 112 in ten and 120 in five. The best nonlinearity in this family of trials was 1996. The other 663 models used two starts each to generate certificates.

A [second search](search_full704.cpp) used integer reflections between two constraints. Fix a translated T with T(0)=0 and sample q=T plus a random quadratic or lower word. In the Walsh domain round to the nearest entry in [−72,72] congruent to 16T on the even half or 8 times the sign of q on the odd half, modulo 32. Force the origin to zero. Reflect the current vector across this rounding, transform, assign +1 to the 2048 largest entries and −1 to the rest, then transform back. Add the discrepancy between this actual spectrum and the rounded target to the current vector. Test every resulting balanced function for peak at most 72. Intermediate Boolean functions need not realize the target residue. Across 16 starts of 512 steps per model the smallest peak was 168. The [log](search_full704_checks.txt) records model, number of steps, minimum peak and minimum squared discrepancy separately.

Run `bash verify_lift704.sh search` to regenerate both searches with GNU C++17 and Python 3.11 with NumPy. Both searches are heuristic. No exclusion uses their failure to find a counterexample.
