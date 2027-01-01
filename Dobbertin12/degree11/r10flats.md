# Two intersection calculations on ten bits

Use the normal forms in the [classification](form10.md). The three rows refer to w=464,520,528 and B has weight w/2. In the respective coordinate blocks use p(x)=⌈wt(x)/2⌉ and take B to indicate m equal to 0 or 3 modulo four, with

    m = p(x₁₀) − 1,
    m = p(x₆) + p(y₂) + p(z₂) − 2,
    m = p(x₄) + p(y₄) − p(z₂).

The subscripts denote block lengths. Only the support of B matters for these affine-invariant comparisons.

## Six-flats

| w | Maximum intersection | Number attaining it |
|---:|---:|---:|
| 464 | 42 | 792 |
| 520 | 56 | 1 |
| 528 | 50 | 20 |

The [six-flat checker](check_six10.cpp) lists all 53,743,987 four-dimensional subspaces of the dual ten-space. Use a row-reduced basis with each pivot the most significant bit of its row. Entries below that pivot in significance and outside the four pivot positions are free. For basis vectors aᵢ let a(v) be their linear combination with coefficients v. Write H for the unnormalized Walsh transform of the indicator B. For each choice b of the four right hand sides the cardinality is

    (1/16) Σᵥ H(a(v)) (−1)^(b·v).

This follows by expanding the indicator of the four equations in characters. If the sum of absolute values cannot reach sixteen times the current maximum we omit that subspace. Otherwise the four-bit transform tests every coset, including all ties. To recover every flat with at most 22 points outside B for w=520 or at most 18 for w=528, the checker lowers the pruning threshold to include the entire indicated range.

| w | Number of points outside B | Number of six-flats |
|---:|---:|---:|
| 520 | 8 | 1 |
| 520 | 16 | 42 |
| 520 | 18 | 42 |
| 520 | 22 | 560 |
| 528 | 14 | 20 |
| 528 | 16 | 25 |

The six-flat checker accepts an optional filename for writing this list of 690 flats. Each line gives w, the number of points outside B, the four defining masks and the four-bit right hand side, with the first mask paired with the least significant bit. The first coordinate block uses the least significant bits.

## Symmetric differences

The maximum intersection of B with the symmetric difference of two six-flats meeting in a four-flat is **60, 74 or 76** at w=464,520 or 528 respectively. Thus at least 36, 22 or 20 points of the symmetric difference lie outside B. Their affine span has dimension eight. Inside it the two flats have four independent normal forms taken together, so their symmetric difference is the support of a rank-four quadratic of weight 96. Conversely any such quadratic is a sum of two products of independent affine forms in a basis of its four-dimensional polar image. Indeed nonzero bias forces dependence only on those four coordinates, and the weight selects the constant after completing the products.

The [second checker](check_xor10.cpp) enumerates the ambient eight-flats up to permutations within each coordinate block, preserving B. For the two independent defining equations record in each block the counts of columns of each kind 10,01,11,00. At least two nonzero kinds occur overall. A basis change permits ordering the three nonzero kinds by decreasing total count. Try all four right hand sides. This gives a complete list with possible repetitions. Eliminate pivots starting with the least significant bit. Sorting the solutions by their ten-bit integer values therefore lists the free coordinates in increasing order, since every pivot depends only on higher bits.

Within a section, let H now be the transform of its indicator on the eight free bits. Enumerate the 200,787 four-dimensional spaces of quotient characters as in the first check. Each of the 448 quadratic words of weight six on four bits gives a four-bit transform G with constant entry six and all other magnitudes two. The required intersection for that choice is

    (1/16) Σᵥ H(a(v)) G(v).

The same absolute value bound permits omitting a direction if it cannot improve the maximum. An entire section may be omitted if even its total weight does not exceed the current record.
