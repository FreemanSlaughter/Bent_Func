# A Walsh bound on the 6 by 10 rectangle

Let U be the six-point one-set of x₁x₂+x₃x₄ in four bits, and V its ten-point complement. For arbitrary signs on U×V, extended by zero to the eight-space, the sum of the absolute values of the **unnormalized** Walsh coefficients is at most 35136/19 < 1856. Independent affine transformations of the factors and interchanging them preserve this bound.

Here is a small [integer verification](check_rectangle8.py). First transform the six rows on V. A row has sixteen transform entries, all of even magnitude. Assign the following prices to their magnitudes.

| Magnitude | 0 | 2 | 4 | 6 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| Price | 172 | 228 | 456 | 964 | 1572 | 2436 |

For all 1024 possible rows the total price is at most 5856. For each resulting column the sum of the absolute Walsh coefficients on U is at most its total price divided by 19. To check this, the sixteen characters on U and their negatives give the 32 sign patterns with even negative count. Thus the absolute sum is invariant under permutations of the six entries and under even sign changes. It suffices to test each multiset of six magnitudes, either positive or with the first sign changed. These comparisons hold by direct addition. The result follows since 6·5856=35136.
