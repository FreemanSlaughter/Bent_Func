# Checking the six quartic exclusions

The routine `quartic.check(index, E)` takes a model index and its list of sixteen distinct ten-bit points. It uses only the Python standard library. Coordinates are numbered from the low end. A monomial is encoded by the integer whose set bits specify its variables. In this convention the five hyperbolic pairs have masks 3, 12, 48, 192 and 768.

## Computation

1. Compute the fixed quartic, the trace bit, and the fixed part of the autocorrelation equations using the formulas in the proof. The multiplication by the quadratic sign uses Boolean variables, so overlaps of a pair with a triple contribute to the quartic.
2. For each possible bit $t$, form the binary linear system for the 45 entries of $M$ from the divided square of the quartic and the trace equation. Column elimination either detects inconsistency or returns a particular solution and a basis of the kernel.
3. If the system is consistent, write $M$ in the resulting free parameters. The quartic coefficients are affine in them. At each of the ten coordinate directions and their 45 pairwise sums, the autocorrelation parity is a sum of products of three contracted coefficients. Each product corresponds to one partition of the remaining nine coordinates into three unordered triples. There are $9!/((3!)^3 3!)=280$ such partitions.
4. For each coordinate pair, the discrepancy between the two sides of the autocorrelation equation has degree at most three in the free parameters. If it is one at every parameter vector of weight at most three, then it is identically one. Indeed the constant coefficient is one, and each nonconstant coefficient of degree at most three is the binary sum of the values on all subsets of its index set. Those sums are zero. The routine packs these evaluations into the bits of a Python integer, using bitwise operations for binary sums and products.

## Output

The columns give the model index, $t$, dimension of the solution space, number of parameter vectors tested and masks of constant disagreements. “Inconsistent” means the linear system alone has no solution. Each consistent system fails all five equations listed in its row. One such equation suffices.

```text
 3 0  inconsistent
 3 1  10   176  (3, 12, 48, 192, 768)
 4 0  14   470  (3, 12, 48, 192, 768)
 4 1  14   470  (3, 12, 48, 192, 768)
 9 0  24  2325  (3, 12, 48, 192, 768)
 9 1  inconsistent
10 0  inconsistent
10 1  16   697  (3, 12, 48, 192, 768)
15 0  16   697  (3, 12, 48, 192, 768)
15 1  inconsistent
18 0  inconsistent
18 1  20  1351  (3, 12, 48, 192, 768)
```
