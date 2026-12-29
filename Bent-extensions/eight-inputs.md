# Every quadratic (8,3)-bent map extends quadratically

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

**Theorem (computer-assisted).** For each quadratic binary $(8,3)$-bent function, between 27,584 and 31,936 different four-dimensional spaces of alternating forms extend the space of its three coordinate polars. Both bounds are attained. In particular every such function extends to a quadratic $(8,4)$-bent map.

This is a count of subspaces containing a fixed three-dimensional subspace, before quotienting by input equivalence. Each such space contributes eight choices of the fourth polar, and each polar has a unique representative polynomial with zero affine part. Arbitrary affine parts can be added without affecting bentness.

## Reduction to five finite computations

Write $\mathcal A$ for the 28-dimensional space of alternating matrices of size eight over $\mathbb F_2$. A subspace is admissible if all its nonzero elements are nonsingular. The polar correspondence identifies quadratic bent maps up to addition of affine maps with ordered bases of admissible subspaces. The [two-output proof](two-output.md) shows that we may take the first two polars to be
$$
 A=\begin{pmatrix}0&I\\I&0\end{pmatrix},
 \qquad B=\begin{pmatrix}0&K\\K^t&0\end{pmatrix}
$$
with $K$ one of the five matrices in the table below. We use transposed companions, which amounts to exchanging the two coordinate halves. For the final row both blocks are transposed companions of $q=X^2+X+1$.

Let $P=\langle A,B\rangle$, and work on $E=\mathcal A/P$ of size $L=2^{26}$. Set $f(c)=1$ if all four matrices in the coset $c$ are nonsingular and zero otherwise. In particular $f(0)=0$. Each $c$ with $f(c)=1$ represents one admissible three-space through $P$. For such a $c$, the number of admissible four-spaces through that three-space is
$$
 \nu(c)=\frac{1}{2}\sum_{d\in E} f(d)f(c+d).
$$
Indeed the three nonzero cosets of $P$ in the four-space must be $c,d,c+d$. Switching $d$ with $c+d$ counts that same space twice. Conversely any summand equal to one gives a valid space.

## Results

| Polynomial or block structure for $K$ | Admissible three-spaces through $P$ | Minimum $\nu$ | Maximum $\nu$ |
| --- | ---: | ---: | ---: |
| $X^4+X+1$ | 2,033,152 | 27,584 | 31,936 |
| $X^4+X^3+1$ | 2,033,152 | 27,584 | 31,936 |
| $X^4+X^3+X^2+X+1$ | 2,033,152 | 27,584 | 31,936 |
| $q^2$ | 2,038,272 | 27,584 | 31,936 |
| $q\oplus q$ | 2,050,560 | 27,904 | 31,936 |

Three-spaces in different rows can be equivalent. No count of equivalence classes is asserted.

## Verification

[The counter](count8.cpp) indexes each matrix by its strict upper triangle. Positions $(0,4)$ and $(0,5)$ come first, then the rest of row zero in increasing column order, then the remaining rows in lexicographic order. The first two bits of $A$ and $B$ are independent standard basis vectors. Setting these bits to zero therefore gives a linear section of the quotient. In [the output](count8.txt) a witness labeled $i$ denotes the matrix with bit string $4i$.

In characteristic two the determinant of an alternating binary matrix is the parity of the perfect matchings whose entries are all one. In the determinant expansion, fixed points vanish, a permutation distinct from its inverse cancels with its inverse, and each surviving involution is a perfect matching. The 105 matching monomials are linear in row zero. This allows the counter to group 128 matrices at a time.

For the unnormalized Walsh transform $W$ on $E$, the convolution formula gives
$$
 W((Wf)^2)(c)=2L\nu(c)
$$
at every admissible $c$. The square is pointwise. The first transform has magnitude at most $L$. By Parseval, the sum of squares is at most $L^2=2^{52}$, also bounding intermediate values in the second transform. Signed 64-bit arithmetic suffices. The program checks the divisibilities and directly recounts both extrema in each row by intersecting the two sets of cosets.

[The second check](confirm8.cpp) compares the entire table of $2^{28}$ determinants with Gaussian elimination. It then finds a specific $d$ satisfying both conditions for **each** admissible $c$ without using the transform. Its [output](confirm8.txt) confirms existence for all five types.

~~~bash
set -eo pipefail
g++ -std=c++17 -O3 count8.cpp -o count8
./count8 | diff -u count8.txt -
g++ -std=c++17 -O3 confirm8.cpp -o confirm8
./confirm8 | diff -u confirm8.txt -
~~~

These two checks require a C++17 compiler. Allow about 1 GiB of memory. The companion classification is proved in [the accompanying note](two-output.md).
