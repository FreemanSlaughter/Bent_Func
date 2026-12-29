# What affine-fiber parity can and cannot see

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

A search among quadratic maps on fourteen inputs produced 1,428 distinct ordered maps with six outputs. Their polar spaces give 1,356 distinct subspaces in the fixed input coordinates. Input equivalences may reduce this count further.

**Every one of these maps excludes every quadratic extension. Every one nevertheless admits exactly $2^{293}$ homogeneous cubic parts satisfying all the affine-fiber parity conditions.** This leaves open whether any of those cubic parts yields an extension, even after adding lower terms.

Here is the calculation. For a quadratic bent map $F$ on fourteen inputs with six outputs, let $B$ be the indicator of its all-ones fiber. For the examples in the file, $B$ has algebraic degree eleven. Any extending bit $g$ must have odd weight on that fiber, by expanding its signed weight in the six output characters. Specifically, the ordinary fiber size is two modulo four, while the signed sum of $(-1)^g$ over it is zero modulo four. A quadratic $g$ would give $gB$ of degree at most thirteen, hence even weight.

For a putative cubic, all affine changes of the six output coordinates by affine input functions impose odd weight on the corresponding all-ones fibers. Expanding the product of the six changed outputs and taking finite differences in each added affine form shows that these conditions are equivalent to
$$
  \langle g,B\rangle=1,\qquad
  \left\langle g,x_i\prod_{j\ne h}F_j\right\rangle=0\quad
  (1\le i\le14,\ 1\le h\le6).
$$
Terms with two or more changed outputs vanish automatically by degree, and constant changes in a single coordinate also vanish. Only the homogeneous cubic part of $g$ can contribute. Each equation has a row indexed by the 364 degree-three input monomials. Its coefficient on the monomial with variable set $S$ is the coefficient of the complement of $S$ in the degree-eleven part of the test polynomial. This follows by multiplying the two polynomials and summing over all inputs.

For each example, the 84 homogeneous rows have rank 70. Including the odd row raises that rank to 71. Thus there are $2^{364-71}$ solutions. An arbitrary affine or quadratic correction leaves all these parity equations unchanged. A direct test of bentness, or some stronger necessary condition, is still essential.

## Why the homogeneous rank is maximal

For **any** such map with $\deg B\le11$, the homogeneous rank is at most 70. Indeed, for $v\in\mathbb F_2^{14}$ write $F_j(x+v)=F_j(x)+P_j(x,v)+c_j$ with $P_j$ the alternating polar. Comparing degree eleven in $B(x+v)+B(x)$ gives a relation
$$
 \left[\sum_{j=1}^6 P_j(x,v)\prod_{i\ne j}F_i(x)\right]_{11}=0.
$$
The left side before expansion has degree at most ten, while every omitted term in the expansion also has degree at most ten. The coefficient vectors of these relations have dimension fourteen as $v$ varies, since each $P_j$ is nonsingular. This proves the upper bound $84-14=70$. For all the examples here, translations account for the entire space of relations.

There is also an equivalent search criterion. For any such $F$, the affine-fiber parity conditions already exclude all cubics if and only if some linear map $L$ makes the all-ones fiber indicator of $F+L$ have degree at most ten. In fact its degree-eleven part ranges exactly over the coset of the homogeneous test span represented by the degree-eleven part of $B$. Hitting zero means that the odd row belongs to the homogeneous span. Thus a search for this particular obstruction can focus on the degree of one fiber after linear changes.

## Reproduction

The examples came from searches using field multiplication and Frobenius maps on three-bit coordinates. For independent verification the supplied data specify the resulting functions directly over the binary field. Each line of [quadratics.txt](quadratics.txt) contains six hexadecimal integers encoding the six output coordinates. From the least significant bit upwards the coefficients are indexed by $(i,j)$, $0\le i<j<14$, in lexicographic order. A set bit includes $x_ix_j$. No constant or linear terms occur.

Run [parity_limits.py](parity_limits.py) with Python 3.10 or later in the same directory as the data. It checks the polar rank of all 63 nonzero components of every example and verifies both monomial ranks. No external packages are required.
