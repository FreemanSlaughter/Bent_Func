# The symmetric minimum and its cubic error test

This calculation concerns the balanced case at w=464. Use the ten-bit normal form of [the classification](form10.md). Put p=⌈wt(x)/2⌉, q=p−1 modulo two, B=[p modulo four is 0 or 1], r=(−1)^q and d=2p−5. Then

    E = (r(1−4B)−d)/8 mod 2

is the indicator of the twelve points of weights 0, 9 and 10. In the symmetry argument below translate these points by the all-ones vector. They then become 0, the ten unit vectors and the all-ones vector. This translation does not affect a polar. The moment tests and reported affine coefficients use the original coordinates. Let U be any quadratic or lower word with polar P. Define a word modulo degree at most three by

    S(U) = E + BU + qU + Γ(P).

Here Γ(P) denotes any quartic representative of the exterior divided square. For example, form the pairwise products of distinct monomials of the homogeneous quadratic representing P, summing the products over the binary field. Overlaps change only terms of degree at most three.

The [finite checker](check_r10moment464.cpp) proves the following two statements.

* If S(U) differs from a quartic or lower word in at most 24 positions, U is constant.
* It lists representatives, with possible repetitions up to symmetry, of all U for which S(U) differs from a cubic or lower word in at most 60 positions. The output identifies the actual weight of that difference and the weight of B+U.

## Permutations of twelve points

The twelve translated points of E have a single affine dependence, on all twelve. Consequently every permutation of the points extends to an affine automorphism. The translated support of B consists precisely of these points and all sums of three distinct points. Indeed sums omitting the all-ones vector have weights two or three, and those including it have weights eight or nine. This accounts for the entire translated weight range 0,1,2,3,8,9,10. All 220 sums are distinct by the affine dependence. The polar of q, the polar of the second elementary symmetric polynomial, is invariant as well. Its value on two distinct differences from a common base among the twelve points is always one. To check this use base zero and the matrix with all off-diagonal entries one, then change base by bilinearity. Thus q changes at most by an affine term, and the class of S(U) modulo cubics is transported by this action. The absolute spectra of the signs of B+U and B+U+q are unchanged up to permutation since any affine term in the latter just shifts its spectrum.

Choose base point zero and reserve the all-ones vector as the extra point. On the ten unit vectors encode the alternating form P as a simple graph on ten vertices. The entry between vertices i,j is P applied to those two basis vectors. Extend by the extra vertex, joining it to the vertices of odd degree, and by the isolated base vertex. This gives entries gᵢⱼ on twelve vertices, pairing differences from the base. For any new base b the entries are

    g′ᵢⱼ = gᵢⱼ + gᵢᵦ + gⱼᵦ.

For any pair i,j let cᵢⱼ count third vertices k where the three entries on i,j,k sum to one. This count is intrinsic, unchanged under changing the base. With adjacency rows gᵢ and gⱼ it equals their Hamming distance when i,j are nonadjacent and twelve minus that distance otherwise.

## Enumeration of polars

The routine gen need only cover graphs up to vertex permutations. Starting at zero vertices, append the new vertex in all possible ways, using the following two reductions.

1. Require the new vertex to have minimum degree, breaking ties by largest score among minimum-degree vertices. The score is the sum over neighbors of 2 raised to three times the neighbor degree. Deleting a minimum-degree vertex of largest score and using induction proves coverage, since the comparison is invariant under relabeling. A former minimum degree can rise by at most one, and if all former minima must rise they must all be neighbors.
2. Among old vertices having identical neighborhoods outside their pair, attach to an initial segment of each class. Transposing two such vertices is an automorphism of the old graph. These transpositions permit sorting each class without affecting the first comparison.

Among all pairs of the twelve vertices choose a pair maximizing cᵢⱼ and, subject to that, maximizing the sum of the two vertex scores Σₖ 2^(2cᵢₖ) and Σₖ 2^(2cⱼₖ), omitting diagonal terms. The routine finish applies necessary comparisons for the base and extra point to be such a maximizing pair. It compares the first score against pairs omitting the base, then the second against every pair tied on the first. This is allowed by the full twelve-point symmetry. The other ten vertices may still be relabeled arbitrarily, so this test is compatible with the graph enumeration. Sorting removes exact duplicates. The resulting list contains 2,202,645 graphs.

Finally canonical tries each choice of base with a deterministic reordering of the other eleven vertices, keeps the first ten of them by this ordering and takes the smallest resulting graph code. All that is required of the ordering is that it gives a permutation. The last vertex is determined by the affine relation. Every replacement is therefore a valid symmetry, regardless of score ties. Sorting and removing exact duplicates again gives 194,369 representatives. For each we test all 2048 affine corrections to the quadratic. The polar mask numbers the edges in order of increasing larger vertex and then increasing smaller vertex, starting at bit zero. The affine index has the ten coefficient bits followed by the constant bit.

## Moment tests

For degree bounds b,c let M(b,c) be the binary matrix whose rows and columns are the squarefree monomials through degrees b and c respectively, with entries the sum of their product times S(U) over the ten-space. If S(U) is changed by a word of degree strictly less than 10−b−c the matrix is unchanged, by the full-degree coefficient rule. The rank cannot exceed the weight of any word with this matrix, by factoring through its support. In particular the first test uses M(2,3) and the second uses M(3,3). The top-left block A=M(2,2) depends only on P. Its rank alone exceeds 24 except at P=0. Computing the entire M(2,3) whenever the first block permits gives only the two constant possibilities.

For the larger matrix, one can simply compute ranks for every candidate. The implementation accelerates this by restricting the degree-three monomials to sixteen selected ones and taking a Schur complement. Any such selection is valid since only the rank of a submatrix is used for rejection. Write the restricted matrix as

    [ A    C ]
    [ Cᵀ   D ].

If the corank k of A exceeds sixteen the program uses direct ranks. Otherwise choose independent rows I of A by elimination. Its principal submatrix on I is invertible by symmetry, since the same indices also give a column basis. Let W be the inverse on that submatrix extended by zeros, and let the rows of R form a basis of the left kernel of A. The restricted rank is 56−k plus the rank of

    [ 0      RC        ]
    [ CᵀRᵀ   D+CᵀWC    ].

This follows by using the basis consisting of the chosen coordinate rows and the rows of R, and eliminating the nonsingular block. The checker stores the two column groups in reverse order. Both C and D depend affinely on the eleven bits of the correction to U. Thus the residual matrix is quadratic or lower in those bits. The code computes its coefficients and evaluates all 2048 values by binary addition, traversing each new half in Gray order. A rank exceeding 60 rules out the whole cubic coset. Otherwise the checker computes the unreduced moment rank before decoding.

## Unique decoding

For each surviving U, recover the possible cubic correction to S(U) by majority. For a cubic monomial take the parity on each of the 128 parallel coordinate three-flats in those directions. On a cubic or lower word all these parities give its coefficient. At most 60 can be affected by the errors, so the majority determines the coefficient uniquely. Remove the recovered cubic terms and repeat for quadratics, then affine terms and the constant, using the corresponding coordinate flats. At each step reject if neither answer can have at most 60 errors. Verify the final weight directly. This tests the entire coset since the Reed–Muller minimum distance in degree three is 128.
