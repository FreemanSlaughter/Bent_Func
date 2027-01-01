# Nineteen remaining classes for the common cubic in rank two

This is a computer-assisted necessary condition, with no assumption on symmetry or construction. Work in the degree-eleven case with rank two and t=1536 in [the normalizations](allranks.md). The [four-cell argument](quadraticcells.md) gives a common nonzero homogeneous cubic A in nine variables for the restrictions of F and J. Coordinate changes act on A by taking the cubic part after substitution. Equivalently they act on alternating three-forms. Lower-degree terms remain free.

**Proposition.** Of 348 nonzero orbits for A, at most the following 19 are possible. Exactly four rows in this list require all nine coordinates. The number m is the least weight of A plus an arbitrary Boolean polynomial of degree at most two on nine bits. In particular m≤152.

Numbers in the last column encode monomials by the sum of the powers of two for their variables, starting with 1. Sum these monomials over the binary field. Thus 131 encodes the product of variables 1, 2 and 8. The dimension is nine minus the radical dimension of the three-form. Orbit IDs start at zero in the dimension-nine part of [the table](orbits.txt).

| ID | Dimension | m | Monomials |
|---:|---:|---:|---|
| 1 | 3 | 64 | 131 |
| 2 | 5 | 96 | 131, 261 |
| 3 | 6 | 128 | 131, 262, 265 |
| 4 | 6 | 112 | 131, 268 |
| 5 | 7 | 128 | 131, 268, 273 |
| 6 | 8 | 144 | 131, 268, 274, 289 |
| 7 | 8 | 136 | 131, 280, 292 |
| 8 | 9 | 144 | 131, 280, 292, 321 |
| 9 | 7 | 144 | 131, 266, 273, 388 |
| 10 | 9 | 152 | 131, 280, 290, 321, 388 |
| 11 | 6 | 144 | 134, 137, 261, 262, 266 |
| 12 | 7 | 144 | 134, 137, 266, 273 |
| 13 | 8 | 144 | 134, 137, 274, 289 |
| 15 | 8 | 152 | 134, 137, 280, 289 |
| 16 | 8 | 144 | 134, 137, 262, 304 |
| 19 | 9 | 152 | 134, 137, 304, 321 |
| 44 | 8 | 152 | 67, 134, 137, 280, 321 |
| 47 | 7 | 144 | 67, 134, 137, 266, 324 |
| 62 | 9 | 148 | 67, 140, 304 |

In the special case of row 4, two disjoint triples, [the separate estimates](split6.md) also give 512≤wt(J)≤640. For every row the bounds are 512≤wt(J)≤784 by [the affine factor exclusion](nofactor.md), [the remaining weight-448 exclusion](overlap448.md) and [the cubic sign estimate](upper11.md).

## Exhaustive generation

[orbits.cpp](orbits.cpp) constructs orbit representatives inductively, together with stabilizer generators through dimension eight. We describe the algorithm so its completeness can be checked independently of known trilinear-form tables.

Fix the last-coordinate hyperplane of an n-space. A three-form is uniquely B+z∧Q in the corresponding decomposition. First put its restriction B in the computed list for n−1. Changing the last basis vector by v in the hyperplane adds the contraction of B by v to Q. Thus one must take orbits of the stabilizer of B on two-forms modulo the contraction space. Gaussian elimination gives quotient coordinates. Breadth-first search under the generators gives exactly the orbits with a distinguished hyperplane, called flags in the code. Stored changes of basis allow recursive reduction of a restriction to its representative.

To forget the hyperplane, take a representative of each unassigned flag and reduce it with each of the 2^n−1 possible hyperplanes distinguished. The resulting flag labels form exactly one orbit under the full group, since an equivalence transports the distinguished hyperplane. In dimension nine we omit flags with zero restriction and handle the zero form separately. Any nonzero form has some triple on which it is nonzero and a hyperplane containing that triple.

For an anchor flag let b be the orbit size of B, e the dimension of its contraction space, l the quotient orbit size of Q, and h the count of hyperplanes yielding the anchor flag on the representative. Double-counting gives the unmarked orbit size

    (2^n−1) b 2^e l / h.

The stabilizer fixing the hyperplane is obtained from the radical shifts and the Schreier generators of the quotient orbit, lifted by the appropriate change of last basis vector. Changes of basis to the h copies of the anchor supply the rest of the stabilizer. The code strips group elements along the ordered basis, closing each transversal under the preceding point stabilizer. It verifies generator invariance and group orders against the orbit sizes through dimension eight. It checks the total masses 2^binom(n,3) using integer arithmetic. The counts from dimension three to nine are 2, 2, 3, 6, 12, 32 and 349, including zero. In dimension nine there are 20,796 retained flag orbits and total mass 19,342,813,113,834,066,795,298,816.

## Exact minimum weights

[weights.cpp](weights.cpp) writes [the list](weights.txt). Write A=B+zQ as a Boolean polynomial in eight bits and z. Enumerate eight-bit quadratic parts q modulo the contractions of B. Translation in the first eight bits accounts for the removed terms, up to independent affine corrections on the two z sections. If L(q) is the peak absolute unnormalized Walsh coefficient of B+q, the minimum over all nine-bit corrections is

    m = 256 − max_q ( L(q)+L(q+Q) ) / 2.

Indeed an arbitrary affine function on each section can be assigned independently by terms of degree at most two. To also record all low-weight nine-bit quadratic classes, take individual Walsh coefficients on the two sections. The XOR of their frequencies is the linear form multiplying z in the correction, with the two signs free. Reduce the resulting nine-bit homogeneous quadratic modulo contractions of A. For each class retain its smallest weight. A class with weight ≤b need only be sought when the two section peaks have sum at least 512−2b. This is how the extra lists used below are generated.

## A moment bound for one active cell

Put N=2048, w=wt(J), h=wt(F₀). Use the unshifted identity in [upper11.md](upper11.md), with the extra 256 at the origin. For the three active cells let Eᵢ be the sum of 324−X² on that cell. Then

    112(w+h) + E₁+E₂+E₃ ≤ 106240,       w+h ≥ 5m.               (1)

Fix an active cell, suppress its index and put g=(−1)^F there. Let P=(X−2g)/8 modulo two and p=wt(P). The pointwise possibilities for gX are 18,10,2,−6,−14. They give

    E ≥ 224p,         E ≥ 192p + 4 ∑(18−gX).                  (2)

For any binary monomial with variable set I of size at most four let μ(I) be its sum over the support of P modulo two. This sum is the XOR of the coefficients of P whose variable sets contain the complement of I. Only degrees five and above contribute. Those coefficients come entirely from g since the integer coefficients of X of order at least five are divisible by 16. In the expansion of the sign modulo eight they come from unordered pairs of distinct monomials of F with union of size five or six, one per pair. They depend affinely on the quadratic part q of F and do not involve its affine terms. The degree-six part is A's divided square. Let D be its complementary three-form, with d the dimension of its support.

For clarity, μ(I)=0 in orders zero through two. For order three it is the coefficient of I in D. In order four it includes both the complementary degree-five coefficient and the four degree-six contributions. These are precisely the bits assembled in [moments.py](moments.py).

When D is nonzero, let V be the span of the evaluations of monomials of degrees zero through two on the p points. The Gram matrix G of those 46 vectors has entries μ(I∪J). Its constant row is zero. The block C pairing linear and homogeneous quadratic monomials consists of contractions of D and has rank d. Call the quadratic block H and put K=ker C. By pairing off d independent rows and columns,

    rank G = 2d + rank(H restricted to K).

Let a be the dimension of the affine evaluation space on the same points. It is at least d+1, since the constant evaluation is nonzero and pairs trivially with all quadratics. It is also at least the rank of the matrix of moments pairing affine with homogeneous cubic monomials. Write a₀ for the larger of these two lower bounds. The affine evaluations that pair trivially with V have dimension a−d. They are in the radical of V. Since V lies in a nondegenerate p-dimensional binary dot-product space, the dimension of V plus the dimension of its radical is at most p. This proves

    p ≥ rank G + 2(a−d) ≥ rank(H restricted to K) + 2a₀.      (3)

In particular p≥2d+2. For D=0 use the unconditional active energy estimate E≥16·224 in [upper11.md](upper11.md). Applying just these first bounds in (1) leaves 65 nonzero classes. Exactly 44 of these have m≥156.

## The Fourier restriction and the finite comparison

Write Gᵥ for the ordinary unnormalized Walsh coefficients of the sign g on a nine-cell. Those of X there lie in L={256j : −4≤j≤4}. Indeed the normalized coefficients of X on the cell are signed sums of four global coefficients belonging to {0,±1/2}. Thus E is a multiple of 128 by Parseval. For each frequency the triangle inequality gives

    ∑(18−gX) ≥ 18 |Gᵥ| − 1024.

For every positive integer u, apply Parseval to ug−X, then use (2) to obtain

    ∑ᵥ dist(uGᵥ,L)² / 512 ≤ ∑(ug−X)²
        ≤ 512(u−18)² + (u/2−1) E − 96up.                        (4)

We use u=16 through 20. All Gᵥ are divisible by eight, by the sign expansion on nine variables. All these bounds depend only on q modulo contractions of A. Indeed adding a contraction amounts to translating the cubic up to an affine term. Translation transports the support moments by invertible substitution, and affine changes of the exponent merely shift or negate its Walsh coefficients. In using the affine dimension bound one may take all monomials of degree at most three on the right for invariance. The code uses only homogeneous cubics there, which still gives a lower bound on the actual affine dimension in the translated coordinates. This suffices because the actual dimension is invariant.

The checker [check_moments.cpp](check_moments.cpp) uses the following exhaustive reduction. Strip off the contraction directions by Gaussian elimination. The fixed and variable parts of H restricted to K are supplied in the file qm produced in the temporary working directory. The generator matrices are put in echelon form by scanning the strict lower triangle row by row, retaining the corresponding quadratic corrections. At each step enumerate all generators with their first nonzero entry in the current row. The completed leading principal submatrix gives a rank lower bound no subsequent generator can decrease. If (2) and (3) already exceed the energy ceiling, discard the branch. At a leaf enumerate all directions acting trivially on the matrix as well. Apply (3), the peak inequality and (4), rounding up to a multiple of 128. The integer comparisons test only necessary conditions.

In 36 of the 44 cases even the least costly active cell exceeds (106240−560m)/3, ruling them out by (1). In the eight other cases m=160. The checker excludes E≤4352 for each of these except ID 49, where it excludes E≤4053. As E is a multiple of 128, (1) shows that the excess w+h−800 is at most 25 for the first seven and at most 38 for ID 49. For each fixed A all nine-cell weights agree modulo eight. Indeed, in the sign sum modulo 16, only partitions into three disjoint cubic monomials can contribute. This residue is independent of the quadratic and affine terms. Here m=160, so the weights are all multiples of eight. The respective excess limits are **24 and 32**.

## A joint comparison of the four cells

Let q₀ be the class of the quadratic correction of F₀ modulo contractions, and let zⱼ be those of J on the four cells. Because F+J has degree at most two, and because the quadratic corrections are affine in the index, the correction of Fᵢ on the active cell i is

    qᵢ = q₀ + zⱼ + zⱼ₊ᵢ

for either of the two pairs of indices at difference i. Use binary addition for the indices. Choose i with smallest Eᵢ and then the pair of smaller combined J weight. Let e(q) be the least weight in correction class q minus 160. Necessarily

    c = e(q₀)+2e(zⱼ)+2e(zⱼ₊ᵢ) ≤ w+h−800,
    3 Eᵢ + 112(800+c) ≤ 106240.                                (5)

The verifier enumerates the allowed triples using the preceding excess limits. For each qᵢ it retains the smallest c, and tests (5) with the same moment and Fourier lower bounds. Here are the numbers of distinct corrections tested.

| ID | 17 | 22 | 23 | 39 | 48 | 49 | 50 | 84 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Tested | 25248 | 24160 | 54432 | 19327 | 6490 | 119136 | 19136 | 4615 |
| Left | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 |

The last three, all in ID 49, require c=32 and e(q₀)=32. The latter is checked for every possible split of the retained cost into a pair and a zero-cell correction. Therefore h=192 and the four J cells all attain 160. Only three correction classes can attain 160 in ID 49, so two cells have the same class. At their nonzero difference the active F correction equals q₀. Its sign has peak 512−2·192=128. Here d=7, hence p≥16. The peak inequality gives E≥192·16+4(18·128−1024)=8192. The other two active cells each cost at least 4096. This contradicts (1) since 8192+2·4096>106240−112·832.

Thus every class with m≥156 is excluded. The remaining 21 include ID 21 and ID 32, products of a linear form with a quadratic of [rank six](factor6.md) or [rank eight](factor8.md), respectively. The two linked arguments exclude them separately. This leaves the nineteen displayed classes. The calculation does not show that a Boolean spectrum exists for any one of them.

## Reproduction

Run `bash degree11/verify_cubics.sh` from the project root. It regenerates both tables, compares them byte for byte, rebuilds the moment matrices and runs the energy tests. The C++ code uses GCC's 128-bit integers. The separate command `bash verify.sh` runs the other checks, including the rank-four reductions and the two weight-448 computations.
