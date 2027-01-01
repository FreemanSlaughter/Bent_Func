# Weight 704 with a nine-flat of weight 64

Let T be an eleven-variable cubic of weight 704 with minimum hyperplane
weight m at least 256. Suppose a nine-flat has weight 64. There are
**368 affine classes**, with **197 cubic parts up to linear equivalence**.
This census of residues in the [degree-nine reduction](../spectral/cubic.md)
makes no assumption about existence of a lift.

| m | d=6 | d=7 | d=8 | d=9 | d=10 | d=11 | zero-based IDs |
|---:|---:|---:|---:|---:|---:|---:|---|
|256|2|10|67|135|96|25|b0 to b334|
|272|0|0|0|18|13|2|b335 to b367|

Each [representative](boundary704_models.txt) starts with its essential
dimension d and gives the ANF monomials as decimal bit masks, including
0 for the constant. Unused coordinates are periods.

## Sections and pure polars

Label the four parallel sections by two bits. The starting section is a
minimum word, so write it as δ(x), the indicator of zero on a triple x,
independent of six y bits. The three other sections are δ plus corrections
of degree at most two. Their correction polars sum to zero. This also
suffices since the product of the two labels has coefficient of degree
at most one.

Each remaining weight is at least 192 by joining its section to the
first, and the three sum to 640. The [section sum formula](nine648.md)
gives zero or a sign sum equal to 2^(6−k) times a sign sum of δ plus
a quadratic on an affine (3−ℓ)-flat. Here 2k is the pure y rank and
ℓ the mixed rank on the radical of this pure polar.
The possible triples of sign sums, up to order, are

    A = (128,128,0)    B = (128,96,32)
    C = (128,64,64)    D = (96,96,64).

The [enumerator](check_boundary704.py) checks this list by the exact
three-variable table in [check_nine648.py](check_nine648.py). Every
nonzero entry forces pure rank at most four. Both 128 entries of A
have pure rank at most two, so even the balanced section has pure
rank at most four.

Changes of label basis permit every permutation of the three sections.
Sort the pure ranks, then take one ordering for each assignment of sign
sums to ranks up to ties. These pairs cover the first two pure
polars, with the third their sum. Letters denote y coordinates.

| Index | Ranks | First | Second |
|---:|---|---|---|
|0|000|0|0|
|1|022|0|ab|
|2|044|0|ab+cd|
|3|222|ab|ac|
|4|224|ab|cd|
|5|244|ac|ab+cd|
|6|244|ae|ab+cd|
|7|444|ab+cd|ab+ef|
|8|444|ac+bd|ae+bf|
|9|444|ab+cd|ac+be|
|10|444|ab+cd|ac+bd+cd|

Two distinct rank-two supports are planes meeting in a line or
disjoint. For 244 the plane is either internal and isotropic for
the inverse symplectic form on the four-space, or meets that space
in a line. A disjoint plane gives rank six and an internal symplectic
plane gives rank two for the sum. The last four rows follow from the
[rank-four pencil classification](class672.md). The sign ordering
is chosen before normalizing the pair, so no extra symmetry of an
individual pencil is required.

## Mixed terms and the balanced section

Let t be the joint support dimension of the pure polars. On the
remaining 6−t directions enumerate the image of the two mixed maps
in the direct sum of two dual triple spaces, up to a simultaneous
change of x basis. The dimension is bounded by the sum of the two
smallest permitted upper bounds for ℓ, since any two maps determine the
third. Choose a basis for the image and retain the kernel for the
affine terms below.

Stack the first two pure polar matrices on the t-space. The stack has
rank t, so a common shift of y linear in x clears the t mixed columns
corresponding to independent rows. Try every choice for the other t
columns modulo the x stabilizer of the image basis. Appending the mixed
matrix to each pure polar increases its rank by exactly ℓ. Keep the
possibilities allowed by the sign table, with no such restriction for
a zero sum. Shifting x linearly in the labels clears the internal x
pairs in the first two corrections since contractions of the cubic
triple span all pairs. The third then vanishes on internal pairs as
well.

The joint kernel just set aside cannot occur in an affine term on
a section with nonzero sum. In A it may occur on the balanced section.
If its coefficient there is nonzero, take the corresponding linear
form as an extra coordinate and absorb all other affine terms of
that section into it by a shear and translation. Otherwise the
kernel consists of periods. Both options are tested when available.

[boundary704.cpp](boundary704.cpp) enumerates affine masks of
the prescribed Walsh magnitudes. The constant is forced for positive
sums and both choices are tried for zero, except in the normalized
extra-coordinate case. Translating y by an affine function of the
labels permits independent translations at the three nonzero labels,
which form an affine basis. This removes redundant masks since δ
ignores y. Require the full nonconstant Walsh peak to be at most 384,
equivalent to m at least 256. Restrict to a complement of the period
space using pivot columns of the Walsh support. The [count
log](boundary704_checks.txt) records the family, polar index and
ordered sign sums, then the mixed tuples, affine completions,
completions passing the peak test and cumulative distinct words.

## Equivalence and reproduction

[Signed Walsh comparison](equiv672.cpp) reduces the 78,207 distinct
words to 368 by mapping a basis in the signed support, with signs
extended multiplicatively for the translation. The verifier adjusts
the DC check to 640 and independently recomputes the peak and
essential dimension on each output. In particular m=264 never occurs.

For the coarser classification modulo quadratics,
[cubictop704.py](cubictop704.py) first removes the radical of the
third derivative. [cubictop704.cpp](cubictop704.cpp) extends a basis
map on this quotient. Contraction ranks and radical incidences,
and linear relations between pair contractions, are invariant under
such a map. Hashes only prune mismatches. The search compares the
third derivative on every basis triple. The Python checker extends
each match to eleven bits and independently checks the rank and
substituted cubic coefficients. Each output row gives a source ID,
a representative ID and eleven columns of the substitution into
the source.

Run `bash verify_boundary704.sh` with GNU C++17 and NumPy 2. The same
cubic comparison accepts several model files, numbered consecutively.
