# A nine-flat of weight 64 at residue weight 688

In the [degree-nine reduction](../spectral/cubic.md), let T be an eleven-bit cubic of weight 688 with minimum hyperplane weight m at least 256. Assume a nine-flat has weight 64. **There are exactly 36 affine classes. None has m=264.** The [representatives](boundary688_models.txt) use the essential dimension d followed by the decimal masks of ANF monomials, including 0 for the constant one. Only the input is changed.

| m | d=9 | d=10 | d=11 | IDs, starting at zero |
|---:|---:|---:|---:|---|
|256|10|12|2|b0 through b23|
|272|6|4|2|b24 through b35|

## Three section sums

Label the four parallel sections by two bits. The first restriction is a minimum word and can be written as δ(x), the indicator of zero on a triple x, ignoring six bits y. The other three sections are δ plus quadratic or lower corrections. The three correction polars sum to zero by the cubic degree bound. Conversely this condition suffices, since the coefficient of the product of the two labels then has degree at most one.

Write 2k for the pure y rank of a correction and ℓ for the rank of the mixed pairing on its y radical. The [section sum calculation](nine648.md) gives zero or a sum of the form 2^(6−k) times a sign sum on a (3−ℓ)-flat in x. If ℓ=0 this last sum is ±2 or ±6. All three weights are at least 192 since each extends the initial flat to a hyperplane. Their sum is 624. Thus each is at most 240, and each relevant sign sum is one of 128, 96, 64, 48, 32. A 48 would require the two others to sum to 240, which is impossible. The possible triples, in convenient order, are

    A = (128,128,32),    B = (96,128,64),    C = (96,96,96).

Joining two labels gives a hyperplane. In A and B, m is therefore 256. In C each correction has k=2 and ℓ=0. Completing the two pairs leaves a three-variable sign word of sum ±6, so each nonzero x frequency with zero y frequency has magnitude 32. At those frequencies the total is bounded by 128+3·32. At any nonzero y frequency the first section contributes zero and the other three contribute at most 96 each. At zero section frequency the three nonconstant label coefficients are 384−96=288. Thus the peak is 288 and m=(1376−288)/4=272.

## Polar enumeration

Write a,b,c,d,e,f for y coordinates. The first two pure polars can be chosen as follows. The third is their sum. The last three columns count mixed tuples considered, affine completions modulo the indicated translations, and completions satisfying the peak test.

| Type | First | Second | Tuples | Completions | Pass |
|---|---|---|---:|---:|---:|
|A1|ab|0|16|512|512|
|A2|ab|ac|4|32|32|
|A3|ab|cd|130|622|597|
|B0|ab+cd|0|136|544|544|
|B1|ab+cd|ab|73|301|298|
|B2|ab+cd|ac|44|44|44|
|B3|ab+cd|ae|30|30|30|
|C1|ab+cd|ab+ef|1|1|1|
|C2|ac+bd|ae+bf|1|1|1|
|C3|ab+cd|ac+be|5|5|5|
|C4|ab+cd|ac+bd+cd|66|66|66|

For A the first two ranks are zero or two. The third cannot vanish, so the planes when both present are distinct. For B the first rank is four. A nonzero second plane cannot be disjoint from the first support since rank six cannot give sum 64. It is either internal and symplectic, internal and isotropic, or meets the first support in a line. The four C choices follow from the [classification of pairs of rank-four alternating forms](class672.md). The checker repeats the finite test for the common four-dimensional support.

Let t be the dimension spanned by the two pure supports. On the remaining 6−t coordinates take the joint image of the two mixed pairings in two copies of the dual triple space. Its kernel is unused because all three sign sums are nonzero. Take a basis of the image up to a common change of x coordinates. For t=2 it suffices to try dimensions through three, since the two ranks there are at most one and two. For t=3 they are at most one each. For t≥4 the ambient dimension 6−t is already at most two.

On the first t coordinates stack the two polar matrices vertically. The stack has rank t. A shift of y linear in x clears the mixed columns corresponding to t independent rows. Enumerate the other t columns up to changes of x fixing the chosen common columns. For each section, append its mixed columns to the pure matrix. The rank increase is exactly ℓ. Test (k,ℓ) by the sign sum table. Translating x by a linear function of the labels clears the internal x pairs in the first two corrections, since contractions of the triple span all three pairs. The third correction then also has no internal pairs.

For each section enumerate Walsh shifts of the required absolute magnitude and choose the constant to give positive sum. Translations of y can be independent at the three nonzero labels since they form an affine basis, and the initial section ignores y. The full peak must be at most 352, equivalent to m≥256. The [checker](check_boundary688.py) verifies that the nonzero Walsh support spans the displayed d coordinates. This checks essential dimension even in cases where a further period might have been possible. The [signed Walsh comparison](equiv672.cpp) reduces 2,130 distinct words to the 36 representatives above.

Run `bash verify_boundary688.sh` with GNU C++17 and NumPy 2. This census precedes the [odd phase tests](b688_phase.md).
