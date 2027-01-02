# Ninety-nine cubic classes at weight 672

In the [degree-nine reduction](../spectral/cubic.md), let T be an eleven-bit polynomial of degree at most three and weight 672, nonconstant on every affine hyperplane. **There are exactly 99 such words up to affine changes of the input.** No affine function is added to the output. The count is before testing the phase. The essential dimension d is the codimension of the space of periods.

| Minimum hyperplane weight m | d=8 | d=9 | d=10 | d=11 | Total |
|---:|---:|---:|---:|---:|---:|
|128|1|2|1|1|5|
|192|4|10|8|7|29|
|224|9|11|8|3|31|
|256|10|15|5|0|30|
|288|1|3|0|0|4|
|Total|25|41|22|11|99|

The [zero nine-flat argument](pencil672.md) gives 5, 29 and 7 classes in the first three rows. The [disjoint triples argument](triples672.md) supplies 24 more at 224. The final comparison checks that these two lists do not overlap. This note proves the last two rows. See the [representatives and counts](class672_checks.txt). A representative is encoded by d followed by the decimal monomial masks of its algebraic normal form, with 0 denoting the constant one.

## Section cuts

Let U be a section of weight m on ten bits, W the opposite section, V a lightest section of U on nine bits, r its weight and r₂ the smallest section weight of V. At a split of a word of weight w with minimum section weight m, the nonconstant peak is 2w−4m. Above any nonzero frequency of the section space, the two coefficients are a sum and difference. Thus the two absolute section coefficients sum to at most this peak.

The [variance tests and Kasami–Tokura cuts](nine648.md), run at 672, give exactly the following alternatives for m≥256.

|m|r|V or next cut|
|---:|---:|---|
|256|64|single triple|
|288|96|affine factor|
|288|112|disjoint triples|
|296|112|disjoint triples|
|312|136|r₂=56, disjoint triples|
|320|144|r₂=56, disjoint triples, or r₂=64|

Write A=δ(x)+δ(y) for two disjoint triple indicators. Recall two facts from the [section sums](nine648.md). For A plus a quadratic correction using j further bits, the sign sum is 2^(j−k)s, where k pairs split off and s is a six-bit sum on the affine flat determined by the remaining couplings. On the whole six-space s is 4 modulo 8 and has magnitude at most 36. Also, if one section has a period then the other has affine derivative along it. A nonconstant derivative repeats the magnitude of the sign sum at a nonzero frequency by translation. A constant derivative one forces sum zero. In particular a sum larger than the joint peak forces the same period.

* **312.** As [at weight 664](nine664.md), the opposite eight-bit sum 96 requires no pair and s=24, impossible on the whole six-space. A coupling repeats 96 above the peak 48.
* **320.** For r₂=64 the peak of V is 32 and the variance test fails. For r₂=56 the eight-bit opposite sum is 80. A pair would require s=40 and a coupling without a pair would repeat 80 above the peak 64. Removing the two unused bits leaves A and a section of sum 20 with joint nonconstant allowance 16. Translate the triples on the second section to remove the internal quadratic pairs. Independent basis changes diagonalize the cross matrix. Testing four ranks, both signs and the 64 linear terms gives just the seven-bit word

      A + u(1+x·y).

    Its nonconstant magnitudes 0, 8, 16 have multiplicities 28, 63, 36. The nine-bit section opposite V has sum 160, so it ignores the same two bits. After division by four its sum is 40 and the allowance is 16. Parseval would require 128²−40² ≤ 28·16²+63·8², false.
* **296.** As [at 664](nine664.md), U reduces to A+u z₁z₂ on nine bits, since the sum 144 requires one pair and a sum 36 attained only by translates of A. The opposite sum 272 forces the same unused bit. On nine bits W has sum 136 and joint allowance 80. At the u frequency U has magnitude 72, so the two u sections of W have sums between 64 and 72. Exactly one contains z₁z₂, as W+U has degree at most two. The section without the pair has sum divisible by sixteen by summing first in z and applying cubic divisibility on at least four bits. Hence the two sums are 64 and 72.

    In the paired section complete the product in z. The residual six-bit word has sum 36, hence is a translate of A. Translating all of W, independently of U by a shear, normalizes the paired section to A+(z₁+f)(z₂+g), for linear f,g on the six bits. The other section differs by z₁z₂ plus an affine word. The checker tries all 4096 ordered pairs f,g, all affine words giving the sum 64, and both placements. None meets the joint allowance. This last check includes equality at 80.
* **288, disjoint triples.** The parallel nine-bit sum 160 forces no pair and no coupling. Removing three unused bits leaves the same seven-bit classification as at 320. The sum 256 of W forces the same periods. On seven bits W has sum 32 and the joint allowance is 24. At u the first section has magnitude 16. The two six-bit sums of W are therefore 12 and 20 in either order, by the congruence modulo eight. Translate x,y on W to remove the internal pairs in its correction. Both sections have the same remaining quadratic correction relative to U. Try all 512 cross matrices and all affine completions of both sections. Exactly 4032 words pass. They give one class, also obtained below as net 3.

## Weight 288 with an affine factor in V

The zero eight-flat in V cuts U into four translates, each quadratic or lower since the cubic part is common. Each of the other three weights is at least 96 by adjoining the zero flat, hence exactly 96. Each has sum 64. Thus every nonzero frequency on these two labels has coefficient 192 in U, exhausting the joint allowance. The four corresponding sums in W are equal, hence also 64.

We now have three labels on eight-bit sections. The zero label carries zero and all seven others carry quadratic words of polar rank four. Their polars are linear in the labels. Their seven linear parts sum to zero and the constants are unrestricted. These conditions are also sufficient for degree at most three.

Choose two polars A₁,A₂ whose supports together span the largest possible dimension t. Here support means the image of the alternating matrix in the dual space. Each has dimension four. The intersection has dimension at least two, since a sum of matrices of ranks four with intersection dimension h has rank at least 8−2h. Use independent linear coordinates a,b,… . The following list suffices.

|t|A₁|A₂|
|---:|---|---|
|6|ab+cd|ab+ef|
|6|ac+bd|ae+bf|
|5|ab+cd|ac+be|
|4|ab+cd|ac+bd+cd|

For t=6 the common plane in each support is symplectic or isotropic for the inverse alternating form. Extend the same basis of the plane accordingly. A mixed choice would give rank six for the sum. For t=5 write each form as an outside coordinate paired with a vector of the intersection, plus a form inside it. The two paired vectors must differ, since equal ones leave the sum of rank at most two after shifting the outside coordinates. Choose them as c and b. Nonsingularity then forces the displayed forms after further shifts. For t=4 the checker verifies coverage of all ordered pairs by basis changes.

For a third independent polar its support adds at most two new dimensions. Choose its intersection with the t-space, and by a change fixing that space take the new vectors as coordinate axes. Enumerate the 28 nonsingular alternating forms on this support. Check all ranks and maximality of t. For a nonzero eight-bit frequency each section coefficient is zero or ±64. Six nonzero coefficients are impossible by Parseval on the three labels, since each result in units of 64 would be even and at most three in magnitude. Four at affinely independent labels are impossible because one can align their signs. The checker also tests the full transform.

Each rank-four quadratic has sixteen affine completions with sum 64, all reached by translations. Normalize labels 1,2,3,4 independently, since they form an affine basis and label zero ignores the translation. Try the sixteen choices on each of labels 5 and 6. The last linear term is forced and the sign fixes the constant if possible. The 109568 passing words give four classes. All are essential in the displayed coordinates by the support test below.

## Weight 256

As [at 640](boundary640.md), the zero label of a two-bit label space carries δ(x) on a triple x, ignoring six bits y. The remaining words are δ plus three quadratic or lower corrections whose polars sum to zero. Their weights are at least 192. The sum tables leave two patterns of sign sums, (128,128,64) and (96,128,96). If 2k is the pure y rank and ℓ the rank of the mixed columns on its radical, the possibilities are

|Sum|(k,ℓ)|
|---:|---|
|128|(0,1),(0,2),(1,1)|
|96|(2,0)|
|64|(0,3),(1,0),(1,1),(1,2),(2,1)|

For 128, (0,0) would have a coefficient of magnitude 384 above the peak 320, as at 640. Write a,b,… for y coordinates. Up to exchanging equal labels the possible pure y polars of the first two corrections are as follows. The third is their sum.

|Code|First|Second|Order of sums|
|---|---|---|---|
|A0|0|0|128,128,64|
|A1|ab|ab|128,128,64|
|A2 and A2z|ab|ab|128,64,128|
|A3|ab|ac|128,128,64|
|A4|ab|cd|128,128,64|
|B0|ab+cd|0|96,128,96|
|B1|ab+cd|ac|96,128,96|
|B2|ab+cd|ae|96,128,96|

The A cases follow by intersecting the two factor planes, as [at 656](class656hi.md). In A2z the second radical coupling rank is zero. In the B cases the second plane, if present, is inside the first support or meets it in a line. A disjoint plane gives rank six. An internal symplectic plane gives rank two for the sum, so the internal plane must be isotropic.

On the common radical enumerate the joint image of the mixed columns in two copies of the triple space up to a common basis change. Its kernel is unused since all sums are nonzero. The ranks in the table bound the dimensions needed in A0, A1, A2, A3, A4 by 4, 2, 3, 2, 2 respectively. In B the columns vanish on the common radical by the two 96 labels. Shift y by linear functions of x to clear the first polar's paired columns. In A3 clear also the second a column by shifting c, in A4 the second c,d columns, and in B2 the second a column by shifting e. The B2 columns at b and e must agree since the sum has radical direction b+e. Enumerate every remaining column tuple respecting the ranks, modulo basis changes fixing the chosen common columns. Translations of x linear in the labels clear all internal x pairs, since contractions of δ span these pairs.

For each polar choice take the affine completions of the required signs, modulo independent translations of y on the three nonzero labels. These translations extend affinely. Test the peak 320 on the full word. There are 2241 distinct inputs to the equivalence check and 30 classes.

## Exact comparison

The [comparison program](equiv672.cpp) removes duplicates by extending a basis in the nonzero Walsh support. Its span has dimension d by Fourier inversion. The basis signs prescribe a translation. At each extension all signed coefficients on the newly spanned coset are compared, and independence is required. Colors obtained from absolute values by alternating Walsh transforms and pointwise functions in unsigned arithmetic are invariants under the dual changes of coordinates. Hash collisions only cause extra comparisons. Acceptance requires full signed equality. The [final census](census672.py) checks all 99 representatives together and matches the alternative coordinates used in some phase tests.

Run `bash verify_class672.sh` with GNU C++17, Python and NumPy 2. The [driver](check_high672.py) checks the section tables, produces the three lists and compares them with the saved transcript. Run the [other two classification checks](progress672.md) for the lighter sections.
