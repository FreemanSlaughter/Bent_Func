# Small weights in an eight-variable quartic family

Write q=Σpᵢ with four paired products pᵢ and C=Σ_{i<j} pᵢpⱼ. Fix any cubic part D. Among all functions C+D+Q with Q quadratic or lower, consider the multiset of weights **at most 62**. Any nonempty multiset is in the table. The last column gives the polar ranks of pairwise differences, ordered by listing for each successive word its differences from all earlier words, in order.

| Weights | Ranks of differences |
|---|---|
| 46 | — |
| 54,58,58,62 | 2,2,4,4,6,6 |
| 58,58,58,58 | 4,4,4,4,4,4 |
| 58,62 | 2 |
| 58,62,62,62 | 2,2,2,2,2,2 |
| 62 | — |
| 62,62 | 2 |
| 62,62,62 | 2,2,2 |

In particular 46 is sharp, and for fixed D at most one word can have weight below 58. All weights are 2 modulo four. Indeed in the integer lift modulo four, only pairs of disjoint complementary quartics can contribute nontrivially to the sum of values. There are three such pairs.

## Consequences for a triple

Suppose J=[v=0]+L·v+B on three internal bits and eight index bits, where B has top C and L is quadratic or lower. Put J*=4(wt(J)/8−32). If L has two independent components as functions, J* is the sum of the weights of B+R for its three nonzero combinations R, by summing first over v. Thus J*≥170. If there is a rank-six or rank-eight component, J*≥178 except possibly for polar ranks 2,4,6 where J*≥174. Indeed a sum below 178 can use only the 54,58,58,62 or the four 58 row, by the weight congruence. The ranks in the table give the exceptions.

If one component has polar equal to that of q, then J*≥186. Two of the three words differ by q plus an affine term, with weight at least 120. Where that difference vanishes, each word has at least ten ones by [the degree-six Gram bound](allranks.md). Thus these two weights sum to at least 140. The third is at least 46.

## Reducing the cubic part

Here are details for [the verifier](check_quartic8.cpp). Changes of symplectic basis preserve C modulo cubics, since its four-form is the divided square of the polar of q, with coefficients the four-coordinate Pfaffians. Affine changes preserving this top transport entire families of quadratic corrections bijectively, preserving weights and polar ranks of differences.

For a word G of weight w, the sum of the weights of its binary derivatives over the 255 nonzero directions is 2w(256−w), by counting ordered pairs with different function values. Fix a direction as the b coordinate in a symplectic basis y,a,b, with six y bits. Translations in y remove any cubic terms ab times linear forms, because the top is C₃(y)+ab q₃(y), with subscripts denoting three pairs. The form modulo quadratic terms becomes

    C₃(y)+ab q₃(y)+b A(y)+a B'(y)+D'(y).

Here A,B' are quadratic forms and D' cubic. The derivative in b on the two halves a=0,1 has polar A and A+q₃ on y and is independent of b. If their half-ranks are i,k its total weight is at least

    128−64/2^i−64/2^k.

These two ranks can also be computed without changing coordinates, by restricting the derivative to the two parallel hyperplanes given by pairing with the direction and factoring out that direction. Only the quadratic parts matter. In particular the bound is independent of Q.

Since i+k≥3, unless some direction has unordered half-ranks (0,3) or (1,2), the sum is at least 255·96 > 2·62·194. Thus one of those directions is available whenever the list is nonempty. Swap the two halves by translation if needed. The polar images split by rank additivity. Choose a symplectic basis on y so that A is zero or the first pair. This leaves D' arbitrary. Translating b changes B' by q₃, so we may suppress its last pair. This gives 2^14 choices.

**Erratum.** The first sentence of the preceding paragraph is wrong as stated. The pair of half-ranks (1,3) also occurs, and it gives only 128−32−8=88. Since 255·88=22440 is below 2·58·198=22968, the two normal forms A=0 and A equal to the first pair do not cover a word of weight 58 or 62 all of whose directions have half-ranks (1,3) or a pair with bound at least 96. Weights through 54 are covered, because 2·54·202=21816<22440. [The classification at 292](form292.md) records this gap and repairs it with a third normal form, and the scan in that normal form finds no further coset. The table of this note and the ten-bit classifications that rest on it are therefore unchanged.

## Finite calculation

The first routine takes the 2^20 possible D' modulo a group of changes on y. For each nonzero v use the symplectic transvection y↦y+⟨y,v⟩v, with a translation by v if q₃(v)=0. This affine map fixes q₃ exactly. When A is the first pair use only v supported in that pair or in the remaining four-space. Thus the chosen polar of A is preserved. The action on D' is the degree-three part after substitution into C₃+D'. The offset comes from C₃ and the linear substitution on cubics from the transvection. The code computes the cubic coefficients by summing over coordinate three-spaces. Union of each element with its images gives 18 and 484 representatives respectively. Only equivalence within components is needed.

For every remaining pair D',B' the program sums the derivative bounds over all directions. For each direction v, choose the first coordinate vector pairing to one with it, delete that vector and its symplectic partner, and project the other six basis vectors into the perpendicular of v along the chosen vector. They give a symplectic basis of the quotient. For each pair of these vectors the third finite difference with v at zero gives the entry of the first polar matrix. The other matrix differs by q₃. This leaves 12535 and 11584 candidates in the two cases.

Finally fix the pure quadratic correction on y, in 2^15 ways. On the four sections ab=00,10,01,11, the quadratic corrections to C₃+D' in y differ from the first by B', A and B'+A+q₃. The four linear corrections must sum to zero, and all four constant corrections are free. The code tabulates the 64-point Walsh transforms, chooses the first three linear corrections freely, and tries all sixteen choices of constants. Partial sums are discarded only when the sum of the remaining absolute peaks cannot bring the signed total to 256−2·62. This enumerates exactly all corrections in the stated range. The printed counts are counts in this possibly redundant list of normal forms.

The check also records one refinement used at weight 1024. For each representative with minimum 46 repeat the last scan with cutoff 74. The list has 1123 entries, and any entry of weight 66 differs from the minimum by a polar of rank two. This rules out the pair 46,66 with rank-four difference. The assertions about larger weights in that scan are supplementary.
