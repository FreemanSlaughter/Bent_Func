# The 110 classes with minimum hyperplane weight at least 288

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Take a lightest ten-dimensional section U of T, its opposite W, and weights m,r,t of successive lightest sections starting at U. Use ordinary Walsh transforms of signs. At each nonzero frequency the absolute coefficients of U,W sum to at most 1408−4m since both their sum and difference occur. This also bounds any pair of parallel sections by averaging over further labels.

The [section and variance bounds](nine648.md) and [fourth moment test at every gap](high680.md) give [13 rows](census704_checks.txt) with m≥288. The arguments for t=56 or 64 in the latter proof use only U and apply unchanged, including r=140 at m=328. At (296,96) the three quadratic weights would be 96,96,104, impossible.

| m | r | Enumeration | Records | Classes |
|---:|---:|---|---:|---:|
|288|96|[Polar forms](high704/net.py)|7,242|98|
|288|112|[Seven-bit quotient](high704/inner.py)|63,620|22|
|296|112|[Extra pairs](high704/m296.py)|72|1|
|304|112|[Mixed slopes](high704/edge304.py)|10,880|4|
|320|128|[Incidences](high704/systems.py) and [mixed terms](high704/large.py)|320|4|

The first two lists share 19 classes. Run `bash verify_high704.sh` to regenerate the [110 representatives](high704_models.txt). Each generated word is checked for weight and peak, then reduced by removing translation periods before [signed Walsh comparison](equiv672.cpp) with constant coefficient scaled to 640.

## Affine factor at (288,96)

As in the [688 proof](class688.md), the four eight-flat weights in U are 0,96,96,96. All eight words are quadratic or lower. The three nonconstant label coefficients of U equal 192, leaving magnitudes at most 64 in W. Its four sums total 192 and lie between 0 and 96 by inversion. Quadratic sums give (64,64,64,0) or (64,64,32,32).

Put the zero word at label 0, U at 0 through 3 and the displayed sums at 4 through 7. Permute W by a change of the two internal labels and a shift on W. The polars depend linearly on the labels, the linear terms sum to zero and constants are unrestricted. Take the [four ordered forms](class672.md#weight-288-with-an-affine-factor-in-v) for A,B at 1,2 with A,B,A+B all of rank four. The support of C at 4 adds at most two dimensions because A+C has rank four. Choose its intersection with the joint support, extend by new coordinate axes and try every nonsingular form on this four-space. Use shears preserving A,B as at 688. Test the ranks at 5,6,7 allowing any singular polar at a zero sum. Directions outside the joint support are periods on the first seven words by nonzero sums and therefore on the last by the linear-term condition.

Fix positive completions at 1,2,3,4 by translations affine in the labels, possible since those four points are affinely independent. Further translations in their radicals preserve these words. Set the binary pivots of this action on the two linear terms at 5,6 to zero and try all remaining positive completions. The last linear term is forced. Try both constants at zero sum.

## Disjoint triples at r=112

Write A=[x=0]+[y=0] on two triples. An affine factor would force m≥3·112 by the zero-flat argument. Thus the minimum nine-bit word is A with three unused variables. Use the [section sum formula](nine648.md) with k split pairs and ℓ slopes coupled to radical bits, tabulated in the [census](census704_checks.txt). Uncoupled radical directions are periods at a nonzero sum. Each nonzero combination of slopes repeats the absolute sum at its frequency by translation.

**At 288** the [seven-bit comparison](class688.md#disjoint-triples-at-r112) gives U=A+u(1+x·y). Complete pairs on the three extra bits of W. The sum 192 is at most 2^(10−k−ℓ), so k+ℓ≤2. Choose slope spaces B up to inverse-transpose changes on the triples and interchange. Nonzero slopes have quotient U magnitude at most (256−192)/8=8. Translations of the core on W alone and shears of coupled bits by core forms add contractions of the cubic and products with slopes to the quadratic correction. Eliminate these by binary pivots.

For the remaining corrections with seven-bit transform H, sum H(a+b) over b in B with each character of B, covering all constants on coupled bits. The absolute sum must be 24·2^(ℓ+k) after accounting for extra bits. Take a modulo B by translating coupled bits. Fix the sign and test the full bound.

**At 296** the sum 144 in U forces one pair and a translated A, as [at 688](high680.md#two-additional-checks-at-688). Thus U=A+upq with another free bit t. The u sums of W total 208 and differ by at most 224−144=80. The table gives (144,64), (112,96) or (80,128). The pure polars differ by pq.

* With two nonzero polars put sum 144 or 112 first. Its radical is uncoupled. Normalize the first pair to pt by a basis change on p,q and a shear of t. These preserve pq up to linear terms, removable by constant translations of p,q. Clear the column on p by shifting t by a core form. The column on t is zero, pure or mixed, represented by masks 0,1,9.
* With one pair put the paired side first. The t column L has the same possibilities. Together the columns have rank at most two by the table for unpaired sums 96 and 128. With unpaired sum 64 the paired sum 144 forces L=0. Choose the joint span under the stabilizer of L and a basis modulo L for the other columns, padding by zeros. Basis changes on p,q and additions of p,q to t realize these choices.

Core translations on W clear internal pairs in x and y. Translate paired variables on W to remove their linear terms. Allow both linear terms on a coupled radical, taking core shifts modulo L by translating t. Try all 512 cross matrices and core affine terms, then add pq and any affine term for the opposite word. Test both sum and difference.

**At 304** the opposite sum in U is 128. There is no pure pair. Every nonzero coupling slope mixes both triples since a pure frequency has magnitude 96 on A and the bound in U is 160. Rank two requires a constant corrected word on a four-flat. Fixing x₁+y₁ and x₂+y₂ leaves x₁x₂(x₃+y₃). Thus the slope can be taken as x₁+y₁. Both periods persist in W since its sum 224 exceeds 192. Its u sums differ by at most 32 and the table leaves 128,96 since only one extra bit remains. The new 128 slope is mixed by the bound 192 and has mask 9,10 or 18 under the stabilizer of the first slope. The last slope is their sum.

Quadratic parts sum to zero across the four labels. Core translations linear in the labels clear all internal pairs of x,y. Two cross matrices determine the third. Shifting the extra bit by a core linear form adds the cross parts of its products with the two slopes after clearing internal pairs again. Eliminate the pivots of this action, enumerate affine terms and check the full transform. The reduced bounds are 40 in U and 48 in T.

## The last row at (320,128,32)

The first section is δ=[x=0] with x a triple and y five other bits by the cubic minimum. The first two sums are 192,64. Their difference reaches the bound 128 within U so the next two sums are equal, both 64. All three nonconstant label frequencies in U now reach 128, also the full bound. Thus all four sums in W equal 64. Label the eight sections by z on three bits with δ at zero.

Write each word as δ plus a quadratic correction. Clear internal pairs of x by translating x linearly in z. Let P_z be the pure y polar, of rank 2k, and D_z the image of its radical under the mixed matrix, of dimension ℓ. Both polar and mixed matrix depend linearly on z. At z nonzero, summing first on y gives 2^(5−k) times a corrected sum on a (3−ℓ)-flat. Sum 64 leaves (k,ℓ)=(0,1),(0,2),(1,1). Indeed k=0,ℓ=0 would shift a coefficient of magnitude 192 to a nonzero frequency, and k=1,ℓ=0 requires a three-bit cubic sum 4 which is impossible.

At a nonzero x-only frequency the first word contributes −64. In type (0,1) the plane sum 2 is from a nonsingular quadratic so every magnitude is 64. In the other two types the reduced word is constant so precisely D_z contributes magnitude 64. At each frequency the contributing labels form a subspace of size 1,2 or 4. Parseval on the labels gives at most four. Any three affinely independent signs can be aligned by a character up to overall sign, as can four affinely independent signs, violating the peak 128. Thus four must form a plane containing zero.

The rank of z↦P_z is j≤3. Nonzero forms are decomposable and their support planes meet pairwise since every sum has rank at most two. Thus all share a line or lie in a three-space. Indeed a third plane missing the intersection of the first two is spanned by its intersections with them, forcing every further plane into the same three-space. Use the pairs abᵢ, or at j=3 also ab,ac,bc. All basis changes on the quotient of the labels are realized on y, by ordinary basis changes in the first case and duality in the second. Take the kernel as the first 3−j axes.

Enumerate D_z up to changes on x and label changes preserving the kernel. At j=0 each label contributes to at least three nonzero frequencies and each frequency supports at most three nonzero labels. Hence every D_z is a plane and each point occurs three times. Each plane occurs once since the Fano incidence matrix is invertible over the rationals by its row products. The matching from labels to dual points preserves lines by the subspace test, so it is linear. Take D_z perpendicular to z. For j=0,1,2,3 the enumeration gives 1,6,11,6 systems respectively.

For each system solve the binary equations requiring the mixed matrix to send each radical into D_z. On the common radical enumerate the image subspace of the columns as maps from labels to x covectors. A basis suffices up to changes of radical coordinates, with unused bits periods by positivity. On the remaining columns take the quotient by additions of common radical columns and by shifts of y linear in x, which add columns via P_z. Check equality of images. Finally enumerate linear terms summing to zero modulo translations of y affine in z. Constants are forced by the sums. Check the full peak. This leaves four classes, three on nine essential bits and one on ten.
