# No constant quadratic class map for the single triple

Continue with [the single-triple reduction](triple.md) at rank four, weight 1280. For H=abc we show the common linear part of the two maps of internal quadratic classes **must be nonzero**. The small finite comparison uses [check_triple_extra.py](check_triple_extra.py) with assertions enabled.

Assume both maps are constant. By the preceding reduction, after normalization

    J = δ(v) + Vⱼ(x)·v + Uⱼ(x)·u + Cⱼ(x),

where the subscripts denote the J side, v has three coordinates and u has four. Normalize F to the representative with g pairs and r mixed products from that proof. Write its linear coefficients as V,U. They differ from Vⱼ,Uⱼ by affine functions. The map (Vⱼ,Uⱼ) has degree at most two and is nonzero somewhere.

Write s for the number of indices where Uⱼ is nonzero and N for the number where (Vⱼ,Uⱼ) is nonzero. Recall w≥416. Each of the s cells has weight 64, and the other N−s cost at least 48. In particular

    w ≥ 256 + 32N + 16s.

At least n=16−(w−256)/32 cells have weight 16, thus are δ(v). If s>0, then s≥4 and w≥448. If s=0, w is a multiple of 32.

The previous cost bounds use a budget of 5808. Write p for an active P weight. For g=0 its quartic depends only on U, consisting of a common form plus abc times U·u. Thus unless U takes one fixed value, p≥8. On an active group we can always add 12p to the peak or zero-frequency estimate, ignoring that estimate when it is negative. Further, if φ=T(−1)^F has Fourier support of size at most 512, the shifted bound gives

    7(w+h)+12∑ p+16 ≤ 128(2√(512·5/8)+1/2) < 4644,

where h sums the six inactive F weights. The same bound with 512 replaced by the actual support size is valid.

## Two or more mixed products and the full pure rank

The pairs (g,r)=(1,2),(2,0) are excluded immediately. With the respective p bounds 4 and 6 the F cost alone is at least 2912 and 3024, exceeding 5808−7·416=2896.

For (g,r)=(0,2),(0,3) some active P has vanishing quartic since otherwise ten charges of 96 plus 7(w+h) exceed 5808. Take this active cell. On each of the seven v hyperplanes avoiding the center of δ, the quartic contribution from X must cancel the divided square of the restricted quadratic F. The corresponding Z contribution is identical. For r=2 the polar rank is four on at least four such flats, those where the defining form lies outside the span of the mixed v factors. For r=3 the polar rank is four on all seven. Each of these restrictions of R in a minimum J cell costs at least four ones. By multiplicity four, the minimum cells therefore add at least 48n or 84n respectively to the odd cost beyond 7w.

This already excludes r=3. For r=2 and s=0 a nonconstant U is affine and gives p≥8 on at least four active cells. Thus

    7(w+288)+48n+4·96 > 5808.

A constant U gives support at most 512 for φ, impossible by the shifted bound. For s>0 the number of minimum J cells is at least n+s/2, since each of the s cells costs 48 extra points. Thus 7(w+288)+48(n+s/2)≤5808 requires w<480, hence s=4 since a nonzero quadratic component has weight four or at least six, and distinct such planes have union at least six. The four cells of weight 64 cost 192 extra, so the other twelve have minimum weight 16. The budget now leaves less than 96. Hence U is constant on the ten active indices. But Uⱼ is a fixed nonzero vector times a plane indicator. This cannot agree with an affine function on all active indices, since a plane meets the active set in at most four points and a nonconstant affine bit is one there at least four times. In the equality case that affine bit has four active and four inactive ones. The four active ones in its hyperplane cannot form a plane, since their complementary four inactive points would then be a plane as well. A plane disjoint from the active set is also impossible.

## One pure pair and one mixed product

Here (g,r)=(1,1). The degree-five part of P is abc u₃u₄. A weight-four support is an affine plane whose direction annihilates those five coordinates by the top term. The quartic terms of its indicator therefore use only these five coordinates. Weight six is impossible. Indeed six distinct points with vector sum zero affinely span dimension four. They have no four-point plane among them, and any five are affinely independent. The affine evaluation space on the six points is the whole even-weight subspace. Its Gram rank is four, contradicting rank two from the degree-five part. This same argument about p applies to (1,0).

If all active weights p are at least eight, then 7(w+288)+10·112 is already too large. Thus one active cell has p=4. In the sign expansion the mixed product v₁u₁ and pair u₃u₄ contribute v₁u₁u₃u₄. No other sign contribution has three u coordinates. Consequently the common quartic contribution from Z must have this coefficient, and the coefficients of the analogous products with v₂ and v₃ must vanish. On the six v hyperplanes avoiding the center whose defining form is different from v₁ this gives a nonzero quartic. As above, the extra odd charge is at least 72n. Now 7(w+288)+10·56+72n exceeds 5808.

## The zero F class

For g=r=0 the F cost before refinements is 2432, from six weights 16 and ten peak charges 176. Hence w≤482 and N≤7. The values of (Vⱼ,Uⱼ) span dimension at most three, and at most one if N≤5. Indeed for span dimension k, summing weights of the nonzero functionals on these values gives 2^(k−1)N≥4(2^k−1).

If N≥6 the spare is at most 240, so at least five inactive F linear parts must attain the unique optimum, since any change costs at least 224. Those five indices span the index space. Since the two linear parts differ by an affine map, all F linear parts are in a translate of the span of the J linear parts. Thus ten active peaks use at most eight frequencies. Two coincident peaks add 256, impossible. For N≤5 the spare is at most 464 and at least four inactive linear parts attain the optimum. They span an index hyperplane, so the active peaks now use at most four frequencies. Two disjoint coincident pairs add 512.

## The single mixed product

Let g=0,r=1 and e the u₁ frequency. The inactive minimum 32 and active peak charge 32 give baseline 1664. At an inactive cell, U=e adds at least 112, while U outside {0,e} adds 224. In an active cell U=e forces weight minimized over the constant to be 48, adding 80 by the zero-frequency bound. For a fixed U the peak choices range over only four pairs of frequencies since the peak set before the linear shift is a line in the v frequencies. Five occurrences of the same U force a repeated peak. A repeated pair adds 256 over the baseline, hence at least 96 over the previous charges even after dropping the two possible additions of 80.

The projection of U modulo e must take at least three distinct active values. Indeed each such value allows internal Fourier support of size 16, hence support of size 256 for φ after the four index bits. One value is immediately impossible by the shifted bound. For two values, if s=0 then this projection is affine and nonconstant. At least two inactive values are nonzero, adding at least 448 to the weight cost. This exceeds the bound of 4644. If s>0 then w≥448. A split with at least two on each side adds at least 192 from p in that shifted bound, again too much. A split 9 and 1 gives the stronger upper bound 64+256√16(√9+√1)=4160 by applying Cauchy separately to the two disjoint supports. The squared norms of the two pieces of φ are 9/16 and 1/16.

If s≥6 then w≥544, leaving at most 336 over the baseline. Each inactive U outside {0,e} would already add 224 and the three projected active values force at least two p charges of 96. Thus the projection is zero on the inactive set. No active U can occur more than six times. Otherwise a linear functional on the projection annihilating the most frequent value but detecting another would give a nonzero quadratic bit supported on at most three points. Four p charges of 96 are impossible.

For s=0 or 4 use the finite comparison below. It excludes all cases within the respective allowances 1232 and 1008.

## The single pure pair

Let g=1,r=0. Here U and Uⱼ will denote only their projections away from the paired coordinates. The inactive minimum 40 and active charge 56 give baseline 2240. Nonzero U adds 168 on an inactive cell. When p=4 the quartic part of P uses only v and the paired coordinates, as shown above. Therefore U must equal a fixed value, by the contribution abc times U·u. Each active departure from that value adds at least 56 since p≥8.

If projected Uⱼ is zero then U is affine. A constant U gives support at most 512 for φ and is impossible by the shifted bound including ten p charges. A nonconstant U is nonzero at least twice on the inactive set and departs from any fixed value at least four times on the active set. The additions total at least 560, forcing w=416 and leaving at most 96. Hence exactly two inactive U values are nonzero, and the other four inactive cells attain the optimum since any further departure costs at least 112. These four span the index hyperplane U=0. At w=416 the J linear coefficients span at most one dimension by the earlier support argument. Thus the v coefficients of F on that hyperplane take at most two values. Among its four active cells two therefore have a common peak, because the paired coordinates span the entire peak space of the unshifted sign. Two such peaks add 160 over the baseline, impossible.

Otherwise the support of projected Uⱼ must be a plane, since six cells of weight 64 are unaffordable. The comparison below leaves at most 208 spare and at least five optimal inactive cells. Since 208<7·32 the only departures of J from the minimum can lie on that plane. Its vector of internal linear coefficients is thus a constant vector times the plane indicator. The v coefficients of F take at most two values by the five spanning inactive indices. Some active U occurs at least six times by the comparison. Three of these active indices share a peak, adding 240 over the baseline. This finishes the proof.

## Finite comparison on a plane

[check_triple_extra.py](check_triple_extra.py) takes the inactive set to be 0,1,2,4,8,15 by affine equivalence. Indeed the absence of a four-point plane implies any five span, and the six sum to zero because their pair differences exhaust the nonzero vectors. It enumerates all index planes up to permutations of this cap and checks coverage of all 140 planes.

In the single mixed case U has four coordinates, and the vector e is fixed. In the single pure case use the two projected coordinates. In each case U is an arbitrary affine function plus the plane indicator times a fixed nonzero vector, with the affine case alone also checked for the mixed product. Up to basis change the nonzero vector is either e or a second basis vector in the mixed case, and is a first basis vector in the pure case. Enumerate the five affine coefficients successively, choosing each within the span already distinguished or adjoining the next basis vector.

The mixed case adds the stated inactive costs, 96 for each active index beyond the largest U multiplicity, 80 for each active U=e, and 96 once if a multiplicity exceeds four. The pure case adds 168 for each inactive nonzero U and 56 for each active index beyond the largest multiplicity. Its spare at w≥448 starts at 432. The script checks the three bounds used above, counting a possible departure from the optimum among inactive U=0 at a cost of at least 112 each.
