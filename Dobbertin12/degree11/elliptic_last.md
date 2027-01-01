# Weight 1280 — finishing the zero internal cubic

By [the preceding reductions](elliptic_high.md), the remaining case has B_J(x)=α(x)B with α affine nonconstant and B of rank two. We exclude this case. Thus in rank four of weight 1280 the common cubic on the seven internal variables cannot vanish.

Use the costs of [the matrix argument](elliptic_variation.md). Write κ=0,1 according as the common internal four-form K vanishes or not. On the two index hyperplanes parallel to α=0, called sides below, the F matrices are constant and sum to B. Let a≤b be their half-ranks and n=2 or 4 the number of inactive indices on the first side. When equal, either assignment is allowed. Use 16 at the origin, 1792+768κ for J, and the following initial F charges in order of half-rank.

* Inactive cells cost 0,224,336,392.
* Active cells cost 320,64,112,224 for κ=0 and 416,160,0,0 for κ=1. In the latter case also charge 112 at half-ranks two and three whenever the divided square differs from K.

For reference, before this last 112 supplement the unshifted allowances in order n=2,4 are

| a,b | κ=0 | κ=1 |
|---|---|---|
| 0,1 | 944,1904 | −784,176 |
| 1,1 | 2032,2032 | 304,304 |
| 1,2 | 1392,1520 | 496,1040 |
| 2,2 | 880,880 | 1232,1232 |
| 2,3 | 208,96 | 1008,1120 |
| 3,3 | −576,−576 | 896,896 |

There is always at least 448 extra for J. On α=0 a nonzero linear coefficient occurs at least twice and a nonzero constant alone costs at least 800 extra. If J vanishes there, the linear vector is α times an affine vector. A component outside the support of B then occurs at least four times, costing 896. Otherwise affine shears remove these linear terms, leaving a constant of odd weight and hence a complementary cell weight costing 448 extra.

## Cases with nonzero K

After this increase only the last four rows need attention for κ=1. At least one active high matrix must have divided square K by the 112 supplement. If K is a rank-six divided square, the eight zero-matrix J cells each cost at least 192 instead of 96, by the quartic weight bound. The other eight each cost at least 48 extra since K has no linear divisor. This exceeds the allowances in the rows involving rank six. Thus K is decomposable with support W of dimension four.

If B is outside W, J incurs the eight surcharges of 48 together with at least 352 more. Indeed the preceding proof of the J increase either uses zero-matrix cells, at least four nonoptimal low cells, or a complementary weight. In the row 2,3 the rank-six F matrix forces B outside W since the other F matrix is on W. The rank-six active cells cost at least 4·112, which together with 384+352 exceeds the allowance. In row 3,3 there is no matching divided square.

For the row 1,2 the low matrix lies on the support of the high matrix since the latter is the sum of two low forms. In row 2,2 if one F matrix were outside W, B would also be outside. The remaining allowance after the above J increases and four 112 supplements is at most 48. The matrices together use at most five coordinates. Indeed the two-space of B meets W since otherwise the second matrix would have rank six. No J linear coefficient outside the joint space can occur with this allowance. Such a coefficient occurs at least four times, costing at least 176 extra each even after the 48 surcharges, exceeding the allowed 352+48. An affine F projection would cost at least 224 further. This contradicts the shifted upper bound 4644 for five coordinates, since even the initial inactive and J cost is 16+2016+2560 before J increases. Thus in all remaining κ=1 cases both F matrices are on W and every high matrix has divided square K.

## Projections and the odd cost

The [integer verifier](check_elliptic_last.py) uses the first four rows for κ=0 and rows 1,2 and 2,2 for κ=1. A bound V for the joint matrix support dimension is 2,3,4,5−κ for half-rank pairs (0,1),(1,1),(1,2),(2,2), respectively, by the preceding support arguments. Let j be the span dimension of the J linear vector projected outside this joint support. Its nonzero positions number at least N=ceil(8(1−2^(−j))) by minimum distance.

On each F side call the projection of its linear coefficients modulo the support of that side's matrix the label. A cell of half-rank k has an internal Fourier support of size 4^k determined by the label, with normalized magnitudes 2^(−k). For a side with n' inactive indices let m be the number of nonzero labels there. Charge inactive weight

    h_side = n' w_k + m(64−w_k),        w=(0,32,48).

Write h for the sum of these two estimates. With m₁,m₂ the two counts, a bound on the number of internal coordinates used by F is

    s=min(7,V+j+max(0,m₁+m₂−1)).

Indeed beyond the joint support and projected J span the F vector is affine, and the six inactive values span and sum to zero.

On α=0 let l be the count of J cells with nonzero linear vector, and c the number of additional constant-one cells. Relative to the initial odd cost, the increase is at least

    (448−96κ)l + (896−96κ)c + 224 max(0,N−l).

Unless (l,c)=(0,0),(0,1),(2,0), this dominates the same expression with l=3,c=0. Here l=1 is impossible by degree. In this large case the verifier uses just the initial active charges and 7h with the new odd bound for the unshifted test. In the shifted test it uses 96 per active cell for which K differs from the divided square and the upper bound

    64 + 256 min(√(10·2^s), (8−n)2^a+(2+n)2^b).

The latter follows from the support and the individual absolute sums. No profile passes.

## Side labels in the remaining three cases

Index the cases (0,0),(0,1),(2,0) by t=0,1,2. For t=0 impose the maximum of 448 and the preceding increase, and otherwise use the displayed increase as given. Call this bound G.

Choose common coordinates y on three bits on the two parallel sides. We may take the inactive sets to be {0,2,4,7} on the side with four inactive indices and {6,7} on the other. Indeed the six inactive points are an affine circuit, so every permutation extends to an affine automorphism. The two sides may thus be taken as x₁=0,1 for the original T, with y coding x₂,x₃,x₄ in increasing bit order.

The two restrictions of the J linear vector have degree at most two and differ by an affine vector. They also differ from the corresponding F vectors by affine terms. Hence for t=0,1 the F labels are affine on each side. For t=2 the two nonzero linear vectors on α=0 coincide by even parity. Writing d for the difference of their indices, every label map has the form

    f(y)=Ay+c+v 1_{0,d}(y).

Translating the line changes the indicator only by an affine function. If j=0, a side whose matrix support contains the joint space necessarily has v=0. This applies to the larger matrix of pairs (0,1),(1,2). For κ=1 and pair (2,2) both projections are then affine with identical linear part.

The verifier lists label fibers and possible zero fibers. For affine maps it enumerates the sixteen row spaces on three bits. For the nonlinear maps it singles out one component carrying the line indicator and varies its linear part over all eight forms. The other rows are represented by their span of dimension at most two. If that span instead has dimension three, the label map is injective on the whole side and on every plane below, so the affine injective entry covers the same data. The possible zero label is represented by any fiber or no fiber. Allowing additional labels only weakens the test.

## Spectral and parity estimates

For a side of half-rank k with q active cells let the positive multiplicities of labels on these cells be p_i, and l₀ the multiplicity of the zero label. Define

    S = 256·2^k ∑β(p_i) − (256/2^k)β(l₀) + 32 l₀/4^k.

Use β(0)=0. The zero-label adjustment applies only to internal frequency zero, retaining the ordinary contribution on the other 4^k−1 frequencies of that label. Indeed for each internal frequency the full transform is an index sum of signed characters with cell coefficients 2^(−k), averaged over the sixteen characters. The triangle inequality permits separate side bounds. At internal frequency zero let M be the combined signed sum including those coefficients for the selected sides. The loss in 256ρ is at least 32 per full frequency occupied by X. Thus the mean contribution there is bounded by 256 times the mean of (|M|−2)₊≤M²/8, yielding the last term by orthogonality. The two S bounds can be summed, and the same reasoning works for any subset of sides.

Write P_min=8q when K differs from the side's divided square and zero otherwise. In the unshifted test use the maximum of the initial active cost on each side and 576q−S+12P_min by 324−X²≥4(18−Y)+192P as before. For κ=1 and k=2 increase the initial zero cost by 128 for each label of multiplicity two. The two cells have identical sixteen-frequency supports and their combined mean correlation is at most 32 rather than 36, giving the stated charge. These comparisons still permit an additional 12 per parity point beyond P_min. For the shifted test use 12P_min and upper bound 64 plus the sum of the two S values, also using the support bound 64+256√(10·2^s).

Use the averaged parities of [the index proof](elliptic_index.md) with the subset of 8−t index cells on α=0 where J vanishes. On each translated side use the whole side for t=0, the seven planes avoiding the exceptional point for t=1, or the three planes avoiding the exceptional line for t=2. In the latter case the planes are parallel to d. Each remaining point is counted 1,4,2 times respectively. On these flats the labels are affine. The restricted polar half-rank is at least k+r where r is the rank of the restricted label map, by completing the cross pairs. For each flat use twice W(k+r) with W=(0,0,64,128,184,232). If T is nonaffine on a fiber of the label map on this flat, increase one of the two terms to W(k+r+1). This uses the two reduced polar forms differing by T on the kernel. The test checks this by parity on two-dimensional fibers, and uses the nonzero polar on a whole three-dimensional fiber. Plane bounds must also be halved since those flats have nine total dimensions.

For t=0 sum over the two sides. For t=1,2 sum over both sides and both parallel planes for each eligible normal. Divide these sums respectively by 4,64,32 to get L. The divisors account for averaging the two polar forms, the choice of side, the choice of parallel plane and its nine-dimensional weight scaling when applicable, and the covering multiplicity. Then

    (c₀−b'/1024)(a'+h/2)+b' ≥ L,     c₀=(8−t)/16.

Here a' charges P off the inactive support, b' charges R on the chosen zero cells. As before any excess of the true inactive weight over h is included at half rate in a'. Initially take a' equal to the sum of the P_min bounds and b'=8(8−t)κ, already counted in the odd minimum. Any deficit in this inequality forces additional parity weight at least the deficit divided by max(c₀,1−(a'+h/2)/1024), by expansion of the product. Add 12 times that lower bound to both budgets. The code uses thirds for the spectral terms and clears denominators for the final comparisons.

No profile passes both budgets. This completes the elimination of the zero internal cubic.
