# Two varying-radical quartics at 560

**Update.** The [subsequent proof guide](progress560.md) gives the current case list and exclusions at 560. This page records the preceding stage.

Assume the fourth part of J on eleven bits is Γ(Q), the divided square of a rank-ten alternating form. Write z for its radical coordinate and J=B+zL in ten remaining coordinates. Suppose L≠0. At weight **560** there are exactly two affine classes. With σᵢ the elementary symmetric functions, representatives are

| Rank of the polar of L | Variables besides z | J |
|---:|---|---|
|2|x on ten bits|1+σ₃(x)+σ₄(x)+z x₁(1+x₂+x₃)|
|8|x on eight bits, y on two bits|1+σ₃(x)+σ₄(x)+(z+y₁y₂)σ₂(x)|

In the first row Q is the polar of σ₂(x), and in the second the polar of σ₂(x)+y₁y₂. In the first row the two covectors x₁,x₂+x₃ are orthogonal under the inverse polar. Adding their exterior product to Q keeps it nonsingular. Indeed a kernel vector must be in the span of the two corresponding vectors under the inverse polar, on which the added form vanishes in either argument. In the second row the sum of the two polars has rank two. Hence the [rank pairs](r10pairs.md) are (1,5) and (4,1). Both rows have section weights 232 and 328. They are inequivalent because the [fourth part determines Q](form276.md), so an equivalence preserves the rank of the polar of the radical difference.

This result concerns only the quartic J. Whether either model can occur in a pair of Walsh halves remains open here. The fixed-radical case at 560 requires ten-bit words of weight 280 and is separate.

## Reduction

The [transverse minimum argument](vary552.md) works with 560 in place of 552. The affine case is impossible and the product floors leave ranks d=2,4,6,8 of the polar of L. Their respective weights m are 256,384,448,480. The [rank-eight proof](rank8_560.md) gives the second row above.

Choose B of minimum weight b among affine transverse sections. The transform of L(−1)^B has peak 560−2b at zero and mean square m. Thus b≤272, with 272 possible only for d=2. The [first ten-bit weights](quartic10.md) and [classification at 272](form272.md) give one model each at weights 232,260,264,268 and three at 272.

## Rank two

Here L indicates an affine eight-flat. The [checker](check_start560.py) tests all 697004 affine eight-flats in each of the seven models. For each it checks the required zero-frequency value, then checks that no larger absolute value occurs anywhere in the transform. At b=260 nine flats pass the first condition and none the second. At b=272 three pass the first in model 2 and none the second. There are no matches for b=264 or 268 or either other model at 272.

At b=232 there are 1485 matches and a single orbit. To see this, write U for the transform of the sign of B. Its constant term is 560 and the three signed nonconstant terms in the flat sum must total 4·96−560=−176. The only available magnitudes are 96,16,0, so two terms are −96 and one is 16. By the [twelve-point description](quartic10.md) the two large normals correspond to edges. They must be disjoint since the sum of edges sharing a vertex is another edge. The [permutation action](split10.md) is transitive on pairs of disjoint edges and preserves B. Send the two large normals to x₁ and x₂+x₃. Their U values are 96 and −96 respectively, forcing the equations x₁=1, x₂+x₃=0. This gives the first displayed model. There are indeed 3·C(12,4)=1485 such pairs.

## Ranks four and six

For b=232 the required magnitudes in the [signed sum](vary552.md) are 456 and 1192. The bounds 400 and 1144 in the absence of a full clique again force the first d coordinates up to symmetry. The checker runs all quadratic signs positive at zero on these spaces and finds neither magnitude with the required negative sign.

For b=264 the thresholds are 616 and 1480. Repeating the projection test in the same checker gives only the two coordinate possibilities at each rank, up to a graph map. For d=4 a nonzero graph map loses at least 80 by the [spanning argument](gap556.md), exceeding 680−616. For d=6 a nonzero graph map modulo the last plane loses at least 8·48, exceeding 1640−1480. The direct sign check excludes both coordinate spaces at each rank.

The remaining transverse weights are excluded by the [260 calculation](b260_560.md) and [268 calculation](vary560_268.md). This proves the two-class assertion.
