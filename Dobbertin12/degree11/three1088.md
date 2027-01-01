# Weight 1088, some further reductions for varying matrices

Use the [varying comparison](mv8.md) with ceiling 3264. Its check alone excludes d=2 when both images miss zero, and d=1 when both miss zero and their images coincide. Here we give further necessary conditions when d=3. These do **not** exhaust weight 1088.

The [additional check](check_three1088.py) uses the same comparison but for K constant on classes it enforces that the eight constants are the values of a single affine function on the three class bits. On the zero class K=0 costs six per active index and K=1 costs nothing. For K varying within classes the earlier separate estimates still apply. The output is the price, polar dimension, zero prices of J,F, active count on the F zero class and the sorted list of pairs on all eight masks.

**Residual rank four.** Eight rows survive the additional check. In the three of polar dimension zero the allowances are at most 60. The J zero-class label must vanish, since a nonzero affine component would cost 224 instead of 56. On any nonzero J class a nonzero affine λ would cost 112 in place of 28, impossible. The [alternating-slope argument](mv8.md) therefore applies and forces 14·46 in place of 56+7·28, a contradiction.

The row of price 3264 in polar dimension one has all nonzero polars of pair 11. Take coordinates with the first label carrying that polar. The two remaining labels vanish on the J zero class since a nonzero affine costs 224 in place of 112. The three affine radical labels on the nonzero matrices in a₁=0 vanish since 112 exceeds 28. The two-bit shear in that hyperplane therefore forces 14·16 in place of 112+3·28, impossible.

Thus the only residual-rank-four profiles remaining have polar dimension one with nonzero polar Q and 12,16 or 20 active indices on the F zero class, or dimension two with nonzero pairs 11,11,20 and 12 active indices there.

**Residual rank two.** In polar dimension one the nonzero pairs 12 or 21 have prices 3180,3184 or 3208,3240 respectively. Single out the first label as above. On the J zero class the two other labels vanish. Indeed a nonzero affine component would cost at least 224 instead of 112 in the first two rows. In the last two, the union with the first component has size at least (16+12+12)/2=20, costing 280 instead of 168. The three affine radical labels in the hyperplane a₁=0 vanish as any nonzero such label would cost 112 with no corresponding allowance in the bound.

The two-bit shear now forces 224 in place of 112 or 168, leaving only price 3208 at equality. In this hyperplane write the transformed J as

    y(b₁u₁+b₂u₂+L) + D

with b the two class bits and L the first label. The layer y=0 contributes 14 times the weight of D on the seven-space, so equality requires wt(D)=16. The layer y=1 must contribute nothing on b=0, so D=L there and at least twelve of the sixteen ones lie in this five-flat. But on each of the three hyperplanes c·b=1 with c nonzero, D has at least four ones by the residual rank at least four of T on any six-space in the seven-space. Each index outside b=0 is counted twice, requiring at least six outside, a contradiction.

In particular, 17 of the 21 sorted profiles printed at residual rank two remain after these tests. These counts are counts of rank and numerical profiles only.
