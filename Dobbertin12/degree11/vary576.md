# One varying-radical class at weight 576

Let J be a quartic on eleven variables with fourth part Γ(Q), where Q is alternating of rank ten. Write J=B(x)+zL(x) with z the radical bit and x on ten bits. If J has weight 576 and L is nonzero, there is **exactly one affine class**, represented by

    B=1+σ₃(x)+σ₄(x),    L=x₁(1+x₂+x₃+x₄+x₅+x₆+x₇).

Here σᵢ is elementary symmetric. The sections have weights 232,344. Q is the polar of σ₂ on the core. The normals of L are orthogonal under the inverse polar since the six coordinates in the second are distinct from the first. Thus Q′=Q+pol L on the core is nonsingular by the [argument at 560](vary560.md). The quartic is excluded from the Walsh problem for [balanced T](balanced576.md) and [both biases](biasedvar576.md).

## Two boundary cases

Use the [product bounds](vary544.md) with d the polar rank of L and m=wt L. Nonzero affine L is impossible. The floors at d=2,4,6,8,10 on the weight of B(1+L) are 32,42,42,40,50. Since 576=m+2 wt(B(1+L)), the possibilities are

    (d,m)=(2,256),(2,512),(4,384),(6,448),(8,480).

**Balanced L.** Put L=ab+c on three independent affine coordinates. On each of the four seven-flats at fixed a,b,c=ab the polar Q has rank at least four. At rank six splitting off a radical bit gives at least 2·8 ones by the [six-bit minimum](../spectral/degree9.md), impossible since the four flats must total 32. At rank four the divided square is a volume. Each word weighs at least eight and must attain equality. The normals a,b,c are then totally isotropic under the inverse polar, as the common seven-space has three-dimensional radical. Take paired coordinates with Q=ap+bq+cr+ef+gh. Each minimum word is an affine three-flat indicator with fourth part efgh, hence depends only on e,f,g,h. But the coefficient of pef on each flat is a plus a fixed constant from the cubic terms of B. It cannot vanish on all four.

**Rank eight.** The product weighs 48. The [checker](check_vary576.py) verifies using all 512 simultaneous normal forms that the complementary rank is two. As in [the rank-eight argument at 560](rank8_560.md) use coordinates x on eight bits and y on two, with Q=pol L(x)+y₁y₂ in exterior notation. L has weight 120 on x. Each B section restricted to L=0 has at least ten ones. For two distinct restrictions the sum of their weights must be at least 28. Indeed their difference R before restriction is quadratic or lower. Unless R or R+L vanishes identically, the sign sums of R and R+L total at most 160 by the [two-rank comparison](gap564.md), giving distance at least (136−80)/2 on L=0.

Two disjoint pairs of distinct restrictions would cost 56. Thus if there is any difference, three restrictions coincide and the fourth differs. The sum of the four B sections has polar pol L by the prescribed fourth part. On L=0 the sum therefore agrees with an affine word and is nonzero. Such a word costs at least 64 there by the nonsingular quadratic spectrum, impossible. Hence all restrictions coincide with weight twelve.

By the [sixth-part Gram computation](rank8_560.md), the twelve points span affinely, sum to zero and have linear Gram block equal to the inverse polar. Take nine points to zero and the eight units. The last three are distinct nonunit nonzero vectors a,b,c summing to the all-ones vector. Enumerate them in increasing order. Form G=I+aaᵗ+bbᵗ+ccᵗ, retaining nonsingular G. Since L vanishes on zero and the units it is determined by its polar G⁻¹. The checker imposes L(a)=L(b)=L(c)=0. All 1260 matches have weight 136 for L, a contradiction.

## Minimal transverse section

Replace z by z plus an affine word to minimize b=wt B. As in [the weight-564 proof](gap564.md) the unnormalized transform D of L(−1)^B has absolute peak 576−2b at zero, at least √m. Thus b≤276 except that rank two allows 280. Use the earlier ten-bit lists through [272](form272.md), [276](form276.md) and [280](form280.md).

At rank two enumerate all 697004 affine eight-flats by the two smallest masks in the normal plane and both offset bits. For every match to D(0), the checker finds absolute peak 112. Thus b must equal 232. All 13860 matches there are equivalent. Indeed in the [odd twelve-set description](split10.md) choose a pair, then a disjoint six-set, imposing even parity on each. The pair {1,12} and six-set {2,…,7} give the displayed model. The normal plane modulo complements recovers its unique pair and its unique six-set disjoint from that pair. The 66·210 choices are distinct and transitive by permutation.

At ranks four and six one needs a linear d-space of frequencies on which the indicator transform of B, omitting the origin and multiplied by a quadratic sign positive at zero, sums to

    −N,    N=b+2^(d/2)(b+m−576).

The sign is bent since it is the normalized sign spectrum of L on that space up to scaling. Use the [five-plus-five projection](vary568.md) and the [quadratic sign test](gap564.md) for every b>232. No sign achieves the target. The table counts matches before the peak test at rank two and spaces before the sign test in the last two columns, up to the reduction below at 232.

| b | Model | Rank 2 | Rank 4 | Rank 6 |
|---:|---:|---:|---:|---:|
|232|1|13860|2|3|
|260|1|42|127|302|
|264|1|30|47|262|
|268|1|0|75|232|
|272|1|0|43|56|
|272|2|0|63|51|
|272|3|0|11|47|
|276|1|4|1|68|
|276|2|0|0|49|
|280|1|1|0|0|
|280|2|2|0|0|
|280|3|0|0|0|

At 232 the large frequencies have magnitude 48 and all others at most eight. The targets 392 and 1064 therefore require at least seven and fourteen large frequencies. By the [coset partition](quartic10.md) these frequencies are edges of cliques on the twelve points. The dependent exception at rank six has at most ten edges. In the independent case the sum over cliques of size minus one is at most d. A largest clique of size at most three at rank four or five at rank six would allow at most six or thirteen edges respectively. So a clique of size d is required. Its span has dimension d−1. By permutation take it on zero and the first d−1 coordinate vectors in frequency space.

Use one extra vector. In the even subsets modulo complements representing frequencies this extra vector uses at least one and at most half of the outside positions after possible complementation. Adjust inside the clique arbitrarily subject to parity. Up to permutation take the next k coordinate vectors summed, using zero as the additional point if k is odd. At rank six this gives k=1,2,3. At rank four a seventh edge is needed beyond the six clique edges, forcing k=1 or 2. The checker finds no quadratic sign at rank six and just one at rank four, whose sum is zero and hence is not bent.

Run **python3 check_vary576.py** in the degree-eleven folder with NumPy 2 and assertions enabled.
