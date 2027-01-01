# Two classes with no pure u terms in the single-triple case

Use [the single-triple notation](triple.md) with four index bits, v a triple and u four internal bits. Consider quadratic class maps of common direction dimension one. Here both pure u forms vanish. We show that the two mixed ranks in J are 0 and 1, and **every J cell in the rank-zero half must be the uncorrected triple indicator** in normalized coordinates.

After the normalizing translations, each cell bit has the form

    δ(v) + vᵀD u + V·v + U·u + C.

Write L=(V,U). The two D maps have the same nonzero linear part. The two L maps are quadratic or lower in the index and differ by an affine function. Each C has odd weight. For any of these maps the two classes are parallel index hyperplanes, one with two inactive and six active cells, the other with four inactive and four active. The six inactive points form a cap, so any five span the index space and any four span a hyperplane.

The argument uses [check_triple_one.py](check_triple_one.py) to verify the internal weight table and the short list of costs below.

## Charges and the secondary frequencies

Continue in units of 16 with budget 5808. The J and inactive F weights cost seven per point. For rank r of D the minimum m is respectively 16,32,48,56 for r=0,1,2,3. The active P has degree at most four. Call the common quartic contribution from X and Z divided by eight Ω. Then the quartic term on F is

    Ω + C₂(D) + abc·(U·u),

where C₂(D) has the two-by-two minors of D as coefficients on terms with two v and two u coordinates. Indeed the sign of δ(v)+vᵀD u is the sign of vᵀD u minus twice δ(v). Expand the signs modulo eight, including the linear correction. Thus a nonzero quartic costs at least 12·8=96 from the next parity, beyond the active frequency charges.

A rank-zero active cell costs at least 176 in frequency charges. A rank-one cell D=αβᵀ has two primary peaks of magnitude 1/2 at u frequency U+β, and eight secondary coefficients of magnitude 1/4 at U. Separate the two halves α·v=1 and α·v=0 respectively. The two contributions to the mean of 18−(−1)^F X are separately nonnegative. The first contributes at least 9−8=1 by the internal coefficient bound, giving a baseline charge of 32. For k cells with common U the second gives a further charge

    θ(k)=32 max(0,9k−c(k)),

where c(k) bounds the sum over the sixteen index frequencies of the absolute signed sum of k distinct index characters. Indeed for each of the eight frequencies the corresponding pairing with X is at most c(k)/2 before multiplying by 1/4. For k>0 take n the largest integer of parity k with n²≤k. Interpolating between n² and (n+2)² using the second moment k gives c(k)=16(n+(k−n²)/(2n+2)). Set c(0)=0. We use θ(6)≥512. Two rank-zero cells with identical primary peak frequency add 256 over their baselines by [the two-cell bound](elliptic_pair.md).

For active counts a,b,c,d at ranks 0,1,2,3 charge the baseline 176a+32b and add

    Z = min_{0≤i≤b} [96(b+c+d−i)+θ(i)]

if Ω is zero modulo multiples of abc. Indeed all positive ranks above one have nonzero quartic, and rank-one cells with vanishing quartic share U. Otherwise add M=96(a+b). Here and below additional charges for the parity off J may be used as well.

## Reducing J

Minimizing the inactive and active F charges over pairs of ranks and the two possible inactive counts gives at least 2016. Two distinct matrices cannot both have rank zero. Thus w≤541. Only J ranks 0,1 or 0,2 or 1,1 can remain, since each other pair already costs weight at least 576.

In rank one the optimum for D=αβᵀ requires U=β, V=tα and C=t. Any departure in L costs at least 16 in weight and a wrong constant alone costs 64. On an index hyperplane, deviations from the line of optimal L occur at least twice if nonempty. With no deviations the optimal constant there has degree at most two. Thus J ranks 1,1 raise their baseline 512 by at least 32, since C must have odd weight.

For J ranks 0,2, departures of L on the zero half also occur at least twice and each costs at least 32. A wrong constant alone costs 96. Otherwise L vanishes there, and on the other half L is affine, because a quadratic vanishing on one hyperplane is affine on its complement. Normalize rank two to v₁u₁+v₂u₂. Optimality over constants requires U₃=U₄=0 and V₃=(1+U₁)(1+U₂). A violation therefore occurs at least twice and costs 16 each time. With no violation the minimizing constant V₁U₁+V₂U₂+V₃ has even weight. A wrong constant adds 32. Again w≥544, impossible.

## Cost of a change on the rank-zero half

Now J has ranks 0,1. Assume a change on its zero half. The baseline is 384. We show that either w=480 with U of J affine and V of J in the span of α, or w≥512, where αβᵀ denotes the rank-one matrix. All weights are multiples of 16.

If L vanishes on the zero half, the change costs at least 96. On the opposite half L is affine, so any departure from the minimizing line costs at least 4·16. This proves the assertion here.

Otherwise let k be the support size of L on the zero half. We have 2≤k≤4 since the eight values sum to zero and each departure costs at least 32. Suppose w<512. Then k≤3. If U is nonzero there it is nonzero at least twice, each such departure costing 48. Thus k=2, and the nonzero U has support two. The same nonzero quadratic part on the opposite half forces at least two departures from β there, impossible. Hence U vanishes on the zero half. It is affine on the opposite half and must equal β throughout since otherwise at least 4·16 is added. Departures from the line spanned by α in the opposite V now cost 32 each. For k=3 none can occur, so the projection of V modulo α on the zero half is affine and supported on at most three points, hence zero. But three nonzero values all equal to α cannot sum to zero. For k=2 a nonzero projection on the zero half forces at least two departures on the opposite half by the common quadratic part, again impossible. Thus V is along α throughout. The two departures at zero each cost at least 32. Choosing each minimum would make C equal to the scalar multiplying α everywhere, of even weight. Some constant flip adds at least another 32. This proves the assertion.

For w≥512 at least four J cells remain at the minimum 16. For w=480 at least six do. At w≥512 we also note that if k≥3 then U of J is affine. Indeed a nonzero U on the zero half then costs at least 2·48+32, leaving at most 16. On the other half U must equal β throughout, since a departure occurs at least twice. Thus U on the zero half is affine, and a nonzero such U costs at least 4·48, impossible. If U vanishes on the zero half, it is affine on the other half and cannot depart from β four times with the remaining allowance. The conclusion follows.

## The final list for F

The difference of the F matrices has rank one. For ranks r≤t let n be the inactive count at r, using either ordering in case of equality. The table gives the spare amounts at w=480 after applying Z or M respectively. For w≥512 subtract at least 224 more.

| r | t | n | Z spare | M spare |
|---:|---:|---:|---:|---:|
|0|1|2|16|−816|
|0|1|4|336|−304|
|1|1|2|80|−176|
|1|2|2|−240|−112|
|1|2|4|48|368|
|2|2|2|−528|432|
|2|3|2|−752|208|
|2|3|4|−640|320|
|3|3|2|−864|96|

First take M. An active quartic must vanish somewhere, since otherwise the extra 960 over the frequency baselines is too large even for the cheapest remaining row. Thus Ω modulo multiples of abc matches C₂(D) for a rank-two or rank-three matrix. As in [the single-triple continuation](triple_extra.md), each minimum J cell then adds at least 48 from its off-support parity. Indeed on at least four of the seven hyperplanes avoiding the triple center the restricted polar rank is four, forcing at least four parity ones on each, with multiplicity four.

If a different class of rank at least two fails to match, its four or more active cells add at least 384, impossible together with the J charge. A rank-three match alone costs at least 84 per minimum J cell by the same argument with all seven hyperplanes, excluding the last two rows. If both rank-two classes match then their u factors span the same two-space, since the nonzero exterior square records that space. For w=480 the u coefficient U of F is affine. A nonconstant U adds at least 4·96 in active cells, beyond the minimum J charges, since the vanishing quartics require a fixed U. For w≥512 the spare after the J charges is at most 432−224−4·48=16, so U must likewise be constant on the active indices. Now φ=T(−1)^F uses at most five internal coordinates up to an affine sign. Its Fourier support is at most 512, impossible by the shifted bound since w+h≥480+288.

The remaining M row 1,2 with n=4 must have w=480. The extra J charge leaves at most 80. Thus all four inactive rank-one cells use optimal L, forcing affine U to be constant on that half. The four active rank-one cells there have a shared secondary frequency set and add θ(4)=128, impossible.

For Z, consider first ranks 1,2 with n=4. Here w=480 and all inactive corrections attain their minima. Affine U is constant on the rank-one half by the four spanning inactive positions, hence also on the other half. In rank-two coordinates as above, the v factors of the rank-two matrix include α since the other matrix and their difference both have rank one. Thus V₃ is affine because V of J is along α. The two inactive rank-two points satisfy the optimality conditions over constants. These conditions hold on at least four points of that half since U is constant there and V₃ affine. At a further active point this gives a frequency-zero magnitude 1/4, costing 112 over the parity charge by the zero-frequency estimate, beyond the spare 48.

For ranks 1,1 again w=480. Every inactive linear part is optimal since the spare is 80. The affine U therefore takes the two optimal u values on the corresponding whole halves, by interpolation on the six inactive points. If they agree θ(10)>784. Otherwise at least four parity charges of 96 are necessary in addition to θ(4)+θ(6)≥640. Both exceed the available 2448−1664=784.

Finally consider ranks 0,1. If n=2 then w=480, and all inactive linear parts are optimal. The affine U is zero on the rank-zero half. The projection of V modulo α is likewise affine and zero throughout by the inactive values. Hence six active rank-zero cells have only two possible peak frequencies, impossible with 16 spare.

Let n=4. If U is affine, all four inactive rank-zero points have U=0. Otherwise a departure costs 336, using the entire spare. The other five inactive values would then force the affine U to take its optimal values everywhere, a contradiction. Thus U is constant on each hyperplane. The six active rank-one cells now add θ(6)≥512 in place of the previous 320. This excludes w≥512 and leaves at most 144 at w=480. No inactive rank-zero point can depart from its minimum. The two inactive rank-one cells must use U=β, as two failures cost at least 224. Their v coefficients must lie on the α line as well since a departure then costs 224. Again the projection of V modulo α vanishes throughout. Four active rank-zero points have only two peak frequencies, and one collision costs 256.

If U is not affine we must have w≥512 and k≤2 by the earlier observation about J. Translate the indices of J so its zero class is on the rank-zero half of F. This preserves the affine difference of the linear parts and all numerical bounds used in this case. On that half the J linear parts span dimension at most one, since at most two are nonzero and the values sum to zero. All four inactive F linear parts there vanish by the spare of at most 112. They span the index hyperplane as positions, so modulo the same one-dimensional space the affine difference vanishes on the whole half. The resulting peak collision again costs 256. This proves the restriction.
