# A simultaneous count on three free bits

This handles the difficult phase records of models 3 and 5 in the [boundary list](boundary640.md). It uses both binary corrections on the same fibres. Use the notation of the [phase calculation](high640.md).

Here x has eight coordinates, y has three, T depends only on x and

    q=q₀(x)+y·ν(x),

with ν a surjective linear map to three bits. The cubic T on x has weight 80, hyperplane weights from 32 to 48 and cubic support dimension greater than six. For every nonzero combination v of the slopes the restriction of the cubic top to ker v has no linear factor. These conditions are checked on the records used. Hence each nonzero free derivative of C weighs at least 112 on its ten-bit quotient by the [projected derivative bound](high640.md).

The coefficient of y₁y₂y₃ in both B and C is the same affine function L of x. If L=0 write H_B,H_C for the three coefficients of the products yᵢyⱼ. These are quadratic or lower and

    H_B + H_C = (ν₁ν₂,ν₁ν₃,ν₂ν₃) + an affine vector.

Indeed the integer lifts of the two Walsh halves have common fourth coefficients modulo eight. In the sign expansion the only products contributing two free bits at degree four are pairs of mixed terms. T has no free bit. A fibre with a nonzero quadratic coefficient vector costs at least two points. Call the dimension of the binary span of the three component functions the dimension of H. For dimension r>0 the union of their supports has size at least 64(2ʳ−1)/2ʳ⁻¹ by the quadratic minimum on eight bits and double counting over all nonzero combinations.

## The small odd weight

If L=0 and H_C has dimension at least two, then c≥192. In dimension one all nonzero fibre polars are equal and have a common nonzero radical direction. Its derivative is constant on each fibre, and is one on at least 112/4=28 fibres. Those fibres cost four instead of the baseline of at most two. Thus c≥128+56=184. In dimension zero all fibres are affine. A nonconstant one costs four and contributes 16 to the sum of the seven quotient derivative weights. Constant fibres contribute zero to that sum. Hence 4c≥7·112.

For model 3 the checker uses this argument when c≤137. A constant L=1 costs at least 256. If L is nonconstant, at least 128 points lie above L=1. On L=0 the three quadratic coefficients of C vanish, since one nonzero coefficient would cost at least 2·32 more. Any nonconstant affine fibre on that half would cost at least 4·16 in total since its linear coefficient has degree at most three on seven bits. Even a nonzero function constant on fibres costs at least 8·2 there by degree at most six. Thus C vanishes on L=0. Every free derivative has fourth part divisible by the linear part of L. But each such fourth part is v times the restriction of the cubic top modulo v, so its only nonzero linear factor is v. Two different slopes give a contradiction.

## Model 5

Here the checker uses b≤105, 3b+e≤796 and e<768, so b+c≤265 and c<256. On each of the eight ν levels the weight of T on the five remaining core bits is at most 16. The phase on these bits is quadratic of rank four, with no radical line repeated more than four times. The checker tests these extra conditions before using this argument.

First suppose L is nonconstant. Call its two halves odd and even according to the parity of the fibre weight. If the even half contains t points of T, the odd half costs at least 48+t in b and 128 in c. Thus b≥80 and c≤185. The quadratic coefficient vector of C vanishes on the even half as above. On that half the vector for B therefore has the three indicated product polars, restricted to the half. If the slopes remain independent, its union has at least 56 points by the same double count on seven bits. Hence b≥48+t+2(56−t)≥112. Otherwise two independent slopes remain and the half is specified by ν. Take a combination whose polar is the product of the two. Its weight is at least 32. If it uses a linear term outside the slopes it is balanced, so at least 64−t points are inactive. Otherwise it contains a full ν level, giving at least 16 inactive points. Thus b≥80+32. Both contradict the bound, and constant L=1 is again impossible.

We now have L=0. Every nonzero quadratic or lower word D on x has at least 32 points outside T. At minimum weight 64 its support is a six-flat. The other three translates have pairwise sums of T weights at least 32, and therefore total at least 48. At weight at least 96 use

    2 wt(D outside T) = wt D + wt(T+D) − 80.

The second term is at least 64 by [Kasami–Tokura](cubicfactor.md), since the cubic top has no linear factor and uses more than six bits. A linear factor would persist or the top would vanish on restricting to a slope kernel, both impossible.

* If H_B has dimension at least two, the same double count outside T gives b≥96. Thus c≤169, contrary to the small odd weight argument.
* If H_B has dimension zero, the three polar products of H_C are independent. An affine summand involving any variable outside ν makes that component balanced, forcing c≥256. Otherwise the union of the supports is a union of ν levels of size at least 112, hence at least 128, again impossible.
* In dimension one we have b≥64 and c≤201. Two independent combinations of H_C have independent product polars in the slopes, by taking combinations killing H_B. Both depend only on ν since a balanced component costs 256. Their joint support has at least 96 points and at most 100, so consists of exactly three ν levels. These levels alone cost at least 192 points. On each other level the restriction of C has degree at most four, since the phase there is quadratic. The remaining allowance is below 16, so all five restrictions vanish. Their common fourth part from the lift must equal all five phase divided squares. These are volumes on four-spaces whose annihilators on the five core bits are the respective radical lines. No line occurs five times.

This excludes every record to which the checker applies the fibre argument.
