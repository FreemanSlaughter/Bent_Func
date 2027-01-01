# Higher odd phase ranks with balanced parity

Suppose a balanced function on twelve variables has Walsh peak at most 72 and the parity of Y=W/8 has the form ab+c. Retain the notation of [the balanced parity reduction](balanced2.md). Suppose all four odd phases are quadratic or lower. **At least two have polar rank at least six.** Furthermore if exactly two have rank at least six and one of the others has rank below four, then the odd ranks are (2,4,6,6) and the corresponding even ranks are (4,2,0,0).

## Bounds by rank

Use half-ranks uᵢ of the odd polars Uᵢ and rᵢ of the even polars Rᵢ. Thus Uᵢ=Rᵢ+ΣRⱼ. We use the deficit d, common fourth part D, and correction words Hᵢ,Kᵢ from the earlier reduction. Write r for a single odd phase sign and Yᵢ for its Walsh slice. Its contribution to the correlation upper bound, before subtracting 32 over the four slices, is

    Cᵢ = Σ rYᵢ/32.

The earlier argument gives Cᵢ≤16·2^uᵢ. At half-rank four improve this to 142. Indeed z=hat(Yᵢ)/128 takes integral values from −4 to 4 and the phase transform has magnitude 32 on its 256-point support. Thus 4Cᵢ≤Σ_support |z|. For integers, 5|z|≤z²+6. Parseval gives Σ z²=2(504+Cᵢ−dᵢ) with dᵢ the odd slice deficit. Consequently 20Cᵢ≤1008+2Cᵢ+1536.

From these bounds subtract 32, the origin cost one, and the even support costs at least 7/16 times the quadratic minimum at each rank. At half-ranks 0 through 4 these costs are 0,56,84,98,105. The remaining room must cover the following additional costs.

| D | Cost per even zero polar | Costs per odd polar by half-rank 0 through 4 |
|---|---:|---|
| Zero | 0 | 0,0,24,48,69 |
| A nonzero volume | 24 | 24,24,0,36,60 |
| Other | 36 | 36,36,24,8,20 |

A zero even polar means Tᵢ is affine. If nonzero it alone costs 112. Otherwise the whole Kᵢ is charged. The table follows from the fourth parts D+Γ(Uᵢ), D+Γ(Rᵢ), using the [Gram bounds](elliptic_one.md) restricted to the same nonsingular spaces, with half as many translated copies as on ten bits. For a nonzero quartic the minimum weight on nine bits is 32, attained only by a five-flat indicator. A nonzero fourth part which is not a volume forces weight at least 48. If Hᵢ vanishes at half-rank three or four, the [zero indicator bound](../spectral/zero.md) applied on parallel nonsingular sections costs at least 8 or 20 respectively.

When D is a volume add 16 for each odd half-rank two after the first. Indeed each with nonzero Hᵢ already costs at least 24. For those with Hᵢ=0, the polar images all equal the space of D. Coincident Fourier supports lose at least 64 from the upper bound, which suffices for all these additional charges. Otherwise the zero indicators have distinct fifth parts and all but at most one cost at least 16, as in the earlier balanced argument.

The [rank checker](check_balanced_one.py) orders the odd half-ranks and breaks ties by the even ones. The half-rank of Uᵢ+Rᵢ is independent of i. For any ordering i,j,k,l of the indices,

    Uᵢ+Uⱼ = Rᵢ+Rⱼ = Uₖ+Rₗ = Rₖ+Uₗ.

The checker requires a possible common half-rank between the absolute difference and the sum for each such set of pairs. These are only necessary tests.

## Exactly one large phase

The only remaining rows are

| u | r | D | Room | Table cost |
|---|---|---|---:|---:|
| 1223 | 3001 | Zero | 101 | 96 |
| 2223 | 1110 | Volume | 119 | 92 |
| 2223 | 1110 | Other | 119 | 116 |

In the first row only five units remain. Both rank-four Hᵢ are minimum five-flats, since the next weight costs twelve more units. The rank-two Hᵢ and its zero indicator vanish, giving common fifth part E=0 in any coordinates. The [single-cell argument](balanced2.md) on each rank-four slice now forces a loss of at least four. Specifically, take four coordinates on the polar image and five remaining coordinates. The minimum Hᵢ occupies one cell. The next digit Pᵢ has fifth part the volume of the four coordinates times the radical slope. With at most five positions off the cell, the argument there makes Pᵢ vanish off that cell. Thus the transform on the cell at this slope has magnitude 96 or 160 instead of 128, requiring at least four units of loss. The two losses exceed five.

In the other rows the three rank-two even polars are products on six independent covectors since their sum has rank six. Thus the three rank-four odd polar images consist of the three different sums of two of these planes. For D a volume, either none of the three divided squares equals D, costing 3·24 on these phases, or one does. In the latter event the other two fourth parts are sums of two volumes meeting in two covectors, hence each costs at least 36. Together with 24 on the zero even polar and 36 on the large odd phase this costs at least 132.

For the last row the large Hᵢ must vanish, as replacing eight by 24 already exceeds 119. Thus D is the divided square of the sum of the three even polars. Adding any two-plane product to D leaves a sum of two volumes meeting in two covectors. The three rank-four phases cost at least 108, and the even zero polar costs at least 36. This completes the exclusion, including the [earlier case](balanced2.md) of no large phase.

## Two large phases with a rank below four

The checker leaves only u=1233. The even half-ranks r, room, and possible D are

| r | Room | D |
|---|---:|---|
| 1111 | 95 | Other |
| 2011 or 2101 | 123 | All three types |
| 2100 | 179 | All three types |

If D is neither zero nor a volume, and both large Hᵢ are nonzero, the costs are at least 36+24+24+24 plus 36 for each zero even polar. If a large Hᵢ vanishes then D is a rank-six divided square. The two small phases cost at least 48 and 36, the two large ones at least eight each, and every zero even polar costs at least 48. These bounds exclude this D for every row, even 2100, where the respective bounds are 180 and 196.

At room 123 with D=0 or D a volume, the table costs 120. With D=0 each large correction weighs at least 64 and at most 68. It ignores its radical by the [nine-variable rigidity bound](../degree11/last448.md). With D a volume each weighs at least 48 and at most 52. D must use only the six polar coordinates of each large phase. Otherwise restrict to a nonsingular six-dimensional direction annihilated by one factor of D outside those six coordinates. The eight translates give weight at least 64. Thus on the radical each difference has degree at most two, and on the eight-bit quotient it vanishes by the minimum weight 64.

For either D, take one large phase and a coset of its three-bit radical on which the correction is one. The mean of rYᵢ there is at most five. If Cᵢ attained 128, that mean would be eight. Indeed on the 64 frequencies of the sign support we would have hat(Yᵢ)=8 hat(r), and the mean is an inversion using only those frequencies. Put δ=4−sign(hat(r))z on the support. A unit of δ changes the mean by at most 128/512 and subtracts 1/2 from Cᵢ. Thus the loss is at least six, exceeding the three available units. Only r=2100 with D zero or a volume remains. The two large odd polars then coincide and are the direct sum of the two smaller ones.
