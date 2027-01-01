# The disjoint-triple residue is impossible

We finish the [four-section comparison](planes448.md). The surviving forms have phase sign spectrum in {0,±64}. For 041101 the previous argument already suffices. In particular all cases considered here satisfy

    196 + 3(b+c)/4 + j/2 + z₀ + z₁ ≤ 480,    z₀≥1.

The [checker](check_last448.py) uses the same tables as the previous comparison.

## A large odd correction

When c=368 we have b≤9. This covers three of the five forms outright and one possibility for 051000. On every section n·x=m·y=1 the weight a is below the quartic minimum 32, so B vanishes there. Together these sections cover x,y both nonzero.

Put B′=B+δ(x)δ(y), which has degree at most four. Then

    B′=δ(x)P(y,u)+δ(y)R(x,u)

for affine P,R. Indeed remove the terms containing all three x variables or all three y variables by subtracting such a combination, matching the corresponding coefficients. The remainder has degree at most two in each triple. Fixing u and a nonzero y gives a word of degree at most two on x supported at zero, hence zero. Now repeat for y.

On x=0 and y nonzero the slope of B is therefore the slope of P. On this eight-flat correlate Y₀ against the sign of P. The absolute value of the sum is at most 512 since the unnormalized transform of Y₀ takes values 0,±512, and restriction averages those coefficients with signs. At 224 active positions the signed values are −6 except for jₓ occurrences of 2. The other 32 positions contribute at most 256. Thus 6·224−8jₓ−256≤512, giving jₓ≥72. Reversing x,y gives j≥144. This contradicts the displayed bound.

## A common direction on each split

Only 051000 remains. In coordinates u=(s₁,s₂,v₁,v₂,v₃) take

    q=δ(x)+δ(y)+x₂s₁+x₃s₂+y·v.

Each of the 28 splits with n₁=1 has four polars of rank eight, and each of the 21 with n₁=0 has four of rank six. Call these splits high and low. In both kinds the four polars are distinct and all have the vector h translating v by m in their radicals. The dependence of q on v gives the last claim since m·y is fixed on the section. The ranks and distinctness are checked directly.

Yet C cannot be invariant under h. The fourth part of its difference along h is

    x₁x₂x₃ (m·y) ≠ 0.

Indeed the degree-five terms of the sign expansion divided by four that involve v arise from disjoint products of a triple with yᵢvᵢ. Only the x triple is disjoint. The sixth part has no v, and Y₁ modulo eight has no terms of degree above four. Thus for each split at least one C section is not invariant under its own polar radical.

The table leaves c=32,128,320 and even values from 256 through 276. At c=32 at least three C sections vanish on any high split. This would make the corresponding divided squares identical by the shared fourth part. Rank-eight forms are [determined by their divided squares](../spectral/cubic.md), a contradiction.

At c=128 the table gives b≤206 and requires a≥80 on every high split and a≥48 on every low split. Some high split has a=80 since the next allowed value is at least 88, and 28·88+21·48>16·206. All four C weights there are 32. At c=320 we have b≤57 and a≥32 on high splits. Some high split has a=32 since 28·48>16·57. All four C weights there are 80. In both cases all four comparisons are light and force radical invariance, again impossible.

## A rigidity bound in nine variables

For 256≤c≤276 we have b≤121 and the table forces a≥56 on every high split. Since 28·56+21·32>16·121, there exists a low split with a=0. Each of its four C sections has fourth part Γ(P) with P of rank six. Each weighs at least 64, so each weighs at most 276−3·64=84.

In fact a quartic on nine bits with fourth part Γ(P) and weight below 88 is invariant along the radical of such P. For any radical direction its difference has degree at most two on the eight-bit quotient. If nonzero its weight is at most the original weight and must be 64 by the quadratic weight formula. Its support is an affine six-flat. Above it at least 64 points of the original word are needed. The preimage is a seven-flat, and each of the three hyperplanes defined by opposite values of nonzero combinations of its two normals is disjoint from it. On each hyperplane P still has rank at least four, hence the restricted fourth part is nonzero, costing at least 16 points. Each point outside the seven-flat is counted twice, giving at least 24 additional points, a contradiction.

Applying this bound to all four sections contradicts the required nonzero difference along h. This completes weight 448. Together with [the earlier exclusions](boundary.md), every degree-nine candidate must have wt T≥512.
