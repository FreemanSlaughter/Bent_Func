# Weight 464, biased T and nonconstant radical difference

Use the notation and inequalities of the [weight-528 argument](aff528.md), with w=464. Thus in the [symmetric coordinates](tenzero.md) the ten-bit quartic B=1+σ₃+σ₄ has weight 232, the quadratic T differs from Q=σ₂ by an affine word, J=B and F=A+zL. Here A+B has degree at most two and L is nonconstant affine. Write T′=T+L. On ten bits set n=wt T, n′=wt T′, p=(n+n′−512)/2.

Recall that X₁−X₀=4L+8D and Z₁−Z₀=8D′ modulo sixteen. Both corrections are cubic or lower, with D+D′ quadratic or lower. Set

    k = wt(A on T=L=0),      e = wt(A+1+D on T=L=1),
    a = wt(D′ on B=0),       d = wt(D on L=0),
    i = wt(D on T=L=0,A=1).

Both k and e are at least twenty. Write W for the nine-bit unnormalized transform of T(−1)^A restricted to L=0. The even channel R=(X₀+X₁)/2 gives the extra cost Δ=64p−8 Σ(|W|−16)₊ ≥ 0. From the same parity bounds as at weight 528 we need

    Δ + 224(k+e) + 192(a+d−i) ≤ 136n+63488−112·464−256−112(512+p−n)−80p.

| n | n′ | p | allowance |
| ---: | ---: | ---: | ---: |
| 496 | 496 | 240 | 30848 |
| 496 | 528 | 256 | 27776 |
| 528 | 496 | 256 | 35712 |
| 528 | 528 | 272 | 32640 |

## Extra cost from the even channel

Let v denote the normalized transform of R on L=0. Thus |v|≤1. Each entry combines two ten-bit frequencies of magnitude zero or 1/2. The reserved charge for the pair is at least 128|v|. Optimizing 128|v|−8Wv gives the choice u=sign(W) when |W|>16 and zero otherwise. Above the optimized price already used in Δ, we may therefore add at least

    8 Σ ||W|−16| · |v−u|.

Let Y be the unnormalized transform of u. On active points −14≤(−1)^A R≤18. Elsewhere |R| is bounded by twelve if A=1 and sixteen otherwise. For each positive threshold among the violations of these pointwise constraints by Y, take P equal to sign(Y) on violations at least that large and zero elsewhere. Then Σ P(Y−R) is at least the sum S of those violations. By Fourier inversion, with H the unnormalized transform of P, an additional cost of at least

    ceil(8 S · min over Hⱼ≠0 of ||Wⱼ|−16| / |Hⱼ|)

is necessary. The routines called clip use the best such test. Multiplying the signs by a character on active points leaves the test unchanged if inactive signs are unchanged.

## The nine-bit scan

The [first checker](check_tennine.cpp) uses the same six plus three enumeration as at weight 528 to run through the restrictions of B plus every quadratic or lower correction on L=0. It suffices to use T=Q or 1+Q and the two offsets of a normal supported on the first j coordinates, j=2,4,6.

Indeed translation to the chosen quadratic changes B by Q times a linear form plus a quadratic or lower term by contraction of the fourth part. The former can be absorbed on the counted level, leaving an affine modulation on the other level. In the [twelve-point model](split10.md) the affine permutations preserving B induce on differences the permutations of even subsets modulo complements. These preserve the polar of Q, since Q(x+1¹⁰)=1+|y|/2 modulo two for y=(x,parity(x),0). By translating to fix the center 1¹⁰ they also preserve Q, changing B only by the kind of translation correction just treated. A normal of weight m is represented by an even subset of size m+(m mod 2), by appending its parity in the last position. Taking the smaller of this size and its complement gives j. This proves coverage.

The scan uses k≤71 for p=256 and k≤58 otherwise. At p=240 the minima in the three normal classes are 20,34,36. Consequently for n=528 and p=256, if D on L=1 is quadratic or lower we may take these three numbers as lower bounds E for e, using the opposite hyperplane and replacing T by 1+T. In other cases put E=20. At p=256 and j=2 we have k≡2 modulo four, including beyond the cutoff. Indeed varying by a quadratic or lower V changes k by wt((1+T)V)−2 wt((1+T)AV) on nine bits. Quadratic weights are multiples of sixteen, so the first term is a multiple of eight. The second weight is even by degree. Both offsets give minimum 46.

If D′≠0, then 2a=wt D′+wt(B+D′)−232. By the [small-weight gap](../spectral/degree9.md) and the [ten-bit quartic weights](quartic10.md), either a=64 with both words at minimum weight, or a≥78.

* Suppose d>0 and D′=0. Then d≥128 and d≥192 is impossible by the allowance. At d=128 the support on L=0 is an affine seven-flat. Its inactive count I is at most 80, or 72 at p=256. Indeed the rank-eight polar on nine bits restricts with rank at least four. When balanced, either the radical lies in the direction, giving balance there, or projection to the nonsingular eight-space gives rank six. The word K=A+L+D differs from B by a quadratic or lower word. Its weight on T′=0 is k+e+I−2i, at least m=66 or 110 for n′=496 or 528 by the [ten-bit scan](tenzero.md). The price is thus at least 128(k+e)+24576−96(I−m), justifying the cutoffs. The checker uses Δ+224(k+E)+192(128−k).
* Suppose d>0 and D′≠0. Then d≥64 and d≥96 costs at least 12288+192·96+32·20+224·20=35840. At d=64 the support on L=0 is an affine six-flat. The same rank argument gives I≤48, or 40 at p=256. The checker uses Δ+12288+224(k+20)+192(64−min(k,I)) with these upper bounds for I. Even without Δ this forces k≤64 at p=256 and k≤58 otherwise.
* Suppose d=0 and a≥78. Factoring L out of D shows D is quadratic or lower on L=1. The checker uses Δ+14976+224(k+E). This justifies the cutoffs since k=72 is impossible at p=256, j=2.

For the smaller allowance at p=256, the first case already costs at least 24576+224·20 and the third at least 14976+224·66 since k+e is the weight of K on T′=0. Thus the improved E is only needed for the larger allowance. The minimum margins in the three comparisons are respectively 1536, 2240 and 768.

### The case of exactly 64 charged indices in the Z difference

Suppose D′ is nonzero, D vanishes on L=0, and a=wt(D′ on B=0)=64. Then

    128 = 2a = wt D′ + wt(B+D′) − 232 ≥ 128+232−232.

Thus D′ is the indicator of an affine seven-flat by the minimum-weight equality case for cubic words, and B′=B+D′ is a second minimum quartic. Since D+D′ is quadratic or lower, K=A+L+D differs from B′ by a quadratic or lower word. Use the same comparison on K as in the case of zero D′, with 12288 extra units for D′. Only the even-channel test is applicable here, since on L=1 the correction D may have degree two.

In the [symmetric coordinates](quartic10.md) of B′ the linear part of L cannot have weight five or six. To see this let U be the three-dimensional space of normals of the seven-flat. The linear part of L belongs to U. Otherwise restriction to L=0 preserves the degree-three product of the three independent normals, whereas D′ restricts there to a quadratic or lower word. The seven-flat meets B′ in exactly 64 points, since on it B′=1+B. By the character expansion of the flat indicator,

    8·64 ≤ 232 + 48m + 8(7−m),

where m counts nonzero normals in U of Hamming weight 1,2,9 or 10. Indeed those are the only frequencies with absolute transform 48 for the indicator of B′, and all other nonconstant magnitudes are at most eight. Thus m≥6. If a weight-five or weight-six covector belonged to U it would be the only nonzero covector outside these four weight classes. But then it would be the sum of two distinct covectors in the classes. Such sums have weight at most four or at least seven, impossible. Translation to put T+L in the chosen standard form preserves this conclusion about the slope of L.

Here k+e≤104. Translate T′ to Q or 1+Q in the coordinates of B′. Again the translation correction is absorbed on T′=0 and only modulates the other level. By the [second checker](check_tenaff.cpp), on T′=0 the only possibilities below 110 occur at n′=496 and have k+e=66, with K=B or B+T′ after correction. On L=0 we have A=K. The special test in the first checker thus uses T′=Q, sign (−1)^B and all 1122 affine hyperplanes of the allowed slopes. The price 12288+224·66+Δ with clipping exceeds the allowance by at least 864.

## Vanishing corrections on the zero level of L

It remains to take D′=0 and D zero on L=0. Now D=L times an affine word. Use the independent translations of the [zero derivative proof](tenzero.md) to put T′ in standard form and J=B. Common modulation by an affine sign changes D by L times an affine word and preserves D′=0. Shear z by the affine factor of D to make D zero, changing A by D. Thus K=A+L in these coordinates.

The second checker uses the same eight plus two enumeration as in the zero derivative proof, for K=B plus a quadratic or lower word. It keeps all weights k+e on T′=0 up to 159 for n′=496 and 145 for n′=528. Before any further tests it checks pointwise that every weight below 110 at n′=496 is 66 with K=B or B+T′. There are 17064 and 4330 records within the respective cutoffs. For each, try all 2046 nonconstant L and charge 224(k+e)+Δ. For weights 110 and 114 add the clipping bound. Except at weight 66 add the [odd channel test](aff528.md) on L=1, disjoint from the restriction used for clipping. No case above weight 66 survives.

## The sparse lift at weight 66

Here T′=Q. If K=B+T′, negate X and interchange z=0,1 on both halves. This adds T+L to A and preserves the difference 4L modulo sixteen. Hence take F=B+L+zL. Put v=wt x, b=v mod 2 and χ=(−1)^(b+L). Multiplying Z by −χ and X by χ gives Z′ and X′ with

    Z′ ≡ d₀ = v+b−5,      X′ ≡ g = v−b−4 + 2(−1)^b L(−1)^z    modulo eight.

These follow directly at L=0 and L=1 from T=Q+L and J=B. The quotients (Z′−d₀)/8 and (X′−g)/8 have degree at most four modulo two, and their sum is cubic or lower. Indeed X′−Z′ has order-four coefficients divisible by sixteen by the original lifting property of X+Z, preserved under affine changes and signed character modulation. The same holds for g−d₀ by writing 2L as one minus its sign.

As in the [zero derivative proof](tenzero.md), let a be the combined number of odd quotient entries, c the combined number of zeros and e the number of entries of absolute value three. Larger magnitudes are impossible. If a>0 then a≥256, by the cubic minimum for the sum, or twice the quartic minimum when the sum vanishes. Exceptions counted by e require |g|≥6. At weights 0,1,8,9 at most one z per x qualifies, and at weight ten at most two. Thus e≤68.

The normalized spectra of d₀ and v−b−4 share twelve characters of magnitude 1/2. The extra part of g has two new z characters of magnitude one. The mean squares of d₀ and g are three and five. Disjointness therefore gives E[X′g+Z′d₀]≤4. The same square expansion gives

    2048 = 2016 + 8 E[X′g+Z′d₀] − 3a/8 − c/2 + e.

If a>0 this is impossible. If a=0 then e=0, and the transported zero of X gives g=0 there by divisibility by sixteen and |g|≤8. Thus c≥1, again impossible.
