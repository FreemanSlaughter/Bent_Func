# Small polar spans at weight 1024 with a zu term

Use the [paired notation for F](gram8.md), now with J affine in u,v,z. By [the higher-dimensional comparison](zu8.md) only polar spans zero and one need further work. Here are additional necessary conditions. Prices use the ceiling 6256 in units of 1/56.

## When both M and N are affine

Constant one N is impossible. There is no common inactive zero label, costing 64 in j units. The v difference of π for each fixed u has fourth part C+qR for some two-form R as in the paired proof. At least 30 ones occur at each setting. Even j=46 now exceeds the allowance together with the other charges.

Suppose N is nonconstant and H has positive rank. The common zeros of K,N have size at most 72 by restriction of the nonsingular K to a hyperplane. Thus h≥46 and j≥56. A nonzero affine label of J costs at least 80 as in [the affine second-label argument](zu8.md). Hence the u,v labels of J vanish. Write the uv coefficient of π as

    (1+K)N + U₀(x) + (1+q)L(x),

for a quadratic or lower U₀ and affine L. For constant L the two halves defined by N have quadratic parts differing by rank six. The sum of their minimum weights is at least 56 by the quadratic formula and rank subadditivity, costing 672 above 56(46+56).

Otherwise let Y₀,Y₁ be the uv coefficients of Z divided by eight on the two z slices. Their sum has slope that of L by fourth-order divisibility of X+Z. Write J₀,J₁ for J on these slices. Each Yᵢ+Jᵢ has weight at least 46 by its top C. Thus the total number of Yᵢ ones outside Jᵢ is at least (128+92−2j)/2=110−j. This adds 12(110−j) and 56(46+j)+12(110−j)>6256 for j≥56. It follows that when the sole nonzero polar is in H, N must vanish.

## When N vanishes

Shear u by z to make H affine if M has positive rank. For a=wt K use the same [signed spectrum and simultaneous parity tests](zu8.md) as in the larger polar spans, including their units. Both e and the active parity weight per v are bounded below by the six-form test for K(C+qH)=KC. Indeed either H has zero polar or K has polar q. The complementary dual is K+tr(K)q up to symplectic interchange. If the trace is undetermined use the smaller of the two ranks. At a=0,64 use e≥46,24 respectively, since E=A+qH then retains top C and we can use the three avoiding hyperplanes at 64. When M has type 22 and a=96 the ten zero fibers of K each retain a four-bit volume, giving e≥10.

If M is affine, on K=1 the sign of q is affine up to restriction. Thus use the two shifted spectra of the [zero-frequency comparison](zu8.md). The transform magnitudes of the signed indicator are all congruent modulo eight. The support size is divisible by eight and the number of negative signs is even. Modulation changes this count by a multiple of four since the intersection with a linear half has size divisible by four by the quadratic weights, and the signed exponent times the support indicator times a linear form has degree at most seven. Consequently in bounding the average of t/2+(t/2−8)₊ with mean square a it suffices to test two magnitudes of the same residue, by linearity in the probabilities under two moment constraints.

The [check](check_lowzu8.py) prints 19 rows giving the types of M,H and a. This count concerns N=0 only. Among them only types 14 and 24 survive for a positive-rank H, and then a=120. When N has positive rank the comparison here makes no exclusion.
