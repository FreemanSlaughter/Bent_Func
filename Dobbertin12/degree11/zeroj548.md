# Closing the switched case at 512

Use [the five-variable reduction](switchpolar548.md) and [the notation at H=0](switchzero548.md). Here u=512, v and H are nonzero, E≤424 and C≤63. In fact E≤272 at n=496 from the two budgets.

## Two possibilities for the slope

Translate e to put M=L+s for a nonconstant affine bit s of y. Use W before this translation. Write e in affine coordinates (α,π). The pure π cubic and every π quadratic coefficient of K vanish on α=Q. They vanish everywhere, since K+A is cubic or lower so each π quadratic coefficient is affine in α,y and Q has degree two.

The π slope on α=Q has coordinates of the form quadratic or lower plus Q times an affine bit. Hence every coordinate has even weight. Each nonzero slope costs sixteen in C. Thus either there is no slope or there are two marked y, with the same nonzero slope. In the latter case every other section on R=0 vanishes by C≤63.

On M=0 we have D=δ+A+K+T for a quadratic or lower T in e,y. This follows from K=F₀+M+D+LR and the [translation calculation](switchzero548.md), substituting L=s in the translated cubic products. Write I for the weight of D on M=R=0, J for its overlap there with K, with subscripts y for local counts. We use

    Eᵧ=6dᵧ+Iᵧ+7Cᵧ−8Jᵧ ≥ 6dᵧ+7pᵧ.

Write K as its value at α=Q plus R times its α derivative. This derivative is quadratic or lower and affine in π. The coefficient of each π variable in it is affine in y. Its linear part is determined by the cubic part of the corresponding slope on α=Q. Indeed multiplication by the top of Q maps linear forms bijectively onto cubic forms in four variables, by writing the nonsingular polar in two paired blocks.

## No marked labels

In this case

    K=c(y)+R(ξ(e)+g(y))

for a linear form ξ in π and deg g≤2. Thus the e polar relative to δ in D on M=0 is fixed. The [minimum pairs](switchzero548.md) give d≥64. Hence p≤5 and c=0 since each nonzero c would contribute at least twelve to p. The y fourth part of K is that of A, so Qg has a fourth term.

We have d≤70, leaving only the pairs (5,3) and (1,7). For (5,3) the preferred e slopes on both levels are unique. Their interpolation is affine in y. The actual slope differs from an affine word by ξ times Q plus the linear part of α times g. This vector has nonzero quadratic part since the two covectors are independent when ξ is nonzero. It must miss at least four times, each adding at least six.

For (1,7) take the e polar zero by absorbing L into s. The unique preferred outer slope must occur everywhere on s=0 since a miss adds at least fourteen. As Q restricted to s=0 has rank two this forces ξ=0 and g affine on that level. Thus g differs from sh by an affine word, for a linear h nonconstant on each s level. The full slope is constant on s=0, so its restriction on s=1 varies by h times the linear part of α. Each of the two resulting values must minimize, since four misses are impossible. Constants must also minimize since a complement adds at least fourteen. Therefore d=64 and E=384+I.

The [checker](check_zeroj548.cpp) finds the eight minimizing inner affine corrections, uses all ordered pairs of distinct ones and takes the linear part of α to be their slope difference. Try either constant in α, all fourteen h, and s of slope 1 or 3 with either offset by symmetry. Interchanging the ordered pair covers complementing h. On M=0,R=1 the sign exponent F₀ is D+sh up to an affine modulation, by the expression for K and the fact that the original L is affine there. At n=528 there are 3136 tables, of which 1568 meet E≤424. The least excess of 32(E+276)+Δ over 32·780 is 3168. At n=496 the cost already exceeds 272.

## Two marked labels

Write θ for the indicator of the two labels and ξ for their common nonzero linear form in π. The expression for K becomes

    K=c(y)+ξθ+R(ξℓ(y)+g(y)+ξ′),

where c vanishes off the two labels, ξ′ is linear in π, ℓ is nonconstant affine and deg g≤2. Indeed θ has a nonzero cubic part by minimum distance, determining the linear part of ℓ as above. At a mark K on R=0 indicates a four-flat of e, meeting M=0 in at most twelve points by the quadratic spectrum. Thus pᵧ≥4 and Eᵧ≥112−12=100.

On M=0 the relative e polar of D varies by the polar of αξ times ℓ. If ℓ varies within each s level, each of the two polars occurs four times on each level, giving d≥64. Then 6d+7p≥440. Thus ℓ=s or 1+s. The fourteen unmarked labels together permit at most 37 ones of D. There are at least six of each level. The outer minimum must be one since the next is five, and the inner minimum must be three since the next is five and 8+6·5>37. After absorbing L into s, the outer relative polar is zero and the inner one is that of αξ.

Take the preferred slopes separately on each level. A miss on an unmarked label adds at least six, and two misses are impossible since 200+6(26+12)>424. Subtracting the preferred slopes leaves an e slope of degree at most two in y. Since at most three labels in all can miss, it vanishes everywhere. No constant can be complemented either. A complement gives weight at least 25, costing at least 150 on an unmarked label or 178 on a mark, compared to a minimum of 6 or 18 on an unmarked label and 100 on a mark. The base 200+6·26 already leaves only 68. Thus d=32.

The nonlinear terms of the e slope come only from ξ times (θ+Qℓ) and the linear part of α times g. Hence both θ+Qℓ and g are affine. On ℓ=0, θ agrees with an affine bit, so vanishes since it has only two hits. Therefore θ=ℓ(Q+r) for a constant r. Also c has odd weight from the y fourth part of K, so is a singleton on one mark.

The checker tries the 336 ordered independent linear forms underlying α and ξ for which δ+αξ has inner minimum three. A constant in ξ is absorbed into the choice of singleton. It tests both constants of α, both choices for ℓ, the above choices for s, both r and both singletons, retaining weight-two θ and n=528. The minimum of E=416+I−8J over all 2688 records is 426. This closes the case.
