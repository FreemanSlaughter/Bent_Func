# A divisibility condition at larger fixed-radical weights

Use [the zero derivative setting](tenzero.md) with T biased, but allow any of the remaining weights w≥536. We assume that T,F,J are independent of the radical bit z. Write n=wt T, l=wt((1+T)F) and w=2 wt J on the ten core bits. Then

    w ≤ 664 at n=496,    w ≤ 680 at n=528,
    X₁−X₀ ≡ Z₁−Z₀ ≡ 0 modulo 32.

In particular, each difference divided by 32 has values 0,1,−1. Their supports have combined size 1024 by Parseval in the odd channel. Their reductions modulo two have degree at most five, and the sum has degree at most four.

## Uniform discrete estimate

The congruence of the ten-bit transform of T(−1)^F to four modulo eight in [the discrete estimate](tenzero.md) still holds. Starting with the symmetric minimum B in coordinates putting T=σ₂ or 1+σ₂, we may now add any cubic or lower V to B. The change of the weight on T=1 is wt(TV)−2 wt(TVB). The first is divisible by four by taking the half-sum of the weights of T,V minus that of T+V. Cubic weights on ten bits are divisible by eight by expanding the sign as a product over monomials. The second weight is even by degree. Thus the change is divisible by four. This also shows l≡2 modulo four.

After the discrete estimate of 80n+1024, 224l for the inactive F ones, 112w for the J ones, and 256 at the origin, there remains an allowance

    R_n − 112w − 224(l−66),     R_496=75200, R_528=76992.

All unspent defects are nonnegative. Specifically on active X use the residual 256−(X−2(−1)^F)² after charging the linear estimate. On inactive X and on Z the residuals are 256−X²−112F and 256−(Z−r)²−112J respectively, deducting separately the 256 already used at the zero of X. Since l≥66 and w is divisible by eight the weight bounds follow.

## Two successive differences

First put D=(X₁−X₀)/8 and D′=(Z₁−Z₀)/8 modulo two. These are cubic or lower, with D+D′ quadratic or lower, by the integer coefficient divisibilities. Write d=wt D and d′=wt D′. Each D one outside the l inactive F ones costs at least 192. Each D′ one outside J costs at least 192. Thus, since J+D′ has weight at least 232, we need

    192 max(0,d−l) + 192 max(0,(d′+232−w/2)/2) ≤ R_n − 112w − 224(l−66).

A nonzero pair has either d≥256, d′≥256, or both d,d′≥128. In each case the comparison already fails at l=66 and w=536, with R_n=76992. The right side decreases faster than the left in each variable. Thus D=D′=0.

Next use H=(X₁−X₀)/16 and H′=(Z₁−Z₀)/16 modulo two. These have degree at most four and their sum degree at most three. Each one costs at least 128, rising to at least 256 outside the inactive F ones on X and outside J on Z. Indeed for each pair the two centered values differ by exactly sixteen. At the exceptional positions both are four modulo eight, so at least one has magnitude four. Elsewhere they are multiples of eight, with sum of squares at most 256. This last estimate counts before deducting the origin charge, which may now overlap.

If H and H′ are not both zero, their combined weight is at least 128 by the cubic minimum for the sum or twice the quartic minimum. Even allowing for a possible overlap of 256 at the origin, this needs at least 16128. The allowance at w≥544 is at most 16064. At w=536 only n=528 and l=66 can survive. The allowance plus 256 is then 17216, at most 832 over 128·128. Hence at most six ones can occur outside the indicated sets. If H≠0 it has weight at most 72, so by the [low-weight theorem](../spectral/zero.md) it is the indicator of a six-flat. The restriction of T there has polar rank at least two, hence at least sixteen active positions, impossible. Otherwise H′ is cubic or lower of weight at least 128. At least (128+232−268)/2=46 of its ones lie outside J. This also fails.
