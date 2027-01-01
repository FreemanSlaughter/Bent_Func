# One residual polar with an affine radical label

This proof treats offset zero, type 03 and polar span one in the [weight-1088 line comparison](detline1088.md). Write

    F = tuv + Uu + Vv + λw + A

with class bit t, residual variables y on seven bits, and residual polar Q of T of rank six. Put C=Γ(Q), and denote the radical coordinate by z. Write n₀ for the number of active indices on t=0, n₁=136−n₀. The class with 64 active indices has T=z+q up to a change of affine coordinates, where q has polar Q on the six core bits. On the other class T ignores z.

## The finite input

The [checker](check_line03one.py) runs the previous necessary conditions before minimizing over the paired choices. The 12 passing extensions of nine detailed rows have V affine on each class, λ zero on t=0, and U of residual polar R. The allowance is 3264−f−j before any new charges. Here f includes the frequency gain of the prior comparison and j is a lower bound for J. When R=Q one of U,U+V is exactly T on t=0. The table specifies V on t=0 and λ on t=1.

| R type | n₀ | V | λ | Allowance at most |
| --- | ---: | --- | --- | ---: |
| 21 | 64 | 0 | 0 | 122 |
| 30 | 64 or 72 | 28 inactive ones | 0 | 160 |
| 30 | 72 | 24 inactive ones | 0 | 200 |
| 30 | 72 | 0 | 0 | 236 |
| 30 | 64 | 0 | 0 | 326 |
| 30 | 64 | 0 | nonconstant affine | 245 |
| 30 | 64 | 0 | 1 | 392 |

Let ℓ be the triple coefficient of X divided by eight modulo two. It is affine. The [whole-cell parity](mv8.md) on active indices is ℓ at t=0 and ℓ+λ at t=1. Each odd parity costs six. If λ=0 throughout, a nonconstant residual slope of ℓ costs at least 6(24+28)=312, since a nonconstant affine word has at least 24 or 28 ones on the active set according as its size is 72 or 64. In the only such row with allowance above 312, V=0 and U=T on t=0. Then every ℓ one on that half costs at least six, even on inactive cells. There either the constant is wrong for 28, or all F values vanish so the odd mixed coefficient forces an error. Thus the price of a nonconstant slope is at least 384 there. A constant one on an entire active class would also cost at least 384. It follows that ℓ=0 throughout when λ=0.

## Two observations about graph restrictions

Suppose V=0 and U=T on t=0 with n₀=64. Let e be the number of wrong constants on the inactive graph. Its sign exponent is obtained by substituting z=q into A. Write H for the polar of the quadratic or lower z difference of A. The fourth part on the graph is C+QH, nonzero since multiplying by Q gives the six-volume. Thus e≥4 and e is even. We pay 28e.

If e=4 this fourth part is decomposable by the minimum weight equality case for the Reed–Muller code. Its annihilator on one-forms has dimension four. Enumerating the 32768 choices of H by exterior multiplication gives 336 choices each of half-rank pairs (1,2) and (2,1) for H,H+Q and no others. The active graph at z=1+q has sign equal to the sign of the z difference except at four positions. Test at the internal u frequency against the sign of this difference on the active graph. Its normalized Fourier absolute sum on y is at most (2+4)/2=3 by the graph indicator expansion. A further restriction to one t half does not increase that sum. Thus the [active estimate](mv8.md) gives at least

    18·64 − 36·4 − 128·3 = 624.

This replaces the old gain, at most 226 in the two rows where we need this estimate. The increase plus 28·4 exceeds 392. Hence in these rows e≥6 is necessary.

We also use a seven-bit fact. A word of fourth part Γ(Q) has weight at least 16 by two [six-bit sections](allranks.md). At equality it ignores z. Otherwise its z difference, quadratic or lower, weighs at least 16 on the six core bits. Equality forces this difference to be the indicator of a four-flat, and both sections to be supported there. Their fourth parts would then have a linear factor. But Γ(Q) restricts nontrivially to every core hyperplane by rank at least four. The argument applies with any rank-six polar having this radical.

## Vanishing paired radical

Use the [paired transfer](detline1088.md). Let Y be the uv coefficient of X divided by eight modulo two at w=0 on t=0, with residual polar S. On t=1 remove the term −4 before dividing by eight. This gives a correction with the same polar. Completing u,v gives a word E equal to A+UV on inactive indices and to the active mixed coefficient on active ones. Its fourth part is C+Q(S+R). Each active E one costs twelve by the two w slices. Each inactive one costs fourteen. There are at least two inactive ones by the sixth part of (1+T)E.

First take R of type 21. On t=0 the active uv coefficient is Y. A Y one costs twelve on active cells or on inactive cells where U=0, allowing the wrong-constant charge instead. Only 16 cells are exempt. A nonzero quadratic or lower word would therefore cost at least 12(32−16)>122. Thus S=0. Write Q=R+ab as a direct sum. The fourth part of E is Γ(R), the four-volume on the R block. The allowance 122 forces weight eight, since E has even weight and ten would cost at least 124. A minimum word with this top ignores z, by the affine-flat characterization of minimum words.

Consequently the z difference of A on t=1 has polar in the span of R,Q. Indeed in UV the z difference has polar a multiple of R, and in the product of T with the paired correction plus U+V it has polar a multiple of Q since T ignores z and R kills z. Passage to t=0 adds Q by the full fourth part C+tzQ. Thus on the t=0 inactive graph the fourth part of A is C or C+QR. The quadratic U+T has weight 16+64−48=32 and polar ab, so it is supported on one setting of the two pair coordinates a,b. On each of the three other settings U=0 on the inactive graph, and the restriction of A retains the R volume. This costs at least 3·28 in addition to the paired price of at least 100, a contradiction.

Now take R=Q. On t=0 the active mixed coefficient Y+UV agrees with a quadratic or lower word Y′ equal to Y or Y+V since U=T or T+V. Each Y′ one outside the inactive V ones costs at least twelve. If V=0 a nonzero word costs at least 384. Otherwise the paired half always costs at least 100. Thus when V has 28 inactive ones at most five Y′ ones may be outside them, and at 24 inactive ones at most eight. A nonzero Y′ would have to be a minimum weight 32 word, since the next weight is 48. Its five-flat must lie in V=1 since more than 16 points do. On any five-flat at least eight indices are active by the rank of the restriction of Q. At n₀=72 at least twelve are active, since the sign sum on any five-flat is at most (−16+3·16)/4 by the spectrum of T. Both alternatives fail. Hence S=0.

Now E has top C, so it costs at least 196. At n₀=72 it costs at least 208. Indeed at weight 16 the word ignores z and T on t=1 switches with z, giving eight inactive ones. Larger weights are at least 18. This excludes both nonzero V rows. With V=0 and n₀=72, there are also at least two wrong constants at t=0 by the sixth part of (1+T)A, giving 208+56>236. At n₀=64 we have 196+28·6>326 by the graph comparison.

## Nonzero paired radical

Here n₀=64, V=0 and U=T on t=0. Every ℓ one on t=0 costs at least six, and a wrong inactive constant costs at least 22 more if already used this way. Since e≥4, a nonzero ℓ on t=0 would cost at least 384+88. Hence ℓ vanishes there and is constant on t=1. The nonconstant λ row now costs at least 6·32+28·4>245 by its 40 active ones and 32 active zeros.

In the last row λ=t globally. Thus its polar vanishes, regardless of the two numerical rank choices. Start with f=912 and j=1960. We have e≥6 by the graph comparison, and ℓ=t since the other choice costs 432 on t=1. At t=0 the uw coefficient of X divided by eight at v=0 vanishes modulo two. Indeed it is quadratic or lower. On active cells this is the mixed parity since λ=0. On inactive indices all labels vanish. Each one thus costs twelve apart from wrong constants already counted. A nonzero word would cost at least 12·32+16·4>392.

In J use its own origin for t. Write U′,V′,L for its labels. Then U′ has polar Q on each class, V′ is affine on each class and L is affine globally. The uw correction for Z has zero residual polar by order-four divisibility of X+Z. Its triple correction equals t plus a constant, by the same divisibility. We claim a combined J cost of at least 2200.

On the paired class a nonzero affine L costs at least 896+448, with the cost 896+14d otherwise, where d≥16 is the weight of the completed discrepancy. Thus this class costs at least 1120. On the zero class a nonzero affine L or V′ would cost at least 14(64+24)=1232 by restricting U′ to an affine hyperplane. This suffices. So both vanish on that class, and L is constant on the paired class. The value one suffices outright. Hence assume L=0.

If the triple correction of Z is one on the zero class, every cell there with all J values zero costs at least six. If l is the weight of U′ there, that class costs at least 14l+6(128−l)≥1216, since a wrong constant costs even more. Otherwise the triple correction is one on the paired class. At v=U′ all four u,w values of J equal the completed discrepancy. The uw mixed correction on this rectangle is affine plus U′ by the triple coefficient. It weighs at least 56, and outside the d discrepancies it forces a parity point. Using the earlier zero-class bound of 840 the cost is at least

    840 + 896 + 14d + 6 max(0,56−d) ≥ 2200.

Finally 912+2200+28·6=3280>3264. This completes the one-polar case.
