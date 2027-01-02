# One period forces a seven-space at every weight from 720

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** In the [degree-nine reduction](../spectral/cubic.md) let T have weight w≥720 and a nonzero period t. On the ten-bit quotient its cubic part A vanishes on some seven-space. Equivalently, on the quotient there is a partition into eight parallel seven-flats with quadratic or lower restrictions. This covers every periodic model in the remaining range, without an orbit list. When two periods are present the [companion theorem](even720.md) gives a seven-space on the **nine-bit** quotient.

## A distance lemma

**Any nine-bit cubic whose top vanishes on no seven-space weighs at least 140.** This applies equally after every quadratic modification.

By [Kasami–Tokura](cubicfactor.md) the weight s is at least 128. On eight-bit hyperplanes no restriction can have a linear factor in its top. Hence the only weight below 64 there is 56, a sum of disjoint triple indicators X+Y. Suppose s=128,132,136, the only smaller possibilities by cubic divisibility. If all hyperplanes weighed at least 64, the absolute nonconstant sign coefficients would be at most 2s−256≤16 by taking the difference of two opposite sums. This contradicts Parseval since 256²+511·16²<512².

Choose a section X+Y weighing 56 and consider its opposite, of weight at most 80. This opposite has the same cubic top on the same six coordinates. If it has a quadratic pair on the two outside bits, complete the pair by translations linear or affine in the six bits. The remaining cubic weighs between 14 and 50 by Kasami–Tokura since its top has no linear factor. The opposite would weigh at least 128−36=92. Without that pair, the two affine slopes on the six coordinates cannot be independent, since at least three quarters of the fibres would be balanced, costing 96. A constant nonzero slope costs 128.

If there is one nonconstant slope α, the balanced fibres cost 64. On α=0 the six-coordinate cubic restricts to a genuine cubic in five bits, costing at least four repeated four times. Equality is necessary, and the restriction must be a single triple indicator. The linear part of α must belong to the span of the three variables of X or of Y. Otherwise the two triples restrict to a common factor times a rank-four quadratic, as seen by using the two components of α as first coordinates in their respective triples. Suppose it belongs to X. Then the opposite restriction has top Y, so its three affine factors have linear parts spanning the Y coordinates. On this same level the first section is Y plus a quadratic on the two remaining X coordinates. Write the X coordinates as α,u,v and let x split the two sections. Thus the full top has the form

    αuv + Y + x(δuv + Q + αL),

where δ is a bit, Q uses only Y coordinates, L is linear and here α denotes its linear part. Indeed all terms in the difference not accounted for by δuv and Q vanish in degree two on α=0. Set α=δx. The remaining top Y+xQ uses at most four coordinates and therefore vanishes on a further hyperplane, a contradiction.

If there is no outside dependence, both sections use only six coordinates. Their weights are 8 modulo 16 since the six-bit sign sums are 4 modulo 8 by the unique disjoint pair of triples. Their sum is a multiple of sixteen, forcing s=128. The full word uses at most seven bits, so there are at most 127 nonconstant sign coefficients, each at most 2s−4·56=32 in magnitude. But 256²+127·32²<512². This proves the lemma.

## Applying the lemma

Assume A vanishes on no seven-space. Every hyperplane of the ten-bit quotient has distance at least 140 from quadratics and lower words, and the quotient itself at least 280. Use [the correction notation](dc704.md) and write q=p+tλ modulo affine terms. By the [uniform exclusion](common704.md) its spectrum is even. Hence

    3c ≤ e ≤ 1792−7D/2,     D ≥ 1+7w/16+3b/4 ≥316,     c≤228.

Here D is a multiple of four by the [support parity](family712.md). For parity weight P other than 512 the upper bound improves to max(1920−4D,1664−7D/2).

### The unused period

Suppose λ=0. Apply the [paired moment](common704.md#the-moment-without-any-bentness-assumption) to U=ΔₜB, V=ΔₜC, two cubics or lower whose sum is quadratic or lower. It gives

    17368−35w/2 ≥ 22b+28c−wt V+9 wt(U+T).

Since c≥wt V and wt(U+T)≥280−wt V, a nonzero V costs at least 18·128+9·280>4768. Thus V=0. A nonzero U would now give b≥(256+280−w/2)/2 by counting its ones off T, impossible using c≥32 by [nonvanishing](../spectral/cubic.md#a-nonvanishing-obstruction). Hence U=0 and 28c≤17368−22w, so c≤54.

On the quotient C now weighs at most 27. It has degree six since degree at most five would cost 32. By Kasami–Tokura it is a minimum word or a product of four affine factors with a sum of two disjoint pairs, since the next possible weight is 28. Thus its top Γ₂(A) has at least four independent linear factors. Choose one such factor a with C vanishing on a=0. The [nonvanishing argument](../spectral/cubic.md#a-nonvanishing-obstruction) applied on that level implies that p there uses at most seven coordinates modulo affine terms. Indeed the restricted top A' has no linear factor and has zero divided square, and the missing fifth coefficients of C rule out all outside quadratic terms.

Write A=A'+aB' with B' a two-form. Then Γ₂(A)=a∧A'∧B', so A'∧B' has at least three independent linear factors. Contracting by an outside coordinate preserves at least two factors, since all factors annihilating that direction remain factors. An outside pair in B' would therefore give A' with a factor after two contractions. A mixed term gives A'∧l with at least two factors for a nonzero inside covector l. This would make A' vanish on a seven-space by restricting to the common kernel of l and a second independent factor. Thus B' also uses only those seven coordinates. The phase p adds at most a and one further linear combination from quadratic terms involving a. Its sign transform is supported on at most 512 positions, contradicting the [correlation bound](../spectral/cubic.md) since √(512·4096)<128+4·316+3·32.

### The coupled period

Let λ be nonzero. Choose U lighter among ΔₜB and ΔₜB+T. By [cross-correlation](cross704.md), wt U<256. Use [the transverse inequality](dc704.md#the-inequality) with V=ΔₜC=U+σp+Q, where σ=λ+ε and Q is quadratic or lower. For any transverse shift let 2k be the polar rank of the shifted difference of U on a level, and vᵢ the weight of V on σ=i. Then

    32D ≤ 8192+512·2^k+4v₁+8v₀,      v₀+v₁≤c.

If U=0 then v₀=0 since otherwise v₀≥128 and v₁≥140. Now k=0 gives a contradiction. If U indicates a seven-flat, b≥16 by the nonzero cubic restriction of T there, also after complementation. Hence D≥328, c≤214. If the normal span omits λ, take a transverse shift preserving U, so k=0 and 8704+8·214<32·328. Otherwise U is quadratic or lower on the levels, so again v₀=0 and k≤1, impossible. A sum of two disjoint triples costs b≥224−w/4 by the lighter choice, giving D≥352 and c≤186. A transverse shift moving just one triple gives k≤1, again impossible.

Finally U is supported on a hyperplane with quadratic restriction of rank 2h, h=2,3,4 and weight u=256−256/2^h. Applying the distance lemma on both sides gives

    b ≥ (u+280−w/2)/2,      D≥360.

If its normal differs from λ, a transverse shift tangent to that hyperplane gives k≤1, impossible even with c≤178. Otherwise v₀=0 as before and k=h. Even h=2 fails since 10240+4·178<32·360.

For h≥3, the two distances 140 round up to 144. Indeed the phase sections have Walsh coefficients divisible by 16 by summing on t, and quadratic additions preserve weight modulo eight by the nine-bit sign expansion. Thus v₁≥144, b≥(224+288−w/2)/2 and D≥376. Now c≤158, and c≤138 unless P=512. In this last case the divided square of the section top must be nonzero by [the constant parity argument](cross704.md#averaging-translated-cross-correlations). Therefore C on σ=0, repeated on t since v₀=0, has degree six and costs at least 16. This gives c≥144+16, the final contradiction.

Run `python3 check_even720.py` for the [arithmetic audit](even720_checks.txt) of both period arguments.
