# Both biased values of T at weight 560, rank-two variation

Use the [two varying models](vary560.md) and the [degree-eleven conditions](allranks.md). We exclude the first model at t=992 and 1056. The polar of T itself has rank ten.

## Setup and budget

The translation and common sign adjustment in [the switching argument](switch532.md) put T=q=q₀+constant on the core since its polar is nonsingular there. This preserves a zero of X. Write

    q₀=⌈wt(x)/2⌉−1 mod 2,   B=1+σ₃+σ₄,   L=x₁(1+x₂+x₃),
    J=B+zL,   F=A+zM,    M=L+ℓ,    R=q+M.

Here A+B is quadratic or lower and ℓ affine. Put n=wt q, m=wt M, u=wt R on the core. By the polar calculation in the classification n,u∈{496,528}, m∈{256,512,768}. Use Z*, V, W′ and H of [the small-cost lemma](rank2low560.md), so wt V≤305. Define

    D=(X₁−X₀−4M)/8 mod 2,     K=A+M+D+LR.

Replacing LR by MR as in the small-cost lemma does not affect K on R=0. Both D and H have degree at most three. For D, order-four terms in the slice difference vanish modulo sixteen and the lift of M modulo four has degree at most three since its polar has rank two. The z difference of X+Z equals 4M−4L+8(D+H) modulo sixteen up to eight times a quadratic, since Z* has a constant sign factor. As 4M−4L≡4ℓ−8Lℓ, the [divisibility of the sum](linear11.md) gives

    D=H+Lℓ,    K=B+Lq₀+H     modulo words of degree at most two.

Use the counts

    k=wt(A on q=M=0),    b=wt(K on q=M=1),
    d=wt(D on M=0),    I=wt(D on q=M=0),    i=wt(AD on q=M=0),
    C=wt(K on R=0)=k+b+I−2i,
    U=q(1−M)(−1)^A,    Δ=64|supp U|−4Σ(|hat U|−16)₊.

Hats are unnormalized core transforms. The [paired comparison](switch532.md) gives

    224(k+b)+192(d−i)+192W′+Δ ≤ P=152n+63232−112·560−16m−96u.     (1)

Here (−1)^q Z* is 1 on J=0 except on E where it is −7. Thus the parity charged there is exactly V+1_E. The first two terms together are at least 192C+32(k+b), since d−i≥I−2i. The fourth part of K is the divided square of the polar of R, so C≥66 by the [level bound](aff528.md).

## Two further lower bounds

We have Δ≥1024. As in the [digit calculation at 548](delta548.md), Δ is at least the sum of the squared distances of hat U from multiples of 32, divided by sixteen. Put N=q(1−M). Its lift modulo four has degree at most six and U≡N−2NA modulo four. The eighth part of NA is Q P₂ Γ₂(Q), where Q and P₂ are the polars of q and M. It is a nonzero decomposable volume. Indeed the two normals are orthogonal for the inverse polar, so choose paired coordinates with Q=Σ aᵢbᵢ and P₂=a₁a₂. Only the term with pairs 3,4,5 survives.

Expand each character as a product of 1−2xᵢξᵢ. The constant of hat U is divisible by four since |supp U|=(n+u−m)/2 is divisible by eight and NA has even weight. The linear coefficients are divisible by eight by the degree bound modulo four. Modulo sixteen the quadratic coefficients are eight times the complementary two-form to the volume just computed. Higher coefficients vanish modulo sixteen by the degree of N modulo two. Thus either every value is 4 modulo 8, or at least 256 values are 8 modulo 16 by the quadratic minimum. Both give the claim.

Also k,b≥4. The products A(1+q)(1+M) and K(1+R)M have the same nonzero eighth part above, since replacing Q by Q+P₂ does not affect it. Apply the degree-eight minimum.

## When W′≥40

At m=768 the right side is at most 20864, below 192·66+192·40+1024. At m=256 the possible slopes of ℓ have masks 0,1,6,7 in little-endian indexing, with constant one only for mask 6. In each case the [level checker](check_b2scan.cpp) scans all A=B plus a quadratic or lower word through

    k ≤ (P−192·40−1024−224·4)/224.

Every candidate fails 224(k+4)+Δ≤P−192·40. The scan reuses the [6+4 split](check_aff528.cpp). For each of 32768 common six-variable quadratic parts take sixteen six-bit transforms. Slopes must be affine in the four labels, so assign them on an affine basis and infer the remaining slopes. Prune only by the sum of best absolute correlations. Test the signs given by every quadratic function of the labels, taking the better global sign since the cap is strictly below half the size of the tested set.

At m=512 each level of M splits by x₁ into two eight-flats. On each, q and R differ by a constant and their polar has rank at least six. The fourth parts of A and K restrict to its divided square. On the required quadratic level each count is at least four by multiplying by the level indicator to obtain a nonzero sixth part. At rank eight the [Gram bound](../spectral/zero.md) gives ten.

At rank six with the quadratic balanced on the flat, write the quadratic as a+q₆ using a radical bit a. Substitute for a on the required level and fix the other radical bit. The fourth part becomes Γ₂(Q₆)+Q₆P′ for some two-form P′, since the derivative in a has degree at most two. This cannot vanish. In paired coordinates the three coefficients of P′ on the pairs would have pairwise sums one. The six-bit minimum gives four for each of the two slices.

Hence k,b≥8. At n=496 even the maximum budget 20096 fails. At n=u=528 we have P=21888, requiring equality k=b=8. But q=0 on M=0 has size 240. Two unbalanced rank-six restrictions would give a sum of two numbers from {112,144}, impossible. Thus k>8.

At n=528, u=496, the necessary condition becomes

    max(224(k+8),12672+32(k+8))+Δ ≤ 17280,

so k≤64. For the [orbit reduction](check_b2masks.py) write x as (x,parity x,0) on twelve positions modulo complementation, restoring the final zero after any permutation. The value of q₀ is unchanged by complementation since it is half the even weight minus one modulo two. For B the change is q₀ times the bit indicating complementation, as seen at the possible even weights. This can be absorbed into the quadratic correction on q=0, leaving only a character modulation on q=1. Thus the tests on k and Δ are invariant. The two disjoint edges (1,12) and (2,3) represent the normals x₁ and x₂+x₃, so their unordered stabilizer preserves the polar of M. The orbit computation leaves twelve masks.

For each mask the [switch checker](check_b2switch.cpp) fixes x₁ and x₂+x₃ on M=0. This fixes ℓ, leaving four parallel seven-flats. Their offsets form an affine basis of the three-bit quotient since the four values of the product sum to one. The checker verifies common linear coordinates, enumerates all 2²¹ common quadratic parts, and allows four arbitrary slopes. For each of 128 frequencies on the direction space, the eight extensions give every combination of the four signs up to global negation. Hence Δ is independent of the four constants and the best choice minimizes k. The least left side over all scans with k≤64 is 19072, too large.

## When W′≤39

By the [small-cost lemma](rank2low560.md), H=Lα for affine α and W′≥8. On M=0, replacing L by ℓ in D shows that D there is quadratic or lower. Translate R to q₀+L plus a constant. Translation of B+Lq₀ introduces, modulo quadratics, the polar of R times a linear form by contraction of its divided square. Add R times that linear form to K to recover the required cubic part. This preserves C and changes the sign on R=1 by a character. Translation changes H only by a quadratic or lower term.

In the linear part of α discard x₁ and x₂+x₃ multiples, which have no effect modulo quadratics in Lα. Permuting the final seven bits leaves masks 8(2ʳ−1)+j for 0≤r≤7, j=0,2. Use W′≥24 when r>0. The [same level checker](check_b2scan.cpp) scans every K=B+Lq₀+Lα plus a quadratic or lower word. The following are the possible C through 110 for each j.

| r | u=496 | u=528 |
|---|---|---|
|0|66 (twice)|110|
|1,7|86,94|90|
|2,6|94,106|110|
|3,5|98,102,110|106,110|
|4|98,102|110|

If d=0 then C=k+b. Increase the scan cap where necessary to cover 224C≤P−192 min W′−1024. On M=0,R=1 the sign of K differs from that of A by a character since L=ℓ there. Thus Δ can be computed with K. Try all M=L plus affine, recovering n as wt(R+M), skipping only masks already excluded by the budget. The only survivors have C=66, u=496, n=528 and r=0. The [final comparison](b2dual.md) excludes these and all cases with d>0.
