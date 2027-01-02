# Class I at weight 584 for both biases

Use [the classification](vary584v.md). Class I is J=B+zL with

    B=1+σ₃+σ₄,     L=x₁(1+x₂+x₃+x₄+x₅).

The aim is to exclude t=992 and t=1056 by the argument used at [weight 576](biasedvar576.md), which rests on [the 560 argument](b2scan.md), [its simultaneous comparison](b2dual.md), [the switching estimate](switch532.md), and [the biased channel argument](aff528.md). The second normal here is x₂+x₃+x₄+x₅. At 576 it was x₂+⋯+x₇. Every hypothesis of those notes is checked below before it is used.

**Result.** Class I is excluded at t=992 and at t=1056. Every step is proved below, cited to an earlier note with the statement used, or verified by one of the five programs listed at the end.

## Hypotheses

Write q₀=⌈wt(x)/2⌉−1 modulo two. The following are verified by [the template check](check_low584v.py).

1. The polars of q₀ and q₀+L are nonsingular and the polar of L has rank two. Equivalently the normals x₁ and x₂+x₃+x₄+x₅ are orthogonal under the inverse polar of q₀, since the Pfaffian of a rank-two perturbation is multiplied by one plus their pairing. The weights of q₀ and q₀+L are 496 and 528. At 576 the second weight was 496. This changes which constant appears in the normal form of R below.
2. With Z*=(−1)^(q+q₀)(2⌈wt(x)/2⌉−5−4zL) we have Z*≡(−1)^q+4J modulo eight, and (−1)^q Z* equals one on J=0 except for −7 on

       E = {(x,z) | z=L=1, wt(x)≤2},

   which has six points, x=e₁ and x=e₁+e_j for j=6,…,10. At 576 it had four.
3. The template has sixteen nonzero unnormalized Fourier coefficients on eleven bits, each ±1024. Hence Z−Z* has all coefficients divisible by 1024, its integer multilinear coefficients of order at least five are divisible by sixteen by the character expansion, and V=(Z−Z*)/8 modulo two is quartic or lower.
4. On x₁=0 the core is the pullback of the eight-bit word B₈=1+σ₃+σ₄ of weight 46 under y=(x₂,…,x₉)+x₁₀(1,…,1).

Normalize as in [the switching argument](switch532.md), which needs only that the polar of T is the nonsingular polar of q₀. Thus

    T=q=q₀+constant,   F=A+zM,   M=L+ℓ,   R=q+M,
    D=(X₁−X₀−4M)/8 mod 2,   K=A+M+D+LR,
    V=(Z−Z*)/8 mod 2,   H=V₀+V₁,   W′=wt(V+1_E on J=0),

with ℓ affine and A+B quadratic or lower. Put n,m,u for the ten-bit weights of q,M,R, so n,u∈{496,528} and m∈{256,512,768}. Here m=256 exactly for ℓ∈{0, x₁, 1+x₂+x₃+x₄+x₅, x₁+x₂+x₃+x₄+x₅}, m=768 for their complements, and m=512 otherwise.

The degree statements of [the 560 note](b2scan.md) use only that the polar of L has rank two, through the degree of the lift of M modulo four, and the [sum divisibility](linear11.md). They give that D and H are cubic or lower and

    D=H+Lℓ,    K=B+Lq₀+H     modulo words of degree at most two.

The [paired estimate](switch532.md) is a sum of pointwise inequalities and two Parseval identities. It involves the model only through n, m, u, the weight of J, and the parity charged at J=0. By item 2 this parity is V+1_E. With

    k=wt(A on q=M=0),   b=wt(K on q=M=1),   C=wt(K on R=0),
    d=wt(D on M=0),   I=wt(D on q=M=0),   i=wt(DA on q=M=0),   j=I−i,
    U=q(1−M)(−1)^A,   Δ=64|supp U|−4Σ(|hat U|−16)₊,

it reads

    P = 152n+63232−112·584−16m−96u
      ≥ 224(k+b)+192(d−i)+192W′+Δ
      = 224(C−j)+192d+32i+192W′+Δ
      ≥ 192C+32(k+b)+192W′+Δ.

The values of P are

| n,u | m=256 | m=512 | m=768 |
|---|---|---|---|
| 528,496 | 26368 | 22272 | 18176 |
| 528,528 | 23296 | 19200 | 15104 |
| 496,496 | 21504 | 17408 | 13312 |
| 496,528 | 18432 | 14336 | 10240 |

The bounds Δ≥1024 and k,b≥4 of [the 560 note](b2scan.md) use item 1 only. Its bound k,b≥8 at m=512 uses in addition that L is x₁ times an affine word, so that each level of M splits by x₁ into two eight-flats. The [level bound](aff528.md) gives C≥66 because the fourth part of K is the divided square of the nonsingular polar of R. Also C−j=k+b−i≥b.

## When W′≥28

At m=768 the last form of the estimate needs 192·66+32·8+192·28+1024=19328, above 18176.

At m=256 the four choices of ℓ have masks 0, 1, 30, 31 with constant one only at 30. For both n, [the level scan](check_scan584v.cpp) tests all A=B plus quadratic or lower words through

    k ≤ (P−192·28−1024−224·4)/224.

Every candidate fails 224(k+4)+Δ≤P−192·28. In mask order the numbers of candidates before this last test are 0,8,4,4 for n=496 and 2072,0,40,40 for n=528. The scan is the [6+4 split](check_aff528.cpp) used at 576.

At m=512 we have k,b≥8, so the last form needs 192·66+32·16+192·28+1024=19584. Only n=528, u=496 has enough budget, and there

    max(224(k+8),12672+32(k+8))+Δ ≤ 22272−5376 = 16896,

hence k≤62.

Use the twelve-position reduction of [the 560 note](b2scan.md) on (x, parity x, 0) modulo complementation, now with blocks {1,12}, {2,…,5}, {6,…,11}. The pair and the four-set represent the two normals, so permutations preserving the blocks change L by an affine word. They preserve q₀ and change B by q₀ times an affine word λ. Here q=1+q₀. Adding λ to the transformed quadratic correction reproduces the transformed A on q=0 and multiplies U by a character, so the set of attainable pairs (k,Δ) is unchanged. The [orbit calculation](check_masks584v.py) verifies these properties of the generators and leaves 23 pairs of a mask and a constant, with orbit sizes summing to all 1020 choices.

On M=0, fixing the two normals gives four parallel seven-flats whose offsets are affinely independent modulo the common direction space, since the four values of the product x₁(1+x₂+x₃+x₄+x₅) sum to one. [The switch scan](check_sw584v.cpp) checks this independence, tests all 2²¹ common quadratic parts and four independent slopes, and chooses the best constants for k. As at 576, Δ does not depend on the constants. Over all 23 cases and all choices with k≤62 the least value of the left side is 19200, above 16896.

This excludes W′≥28.

## When W′≤27

Label the core by (x₁, x₂+x₃+x₄+x₅), numbered 0,1,2,3 in binary order, so that label 2 is L=1. The B weights are 44, 48, 68, 72. Off label 2 the cost W′ includes at least the weight of H outside B.

On labels 0 and 1 together, item 4 and the [eight-bit minimum](quartic8.md), which states that every word with the fourth part of B₈ weighs at least 46, show that adding a cubic or lower word cannot decrease the weight 92 of B. The two slices x₁₀=0,1 each map bijectively to the eight bits. Thus the H weights on these two labels sum to at most 2W′≤54. Their common cubic part vanishes by the minimum 32 on each, and both restrictions vanish by the quadratic minimum 64.

Hence H=x₁h with h quadratic or lower. On label 3 a nonzero restriction weighs 64, 96, or at least 112. Its support is a six-flat, a symmetric difference of two six-flats, or has at least 112−72=40 points outside B. Each of the 43180 six-flats meets B on label 3 in at most 34 points by [the template check](check_low584v.py), and 34 is attained. The three costs are at least 30, 28, and 40. Consequently H=Lα with α affine.

On label 2, J=0 means z=B, so W′ counts V₀+Bα+1_E there with E projected to the eight-flat. The first two terms have degree at most five, so they do not change the binary Gram matrix of the support on affine evaluations. That of E has rank six by the checker. Thus W′≥6.

On M=0, substituting ℓ for L shows that D is quadratic or lower. Translate R to

    Q′=q₀+L+[u=496],

which has weight u. As at 576, translation changes the cubic part of K by the polar of R times a linear form, removed by adding R times that form. This preserves C and modulates signs on R=1 by a character. Modulo quadratic terms in K, the slope of α matters only modulo x₁ and x₂+x₃+x₄+x₅. Permuting coordinates 2 through 5 and 6 through 10 leaves the masks 2(2ʳ−1)+32(2ˢ−1) for 0≤r≤2 and 0≤s≤5.

[The level scan](check_scan584v.cpp) tests all K=B+L(q₀+α) plus quadratic or lower words through C=108 at u=496 and C=94 at u=528. These caps are (P−192·6−1024)/224 at the largest budgets. The values found are

| r | s | u=496 | u=528 |
|---|---|---|---|
| 0 | 0 | 66 (two words) | none |
| 0 | 1,5 | 90, 98 | 86 |
| 0 | 2,4 | 98, 102 | none |
| 0 | 3 | 102, 106 | none |
| 1 | 0 | 86, 94 | 90 |
| 1 | 1,5 | 98, 102 | none |
| 1 | 2,4 | 102, 106 | none |
| 1 | 3 | 106 | none |
| 2 | 0 | 94, 106 | none |
| 2 | 1,5 | 102, 106 | none |
| 2 | 2,3,4 | 106 | none |

**If d=0**, then j=i=0 and we need 224C+192·6+Δ≤P. On M=0, R=1 the signs of K and A differ by a character because L=ℓ and D=0 there, so Δ can be computed with K. For every word found, the scan tries all 2048 choices of M=L plus affine, recovers n as wt(R+M), and computes Δ. The only survivors have C=66, u=496, n=528, and α=0 modulo the normals. They occur for one mask of M with m=256 and for 45 masks with m=512, each with both words.

## Positive d

Write D=δ on M=0 with δ quadratic or lower, as in [the 560 comparison](b2dual.md).

* At m=256 the zero set of M is three parallel eight-flats. If the common quadratic part of δ on them is nonzero, then d≥192 and 192d exceeds every budget. Otherwise d is a multiple of 128. But 224·4+192·128+192·6+1024=27648 exceeds 26368, using C−j≥b≥4. So d=0.
* At m=768 the zero set of M is an eight-flat, so d=64 or d≥96, and 192·96 exceeds 18176.
* At m=512 the sign sums give 4d=1024−S(δ)−S(δ+M), hence d=64 or d≥128 exactly as at 560. The argument uses only that M is balanced of rank two. And 192·128 exceeds 22272.

At d=64 the support of (1+M)δ is an affine six-flat by the minimum weight of quartics. The polar of q has rank at least two on it, so j≤I≤48. Then

    224C ≤ P+224·48−192·64−192·6−1024 = P−3712.

This gives C≤82 for n=528, u=496, m=512, and C≤69 for n=u=528, m=512. All other cases give C<66, including m=768. By the table the only possibility is C=66, u=496, n=528, m=512, and α=0 modulo the normals.

In contrast with 576, the budget alone removes d=128 and the value C=86, so the two transform estimates used there are not needed.

## Last comparison

It remains to exclude C=66, u=496, n=528, α=0 modulo the normals, and d≤64. Put

    Q′=q₀+L+1,    Y=B+Lq₀+⌈wt(x₂,x₃,x₄,x₅)/2⌉+1   modulo two.

The [checker](check_dual584v.py) verifies wt Q′=496 and wt(Y on Q′=0)=66. Since Y and Y+Q′ agree on Q′=0, they are the two words found by the scan at mask zero. Write R(x)=Q′(x+h), possible because R and Q′ have the same nonsingular polar and the same weight, and put s(x)=Q′(x+h)+Q′(x)+Q′(h)+Q′(0). By the translation calculation of [the 560 comparison](b2dual.md),

    K(x)=Y(x+h)+R(x)(s(x)+ε)

for a bit ε. The linear form must be s because the cubic part of K is that of B+Lq₀, and a nonsingular quadratic form times a nonzero linear form is nonzero.

Apply the [simultaneous comparison](b2dual.md) with g=4q(1−M)(−1)^(K+L), where q=1+q₀ and M=R+q. Changing ε only negates g. Its hypotheses are the complementary transform supports of X₀+X₁ and Z₀+Z₁, the even local inequality, which the checker verifies again over all residues, the residues Zᵢ≡(−1)^q₀+4(B+iL) modulo eight after a common negation, |Zᵢ|≤17, and Z₀≡Z₁ modulo sixteen where L=0. The last holds because H=Lα. The even side gives a lower bound 224·66+112 wt(M on q=0)+144 wt(q on M=0)−32·64 on the sum of 512+136q−X₀²−X₁²+g(X₀+X₁). Multiply by the supplied positive scale l, add the pointwise minima of l(510−Z₀²−Z₁²)−f(Z₀+Z₁), and subtract Σ max(l|hat g|,|hat f|). The result must be at most l(136·528−2048) by Parseval.

Permuting coordinates inside {2,…,5} and inside {6,…,10} preserves B, q₀, L, Q′, and Y. Up to these permutations there are 2·5·6=60 slopes s. Each [certificate](check_dual584v.json) lists l and then the integer values of f indexed by the weights on the selected and remaining positions of the blocks {1}, {2,…,5}, {6,…,10}, in this order with the last group varying fastest. All 60 cases have positive excess. The minimum scaled excess is 28228 at scale 8. The zero mask gives a negative score in every case, so the test is not vacuous. The cases include the three slopes with m=768, which the budget had already removed.

This excludes W′≤27 and completes the exclusion of class I at both biased values of t.

## Verification

Run in the degree-eleven directory with NumPy 2 and assertions enabled.

    python3 check_low584v.py
    g++ -O3 -std=c++17 check_scan584v.cpp -o /tmp/scan584v && /tmp/scan584v
    g++ -O3 -std=c++17 check_sw584v.cpp -o /tmp/sw584v
    python3 check_masks584v.py | /tmp/sw584v
    python3 check_dual584v.py

The running times are under a second, about five seconds, about two minutes for the switch scan, and two seconds. The level scan asserts the budget arithmetic quoted above, the table, and the list of survivors. All five are run by `verify_584v.sh`, and the output is recorded in `quartic584v_checks.txt`.
