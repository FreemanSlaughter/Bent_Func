# The small auxiliary corrections for the biased rank-two model

Continue [the biased rank-two argument](rank2low560.md) at w=560, H=Lα with α affine. This page excludes d>0 and the residual cases of C=66.

Write q₀=⌈wt(x)/2⌉−1 modulo two, L=x₁(1+x₂+x₃), B=1+σ₃+σ₄, q=q₀ plus a constant, M=L+ℓ with ℓ affine, R=q+M, and n,m,u for the weights of q,M,R. Use

    A=F₀,    D=(X₁−X₀−4M)/8 modulo two,     K=A+M+D+LR.

Thus D agrees with a quadratic or lower word on M=0 and K differs from B+Lq₀+H by a quadratic or lower word. Put C=wt(K on R=0), E the set of D ones on M=0, d its size, I its intersection size with R=0, and j the number of K ones on that intersection. Write b for the number of K ones on R=0,M=1. The preceding comparison, dropping Δ, gives

    192W′+224C+192d+32I−256j ≤ 152n+63232−112·560−16m−96u.

Indeed this is the [switching identity](switch532.md) since K agrees with A+M+D on R=0. In particular the left side is at least 192W′+224(C−j)+192d, with C−j≥b. The right side is at most 29056,24960,20864 at m=256,512,768 respectively, and W′≥8.

## Reduction of d>0

The eight-flats obtained by fixing x₁ and x₂+x₃ have constant M when m≠512. On any such flat with M=1 we have at least four K ones on R=0. In fact the polar of R has rank at least six after restriction, and the fourth part of K restricts to its divided square. Thus K(1+R) has nonzero sixth part, the third divided power, as seen by taking three pairs. The eight-bit minimum is four.

* If m=768, M=0 is an eight-flat, so d=64 or d≥96 by quadratic weights. The latter is impossible since b≥12 and 192·96+224·12>20864.
* If m=512, write D=δ on M=0 with δ quadratic or lower. For sign sums S, we have 4d=1024−S(δ)−S(δ+M). If either word is constant, the other is balanced, giving d=0 or 512. Otherwise both sums are at most 512 and their possible positive values are powers of two. The two polar ranks differ by at most two. Thus a sum strictly between 512 and 1024 requires 512+256, giving d=64. Every d≥128 is impossible since 192·128+192·8>24960.
* If m=256, restrict δ to the three parallel eight-flats with M=0. The polars agree, so if nonzero each costs at least 64, impossible. Otherwise d is a multiple of 128, forcing d=128 with E an affine seven-flat. On E the rank of q is at least four, so I≤80. We cannot have W′≥24 since 192·(128+24)>29056. Thus H uses one of the two special masks 0 or x₂, up to terms in α constant on L=1. By j≤I and W′≥8 we have C≤80+(29056−192·136)/224<94. The [level scan](b2scan.md) then forces C=66. As checked below the nonconstant absolute transform values of the indicator K(1+R) are at most 26 in this case. Averaging on the seven-flat gives j≤(66+7·26)/8=31. But 192·128+224·35>29056.

In the remaining d=64 case, E is an affine six-flat by the minimum of RM(4,10) applied to (1+M)δ. The polar of q restricts with rank at least two, giving j≤I≤48. If W′≥24 the allowance 24960 gives C<86 since

    192·(64+24)+224·(86−48)>24960.

Otherwise we have one of the two special masks and C≤48+(24960−192·72)/224<98. In either case the same level scan leaves only C=66.

## Recovering the actual phase on the counted level

Let Q=q₀+L. The scan at C=66 requires u=496 and α of type 0 or x₂. On R translated to Q the two candidates in each type are the corresponding word below and its sum with Q.

    Y₀=B+Lq₀+(1+x₂)(1+x₃),       Y₂=B+L(q₀+1+x₂).

Indeed these have the prescribed form and the [checker](check_b2dual.py) verifies both counted weights. The counts in the level scan show exhaustion. It also checks the nonconstant bound 26 above on each Yᵢ(1+Q).

Write R(x)=Q(x+h), possible by nonsingularity and equal weight. Let s(x)=Q(x+h)+Q(x)+Q(h)+Q(0). In the original coordinates,

    K(x) = Yᵢ(x+h)+R(x)(s(x)+ε)

for a bit ε. Indeed translating the fourth part Γ(pol Q) produces in degree three the product of the polar form and its contraction s by h. Thus the right side has precisely the required cubic and fourth terms. The two words are distinct and exhaust the possibilities by the same translation argument in reverse. In particular the counted support is translated without change of absolute spectrum.

## A simultaneous comparison for C=66 and d≤64

Put U=X₀+X₁ and V=Z₀+Z₁, allowing a common negation of the two Z slices to set their residues to

    Zᵢ ≡ (−1)^q₀+4(B+iL)   modulo eight.

On L=0 we also have Z₀≡Z₁ modulo sixteen since H vanishes there. At each ten-bit frequency the two unnormalized transforms of U,V have exactly one entry ±1024 and one zero. Thus for any integer masks g,f,

    |Σ gU+Σ fV| ≤ Σ max(|hat g|,|hat f|).

Use g=4q(1−M)(−1)^(K+L). On its support K+L=A+D, so changing ε only negates the whole mask, leaving the spectral bound unchanged. Define

    Eₓ=512+136q−X₀²−X₁²,        E_z=510−Z₀²−Z₁².

The sum of Eₓ+E_z is 136n−2048 by Parseval. The local residues give

    Σ(Eₓ+gU) ≥ 224C +112 wt(M on q=0) +144 wt(q on M=0)−32d.

The checker verifies this termwise. On M=1 use 112 when q=0 and 224K otherwise. On M=0 use 224K−32D when q=0 and 144−32D otherwise.

For each supplied positive scale l and integer mask f, minimize lE_z−fV at each point over the stated residues and |Zᵢ|≤17. Adding these minima to the preceding lower bound times l and subtracting

    Σ max(l|hat g|,|hat f|)

gives a lower bound on l(136n−2048). The [certificates](check_b2dual.json) give strict excess in every case, even using d=64 throughout.

There are 48 choices for s up to swapping coordinates 2,3 and permuting 4 through 10. These preserve all model words, including Y₂ since L(x₂+x₃)=0. For each try both types and both constant choices in q. A certificate lists l followed by the values of f indexed by Hamming weights in six groups. Split each of the blocks {1}, {2,3}, {4,…,10} into coordinates selected by s and the rest, in that order. The checker uses mixed radix with the last group varying fastest. It verifies all 192 certificates with integers. The minimum scaled excess is 13590.

Run with NumPy 2 and Python 3.10 or later, assertions enabled.

    python3 check_b2dual.py
