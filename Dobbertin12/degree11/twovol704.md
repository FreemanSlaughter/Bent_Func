# A uniform obstruction when both derivative sections are nonempty

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Use the [ten-coordinate notation](dc704.md) for a residue of weight w≥704 independent of a bit t. Let the phase be p(x)+tλ(x) up to affine terms, with λ nonconstant. Put U=ΔₜB, V=ΔₜC on ten variables x. **If U and U+T both weigh at least 256, V must vanish on one level of λ.** The proof is independent of the model lists.

## Forcing a small section

Let a and a' be the weights of U and U+T on ten bits, and b the weight of B on the zeros of T on eleven bits. Every inactive pair with U=1 costs one in b, so

    b ≥ (a+a'−w/2)/2,
    D ≥ 1+7w/16+3b/4 ≥ 1+w/4+3(a+a')/8.

The even defect D is even, giving D≥370. By the [spectral inequalities](../spectral/cubic.md) the odd charge satisfies

    3c ≤ e ≤ max(1920−4D, 1792−7D/2).

Indeed in the even case every positive second-digit weight is at least 512 by its quadratic degree. Thus c≤165. Each restriction of V to a level of λ is cubic or lower by the [lift identity](common704.md). If both are nonzero, their weights sum to at most c. The [cubic weight gap](cubicfactor.md) gives only (64,64) or (64,96) up to exchange.

Choose either U or U+T, writing the chosen word as J. Then

    V = J + σp + Q

for Q quadratic or lower and σ=λ+ε. Switching J toggles ε. Choose the orientation in which V has weight 64 on σ=0. Its support there is an affine six-flat. Both sections of J have the same cubic part as this minimum word, a product of three independent linear forms in the associated exterior algebra.

## Polar rank versus sign sum

Every translation h with λ(h)=1 gives a quadratic difference of J on a level of σ, with polar rank at least six. Otherwise [inequality (1)](dc704.md#the-inequality) gives

    32·370 ≤ 8192 + 512·4 + 4·96 + 8·64,

which is false.

Identify the levels by an initial translation. On either level write J as X₁X₂X₃ plus a correction of degree at most two, with six further coordinates Y. Write 2k for the rank of the pure Y polar. Complete its k pairs by shifts linear in X. On the radical of the Y polar let ℓ be the rank of the remaining mixed matrix. Set s=k+ℓ. Modulo quadratic terms in X alone, the correction can be given polar rank at most 2s. Indeed after completing the pairs, discard the internal X terms and retain the k pairs and ℓ mixed products. This adjustment is by internal terms also in the original coordinates.

Write s₀,s₁ for the two indices. The quadratic part of the transverse difference can be changed by **any** alternating form in X alone by varying the identifying translation, since the contractions of X₁X₂X₃ span these three forms. In particular one can realize the sum of the two adjusted polars. Thus s₀+s₁≥3.

The sign sum of a section has magnitude at most 512/2^s. Each completed pair contributes a factor two, and summing over the six minus 2k free variables enforces ℓ independent equations on X, or gives zero. For s=0 the bound improves to 384 since a three-bit cubic of exact degree three has odd weight. Hence the largest possible total magnitude is at most max(384+64,256+128)=448. This proves wt J≥288.

If the weights of V are 64 and 96, we now have D≥382 and c≤151, impossible. If both weigh 64 we can repeat the argument for the other orientation. Then D≥394 and c≤137.

## Two minimum sections force a spectral contradiction

Choose coordinates on the nine-dimensional direction simultaneously adapted to the two three-dimensional spaces of normals of the minimum words. This is possible by taking a basis of their intersection and extending it separately in each space. Let X and W denote the corresponding degree-three monomials. They can share coordinates. On either level the cubic part of p is X+W by summing the two cubic parts in the identity for V. In particular there are at most two cubic monomials.

We claim that if X and W are disjoint, neither section of p has a quadratic term avoiding all six coordinates. Fix a level, naming its own minimum word's top X. Set one coordinate of X so that the minimum word vanishes. On this eight-flat the two t values of C agree. The phase now has at most one cubic monomial, W. By the [integer sign expansion](b21_672.md), the common C word is the sum of products of distinct phase monomials modulo terms of degree at most four. Its degree is therefore at most five. If nonzero it costs at least 2·8 points **in addition** to the 128 points already forced by V, contrary to c≤137. Hence it vanishes. A quadratic term disjoint from X and W would survive the restriction and give an uncancelled degree-five term when multiplied by W. This proves the claim for each level.

For either nine-bit phase section every Walsh coefficient is divisible by 16. Expand the sign, including a possible character, as a product of factors 1−2M over its monomials M. A contribution from j factors whose union covers d coordinates is divisible by 2^(j+9−d). Three factors cover at most eight coordinates because there are at most two cubic terms. Fewer factors also give multiples of 16.

Moreover the quotients by 16 have **constant parity on each section**. A change of one frequency bit produces twice a sign sum on the eight-flat where that coordinate equals one. In the corresponding eight-variable expansion a term failing divisibility by 16 would require three factors covering all eight coordinates. The two surviving cubic monomials would have to be disjoint and joined by a quadratic avoiding both. This is impossible by the claim, since fixing a coordinate outside the two triples creates no new quadratic terms. Thus every such difference is divisible by 32.

Summing first over t gives twice the transform of the corresponding nine-bit section, with each magnitude repeated twice. Hence the full second-digit weight P is 0, 1024 or 2048. At D≥394 the spectral bound gives e≤344 for P=0 and e≤285 for P≥1024. Both contradict e≥3·128. This proves the obstruction.

The arithmetic can be checked with `bash verify_twovol704.sh`. The proof uses no phase enumeration.
