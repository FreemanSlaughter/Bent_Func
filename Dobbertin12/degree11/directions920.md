# A uniform lower bound from paired directions

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

In the [degree-nine reduction](upper712.md), suppose Ξ has rank 2k at least four. Then the odd correction C has weight **c≥98**, hence **c≥100 for even spectra**. At c=98 the only possibilities are k=2 with D≤380 and k=3 with D≤396. The argument uses no classification of T.

Let A be the cubic part, M=A^[2] the sixth part of C, Ξ the bivector dual to A^[3], and V=im Ξ. We view Ξ as a map from normals to directions. Products of forms below are exterior products in characteristic two. Write F for the unnormalized Walsh transform of the indicator C.

## Every nonzero direction in V costs at least 48

Take h in V nonzero and choose a partner so the pair splits off a symplectic plane of Ξ. Use z,t for their coordinates, with h the z direction. Thus Ξ is the sum of the coordinate bivector on z,t and a nonzero bivector Ξ′ on the other nine coordinates x. Write

    A=R+zP+tQ+ztL,      i_h M=PR+tK,      K=PQ+LR.

Here R^[3] is the volume on x, and the dual of Ξ′ there is PQR+LR^[2], by extracting the zt term of A^[3].

First **K cannot vanish**. Otherwise PQ=LR, so PQR=0 and LR^[2] is nonzero. Split off L and write P=P₀+Lp, Q=Q₀+Lq and R=R₀+LU on the eight other coordinates. The same relation gives

    P₀Q₀=0,      R₀=pQ₀+qP₀.

Each summand of R₀ has zero divided square and their cross product is pqP₀Q₀=0. This contradicts LR^[2]≠0.

Consequently i_h M is nonzero. It cannot be a simple volume either, by the shear argument of [the three-direction proof](upper960.md#a-common-zero-second-difference). Indeed if simple, four factors can be chosen on x and the fifth of the form t+ℓ(x). Use this as the new t. Its pairing with z is unchanged, so in the new decomposition R^[3] is still nonzero, while PR=0. The [local injectivity lemma](upper968.md) gives P=0. Now K=LR would be a nonzero simple volume. Restricting R to ker L would give a single triple, which makes R^[3] zero.

The Boolean derivative of C along h on the ten-bit quotient has fifth part i_h M. By the [minimum weight and gap](cubicfactor.md) its weight d_h is therefore at least 48. Parseval applied to the difference of the integer indicators gives

    d_h = mean of F(b)² over b with b·h=1.

In particular the average of d_h over nonzero h in V equals the average of F² over the N=2048−2^(11−2k) nonradical normals. Each such normal occurs for exactly half of V.

## Few exceptional normals

Let E consist of nonradical normals a such that i_{Ξa} A is divisible by a. For each h=Ξa there are at most two such normals. Indeed i_h A cannot vanish, since then A^[3] would use at most ten coordinates and its dual would have rank at most two. A nonzero two-form with a linear divisor is simple, and all its divisors lie in its two-dimensional factor space. At most two of them can map to the same nonzero h. This gives |E|≤30 at k=2.

Suppose k≥3. For a,b in E pairing to one use the [paired normal argument](upper968.md#stronger-bounds-by-spectral-type). In coordinates a,b,x the two divisibilities give A=abL+R. The remaining bivector Ξ′ on x is dual to LR^[2] and has rank 2k−2≥4. In particular L≠0 and Ξ′L=0. **The restriction of R to ker L has no radical**. Otherwise its divided square uses at most seven of those eight coordinates, and LR^[2] uses at most eight out of nine, forcing rank at most two.

For a member u=αa+βb+γ of E outside the common perpendicular, reducing its contraction modulo u gives

    i_{Ξ′γ} R=γL.

Thus Ξ′γ is in the radical just excluded, so γ is zero or L. At most six members of E are outside that perpendicular. Take a maximal sequence of j mutually orthogonal such symplectic pairs from E. The remaining members in their common perpendicular are mutually orthogonal, so their images span an isotropic space of dimension at most k−j. Hence

    |E| ≤ 6j+2(2^(k−j)−1).

For k=2,3,4,5 respectively we may use the bounds g=30,18,30,62.

## Averaging proves c≥98

By the [nine-flat bound](../spectral/cubic.md), c≥80, and |F(a)|≤c−80 on the nonradical normals. The light side of a nonradical a can be split by any b pairing to one with a, and each of the resulting sections contains at least 20 points. As in [the light-side argument](upper960.md#averages-over-three-classes-of-normals), for a outside E and nonradical,

    |F(a)| ≤ c−88.

Indeed a side of weight below 44 would force the phase derivative along h=Ξa to be constant on the side, giving the divisibility defining E. At equality, for every b·h=1 we have

    |F(b)−sign(F(a)) F(a+b)| = 8.                              (1)

On the side of weight 44 the 512 restricted coefficients indexed by normals nonzero on h have magnitude at most four. The restricted derivative cannot vanish by the same local implication. Its quotient weight is at least 16 by degree, so Parseval forces every one of these coefficients to attain four. Doubling gives (1). All F are congruent to c modulo four by evenness of hyperplane weights.

If c≤94, the mean of F² on nonradical normals is at most 36+160·62/1920, below 48. If c=96 there must be a nonradical a outside E with magnitude eight, since otherwise the mean is at most 16+240·62/1920. Pair the 1024 normals with b·h=1 by translation by a. In (1) both values are multiples of four. If both magnitudes are at most eight their mean square is at most 32. Even allowing magnitudes through sixteen it is at most 160. At most 62 pairs meet E. Hence

    d_h ≤ 32+128·62/512 = 47.5,

again impossible. The [first congruence](differences712.md) now gives c≥100 for even spectra.

## At c=98 the support must miss a nine-flat and k≤3

Write f for the fraction of the N nonradical normals which are outside E and have magnitude ten. For each such a the same pairing has mean squares at most 52, or 212 when meeting E. Hence d_{Ξa}≤B=52+160g/512. Always d_h≤98. The common mean m of the derivative weights and the nonradical squares therefore satisfies

    m ≤ 98−(98−B)f,          m ≤ 36+288g/N+64f.

The first inequality uses that Ξ has equal-sized fibres, the second that the other nonexceptional magnitudes are at most six. If the nonzero radical magnitudes are bounded by H, Parseval gives

    m ≥ (2048·98−98²−(2047−N)H²)/N.

For k≥4 take H=66. Every hyperplane contains at least sixteen points since M cannot have a linear factor. Indeed if A=zP+R and z divides M, then R^[2]=0, M=zPR and AM=0, contrary to Ξ≠0. For k=2,3 suppose there is no empty nine-flat. By the [38-point lemma](upper712.md#extending-the-empty-section-test-to-38-points) each hyperplane contains at least 40 points, so H=18. In all four cases the lower bound exceeds the upper bound obtained at the intersection of the two lines in f. The exact comparisons are in the [arithmetic transcript](directions920_checks.txt).

## Cost of the missing flat for odd spectra

At c=98 the spectrum must be odd. Use the integer rows of the [joint inequalities](upper712.md#odd-spectrum-localizing-both-correlations) with denominator d, numerators a₀ through a₈ and R=2^k. Suppose D≥384 for k=2 or D≥400 for k=3. Before division the total nonnegative slack is

    (−2048−D)d−2048(a₀+a₁)−16384a₃−R²a₅−98a₈.

This is at most 576 or 40192, respectively. Each occurrence of ρ=1 costs at least 128 or 5632, so z₁<8. On the empty nine-flat all restricted Walsh coefficients of r are thus [multiples of 128](upper712.md#empty-sections). Each is four times a signed sum S of h=hat r/16 on a four-point fibre. Consequently

    32 divides S,       Σ S² = 512²/16 = 16384.

At most sixteen fibres have nonzero sums. On their union of at most 64 positions the sum of t²=h² is at least 4096 by Cauchy. The spectral part of the slack at a position is

    −2d|j|−a₁+128a₂|j|−a₃t²+4a₄tj+R(a₆t+a₇j).

It is at least 4(t²−49)/5 for k=2 or 40(t²−25) for k=3, by substitution of t≡1 mod 4 and j=0,±1. Thus these positions alone cost at least 768 or 99840 respectively. Both exceed the total available. Since 4 divides D this proves the stated bounds.

Run **python3 check_directions920.py** for the finite arithmetic. The arguments on forms, derivatives and empty sections are independent of the script.
