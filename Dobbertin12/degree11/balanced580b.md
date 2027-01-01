# Balanced parity at weight 580, class B

**Proposition.** In the [rank-ten normalization](allranks.md), t=1024 is incompatible with class B of [the classification at 580](vary580.md),

    J=B+zL,    B=[m≡0 or 3 mod 4],    L=(1+x₁+x₂)(1+x₁+x₃),
    m=⌈wt(x₁,…,x₆)/2⌉+⌈wt(x₇,x₈)/2⌉+⌈wt(x₉,x₁₀)/2⌉−2.

With [class A](balanced580.md) this excludes t=1024 at w=580.

The proof follows class A and [the balanced proof at 572](balanced572.md). Three things differ. The sections are not of the symmetric type, so the section comparison runs in common linear coordinates with no orbit reduction. The section floors leave thirteen configurations, all with M=L. The integer comparison excludes twelve of them, and the final spectral step of 572 excludes the last.

## Labels

Take T=q(x)+z and the four labels

    e=(1+x₁+x₂, 1+x₁+x₃),   index e₁+2e₂,   L=e₁e₂,   S={e=3}={x₁=x₂=x₃}.

Let M be the z difference of F. As for class A, the two normals restrict to a basis of the dual of the radical of pol(q)+pol(L), so by [the two derivative forms](boundary532.md) we may take M to indicate one label, with all four choices retained. The polar of q is nonsingular on the common direction of the four sections. The [checker](check_balanced580.py) verifies both facts, and that B with the row 520 of [the balanced lifts](bal10.md) is the model of the classification. The reduction at 532 is stated for labels that are coordinates. An affine change of x carries e to two coordinates, and it preserves the divisibilities of [the balanced proof](bal10.md), since a product of k affine words has integer coefficients of order n divisible by 2^(n−k).

## Integer bounds

Keep the notation and the rows of [class A](balanced580.md), with m as above and

    q₀=m mod 2,   r=(−1)^q₀,   d=2m−3,   G=rd∈{−7,−3,1,5},   E=(r(1−4B)−d)/8 mod 2.

The section weights of B are 54,54,54,98, and the absolute sum of the transform of d is 7168, which replaces 6144 in the bounds on Σ Gc and Σ Gl. For every M the certificates give wt P<128, then wt H off S below 128, then wt N<64, and fewer than 90 ones of V off S. As at 572 this gives P=0, H=εL, and N=0.

Use H₀=L(q+ε). The 2048 affine words for q+q₀+ε give 28 quadruples counting the ones of H₀ on S at G=−7,−3,1,5, in this order. The quadruple (1,82,37,0) belongs to the four affine words that equal 1+x₁ on S. Impose each quadruple separately with the three further inequalities of class A. Either V=0 or wt V≥64. The certificates give the following strict bounds.

| Hypothesis | M | Bound |
|---|---|---|
|wt V≥64, any quadruple|any|wt π<12|
|wt V≥64, quadruple other than (1,82,37,0)|L|22 wt π−wt D<−160|
|V=0, quadruple other than (1,82,37,0)|any|wt π<4|
|V=0, quadruple (1,82,37,0)|any|wt π<22 and 22 wt π−wt D<0|

## The section identity in common coordinates

Fix a basis of the common direction of the four sections and a base point on each label. This gives coordinates y on eight bits with a common linear part. Let Ω be the polar of q₀ on y. Put U=F(x,0)+B, quadratic or lower, and on label e

    Dₑ=Bₑ+Kₑ,     Kₑ=U+μq,     μ=M on the label.

Identity (1) of [the section argument at 532](cells532.md) uses only the definitions of π, V, P, and E and the divisibility of X+Z. For P=0 it reads

    π=E+V+(B+q)U+Γ(pol U)+(1+q)M F(x,0)    modulo cubics.

Substitute U=Kₑ+μq and F(x,0)=B+Kₑ+μq on the label. The cross term of Γ on two quadratics is their product modulo cubics. The terms with μ collect to μ(B+Γ(pol q)+q+Kₑ), which is cubic or lower because B has fourth part Γ(pol q). Since q+q₀ is affine,

    πₑ=Wₑ(Kₑ)+Vₑ modulo cubics,     Wₑ(K)=Eₑ+(Bₑ+q₀)K+Γ(pol K).          (1)

The polars of the four Kₑ are p+μΩ with p the polar of U on y. No special form of the sections is used. For class A the [program](check_sections580.cpp) reproduces from (1) the three pairs of [the table there](balanced580.md).

The weights of Eₑ are 5,5,5,13. The other terms of Wₑ and Vₑ have degree below eight. Hence every πₑ has odd weight, and wt π is even and at least four. This excludes the hypothesis of the third row of the table of bounds.

**Light words.** A word on eight bits is determined modulo cubics by its 163 moments against the monomials of degree at most four. The moments of Wₑ(K) of degree at most one are those of Eₑ. The program verifies that the moments of degree two of (Bₑ+q₀)K depend only on pol K and that this map is a bijection, and that for a fixed polar the moments of degree three determine the linear part of K. It runs over all sets of one, three, or five points with the vector sum prescribed by Eₑ, solves for K, and tests the moments of degree four for both constants. Each solution is confirmed on the 256 points. Every section has 1, 12, and 154 words K with Wₑ(K) congruent to one, three, and five points.

**Floors.** For other K use the larger of the moment floor max(r,s) in [bound (3)](cells532.md) and the majority decoding floor capped at seventeen, as at 572. The program checks that these floors never exceed the exact weights of the light words.

**Nonzero fourth part of V.** Let j be the rank of the degree-two moment matrix of Vₑ. It is even and common to the labels. If the fourth part of V on y is nonzero then 6≤j≤19 as at 572, by the bound on V off S. Bound (3) reads wt πₑ≥max(r,s−j,j−s+2) with r≥rank M₁₁(Wₑ), so it is at least four when rank M₁₁≥4. If rank M₁₁≤3 then the moments of degree at most two are those of one or three points. Indeed M₁₁ is symmetric with first entry one, so it is a sum of rank M₁₁ squares vvᵀ of independent vectors. Its first row equals its diagonal, which forces every v to have first entry one. There are 10796 such polars on each section. For all of them and all 512 affine corrections the program finds that (3) is at least three for every even 6≤j≤24, with equality only for j in {6,8,10,22,24}. Thus every πₑ weighs at least three and wt π≥12. This contradicts the first row of the table. Hence j=0 and every Vₑ is cubic or lower.

**Comparison.** Let j=0 and suppose wt π≤20. Two of the four odd weights are at most five. The program joins every pair of light words on two labels whose polars agree with p+μΩ for one of the four choices of M, and runs over all affine corrections on the other two labels. The records with sum of floors at most twenty are

| Sum of floors | wt D | Records |
|---:|---:|---:|
|4|248|6|
|12|232|12|
|12|360|60|
|20|216|6|
|20|312|72|
|20|328|120|
|20|344|918|

A configuration is counted once for each pair of light labels that produces it. The records with sum at most twelve are thirteen configurations, all with M=L. One has the pair (4,248), two have (12,232), and ten have (12,360). In each of them majority decoding returns words of weight one or three on all four sections. A true πₑ is this word or weighs at least 29.

## Conclusion for all but one configuration

Let wt V≥64. Then wt π≤10 and j=0, so the configuration is the record (4,248), M=L, and π is its word of four points. For quadruples other than (1,82,37,0) this contradicts the second row, since 22·4−248=−160. For the quadruple (1,82,37,0) impose the exact joint counts of (D,π) on each label and the two families of tests of [the comparison at 532](cells532.md) for g=(−1)^(D+L),

    Σ χgv ≤ Σ |hat g|,
    4 Σ χgu + a Σ c ≤ Σ max(4 |hat(gr)|,32a),     0≤a≤12,

for both signs of g and the four characters χ of e. A certificate shows that the rows are infeasible.

Let V=0. Only the quadruple (1,82,37,0) remains, with wt π≤20 and wt D>22 wt π. Among the records this holds only for (4,248) and (12,360). Thus M=L, which completes the proof for M on labels 0, 1, and 2. Each πₑ is the decoded word. For each of the ten configurations (12,360) a certificate with the exact joint counts and the same tests shows infeasibility.

## The last configuration

There remains M=L, V=0, H₀=L(q₀+1+x₁), and

    D=B+H₀+U₀,     U₀=1+(1+x₁+x₂+x₃)(x₄+x₅+x₆)+σ₂(x₄,x₅,x₆),
    π=[x₁+x₂+x₃=0][x₄=x₅=x₆=1][x₇=x₈=x₉=x₁₀=0].

The checker verifies (1) directly on this configuration and on the other twelve, and the closed form above. Follow [the final two spectra at 572](balanced572.md). Put

    n=((−1)^H₀ l−4L)/16 modulo two.

The numerator is divisible by sixteen by the definition of H₀, and off S it is l. On S the sign (−1)^H₀ equals (−1)^ε R. Thus n is the digit at sixteen of Rl−4(−1)^ε L. Now Rl=Z₀+Z₁, and v+Rl has coefficients of order four and higher divisible by 32. Also v≡2−4L modulo 32 by P=N=0, and L is a product of two affine words. Hence n is cubic or lower. A certificate with the exact joint counts gives wt n<128, so n=0.

Write σ=(−1)^z and χ=Rr, an affine character. From v≡2(−1)^L modulo 32, from V=0, and from n=0,

    X ≡ X*=(−1)^L − σχφ,               φ=r(−1)^L(1−4D+8π),
    Z ≡ Z*=2(−1)^ε L + σχψ,            ψ=d+2(−1)^x₁ L       modulo sixteen.

For Z use c₀≡G modulo sixteen and l≡4(−1)^H₀ L modulo 32, so that Z at z=1 is −χd+4(−1)^ε L. On S the sign (−1)^ε χ equals (−1)^(H₀+q₀)=−(−1)^x₁. The checker verifies that φ and ψ have the same twelve nonzero normalized Fourier positions, all of magnitude one half, that (−1)^L and 2L have the same four, again of magnitude one half, and that |φ|≤5 and |d|≤7. Multiplication by χ shifts the twelve positions together.

Thus X* and Z* have the same sixteen Fourier positions on eleven bits, and the mean of X*²+Z*² is eight. At each position one of the transforms of X and Z has magnitude one half and the other vanishes, by [the two channels](bal10.md). Parseval bounds the mean inner product with the templates by 16/4=4, so

    mean ((X−X*)²+(Z−Z*)²) ≥ 512+8−2·4 = 512.

Now |X|≤18, |Z|≤17, |X*|≤6, and |Z*|≤11. Each difference is a multiple of sixteen of magnitude below 32, so each square is at most 256. At a zero of X the first square vanishes. This contradiction proves the proposition.

## Verification

In the degree-eleven folder, with NumPy 2 and assertions enabled, run

    python3 check_balanced580.py
    g++ -O3 -march=native -std=c++17 check_sections580.cpp -o /tmp/sections580
    /tmp/sections580 A
    /tmp/sections580 B > /tmp/sections580B.txt
    grep '^config' /tmp/sections580B.txt | diff - <(python3 check_balanced580.py configurations)

The first command takes about two seconds and each run of the program about thirty seconds. The last command confirms that the thirteen configurations used by the checker are those printed by the program. There are 61 certificates for each of the labels 0, 1, and 2 of M, and 100 for M=L. The [multipliers](balanced580.json) were obtained with HiGHS through SciPy by `python3 check_balanced580.py generate /tmp/sections580B.txt`. Only the integer verification is part of the proof. The checker confirms that every certificate fails without its multipliers, and that 57 of 61 and 94 of 100 fail when the largest multiplier is removed. [The script](verify_580.sh) runs all checks at weight 580 in about three minutes, and [the transcript](quartic580_checks.txt) records its output.
