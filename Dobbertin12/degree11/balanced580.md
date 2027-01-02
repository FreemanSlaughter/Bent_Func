# Balanced parity at weight 580, class A

**Proposition.** In the [rank-ten normalization](allranks.md), t=1024 is incompatible with class A of [the classification at 580](vary580.md),

    J=B+zL,    B=1+σ₃+σ₄,    L=x₁(1+x₂+x₃+x₄+x₅+x₆).

The proof follows [the balanced proof at 572](balanced572.md) step by step. The integer bounds are stronger here, and the comparison ends with the section moment test. No final spectral step is needed. Class B is treated [separately](balanced580b.md), so t=1024 is excluded at w=580.

## Labels

Take T=q(x)+z and the four labels

    e=(x₁, 1+x₂+x₃+x₄+x₅+x₆),   index e₁+2e₂,   L=e₁e₂,   S={e=3}.

Let M be the z difference of F. Then M+L is affine. By [the two derivative forms](boundary532.md), the slope of M+L can be changed by any element of the image of pol(q)+pol(L), and its constant freely. The two normals restrict to a basis of the dual of the radical of pol(q)+pol(L). Hence they span a complement to that image, and we may take M to indicate one label, with all four choices retained. The polar of q is nonsingular on the common direction of the four sections. The [checker](check_balanced580.py) verifies both facts, and that B with the first row m=⌈wt x/2⌉−1 of [the balanced lifts](bal10.md) is the model of the classification.

## Integer bounds

Use the notation and the rows of the [four-section reduction](boundary532.md), as [at 572](balanced572.md). Put q₀=m mod 2, r=(−1)^q₀, d=2m−3, G=rd, R=(−1)^q. For the X values a,i at T=1,0 and cⱼ=(−1)^T Z on slice j,

    u=a−i,   v=a+i,   c=c₀+c₁,   l=c₀−c₁,   D=F(x,0)+qM,
    a≡2−4(D+M mod 2),   i≡4D,   cⱼ≡1+4(B+jL)    modulo eight,
    P=(v−2+4M)/8,   H=(Z₀+Z₁−4L)/8,   H₀=(l−4L)/8=H+qL,
    π=(a−2(−1)^(D+M))/8,   V=(c₀−G)/8,   N=(v−2+4M)/16   modulo two.

The degree bounds are those of the reduction, which is stated for labels that are coordinates. An affine change of x carries e to two coordinates and preserves the divisibilities of [the balanced proof](bal10.md), since a product of k affine words has integer coefficients of order n divisible by 2^(n−k). P and H are cubic or lower, P+H is quadratic or lower, and V and N are quartic or lower. On each label D, D+P, B, B+H₀ have the fourth part of the nonsingular eight-bit problem and weights in [46,210]. The section weights of B are 46,70,46,70.

The rows are the two energy identities, the inequalities on v, c, and u, the occurrence of i=0, the section bounds, the exact counts of (B,G) on each label, |Σ Gc|≤6144, and the tests |Σ χv|≤1024 and |Σ χ(−1)^L v|≤2048 for the four characters χ of e. The constant 6144 is the absolute sum of the transform of d, recomputed by the checker. The [multipliers](balanced580.json) are applied by the [local maximum rule](bal10.md) through the archived function `verify`. With the labels of weight 572 the same code reproduces the archived rows exactly, and the archived multipliers verify on them.

For every M the certificates give wt P<128, hence P=0. Then wt H off S is below 128. Now H is quadratic or lower. A nonzero common quadratic part on the three outside sections costs at least 192, and a nonzero affine restriction at least 128. Thus H=εL for a bit ε. Next wt N<64, so N=0, and V has fewer than 90 ones off S.

Use H₀=L(q+ε). Since q+q₀ is affine, the 2048 affine words give sixteen triples counting the ones of H₀ on S at G=−3,1,5, in this order. Impose the counts of each triple separately, and add |Σ Gl|≤6144 and

    |Σ L(−1)^H₀ c| ≤ 1024,     |Σ L(−1)^H₀ l| ≤ 1024,

justified as at 572. Either V=0 or wt V≥64 by the quartic minimum. For every M the certificates give the following strict bounds.

| Hypothesis | Bound |
|---|---|
|wt V≥64, any triple|wt π<10|
|V=0, triple other than (60,60,0)|wt π<10|
|V=0, triple (60,60,0)|wt π<22 and 22 wt π−wt D<0|

The triple (60,60,0) is that of H₀=Lq₀. There are 37 certificates for each M. Most hypotheses in the first two rows are infeasible, and the multipliers then prove a negative bound.

## Sections

Identify ten positions with x₂,…,x₁₀ and the parity of x, in this order. For y on eight bits take the even ten-set (y, parity y, 0), complement it when it meets the first five positions in an odd number of points, and add the base point

    e=(0,1): empty,    e=(0,0): all ten,    e=(1,0): the first five,    e=(1,1): the last five.

Reading x₂,…,x₁₀ from the first nine positions and x₁=e₁ gives an affine bijection (y,e)↦x with a common linear part on the four sections. Put

    Q=⌈wt y/2⌉ mod 2,   A=[wt y≤2 or wt y≥7],   δ=[y=0].

Let ρ and ρ′ be the sums of pair products on the first and last five positions of (y, parity y, 0). Each is invariant under complementation, and ρ+ρ′=Q+λ, where λ is the parity of the first five positions. The checker verifies on all 1024 points

    B=A+Uₑ,     Uₑ=e₁(1+ρ′)+L(ρ+ρ′),
    q₀+Q affine on each section,
    Eₑ=δ+(A+Q)Uₑ+Γ(pol Uₑ)   modulo cubics,

where E=(r(1−4B)−d)/8 modulo two and Γ is the divided square. These are the three facts used in [the section argument at 572](balanced572.md). Put U=F(x,0)+B, Dₑ=A+Kₑ, and pₑ=pol Kₑ. The same substitution in identity (1) of [the section argument at 532](cells532.md) gives, for P=0,

    πₑ=Wₑ+Vₑ modulo cubics,     Wₑ=δ+(A+Q)Kₑ+Γ(pₑ),     Kₑ=U+Uₑ+qM.

Every πₑ has odd weight, so wt π is even. The four polars are

    pₑ = pol(U on y) + e₁ pol ρ′ + (L+M) pol Q.

Let j be the rank of the degree-two moment matrix of Vₑ, common to the labels. If the fourth part of V on y is nonzero then j≥6. One outside section then has between 16 and 29 ones, and j≤29−10 as at 572. The [program](check_moments580.cpp) verifies for every quadratic Kₑ, through the 436 representatives and all affine corrections, and every 6≤j≤24 that the [moment bound (3)](cells532.md) exceeds three. Then wt π≥20. But a nonzero fourth part needs V≠0, where wt π<10. Hence j=0 and every Vₑ is cubic or lower.

For j=0 take on each section the larger of the moment floor and the majority decoding floor, capped at seventeen, exactly as at 572. Permutations of the ten positions preserve A, δ, and pol Q. They carry ρ′ to the sum of pair products on another five-set, and the 252 five-sets are closed under replacing ρ′ by ρ′+Q.

Suppose wt π≤20. Some section has floor at most five. Move its polar to one of the 436 representatives by a permutation applied to all four sections. Three representatives have a floor at most five. For each of them the program tries the 252 five-sets, the four choices of the label carrying M, the four choices of the label of least floor, and arbitrary affine corrections on all four sections. It finds 22512 records with sum of floors at most twenty.

| Sum of floors | wt D | Records |
|---:|---:|---:|
|12|232|2024|
|20|280|20320|
|20|344|168|

Thus wt π≥12 in every case. This contradicts the first two rows of the table of bounds. In the last row wt π≤20 by evenness, so the configuration is one of the records. Each record has 22 wt π−wt D≥22·12−232=32, contrary to the certified bound below zero. This proves the proposition.

**Second enumeration.** The [section program](check_sections580.cpp) of [class B](balanced580b.md) uses no symmetric coordinates and no orbit reduction. It works in common linear coordinates with Wₑ(K)=Eₑ+(Bₑ+q₀)K+Γ(pol K), lists the light words exactly from their moments, and joins pairs of light sections. For class A it finds the same three pairs (12,232), (20,280), and (20,344), and the bound wt π≥20 for a nonzero fourth part of V.

## Verification

In the degree-eleven folder, with NumPy 2 and assertions enabled, run

    python3 check_balanced580.py
    g++ -O3 -march=native -std=c++17 check_moments580.cpp -o /tmp/moments580
    /tmp/moments580
    g++ -O3 -march=native -std=c++17 check_sections580.cpp -o /tmp/sections580
    /tmp/sections580 A

The first command takes about two seconds and covers both classes. The two programs take about five and thirty seconds. The multipliers were obtained with HiGHS through SciPy as described for [class B](balanced580b.md). Only the integer verification is part of the proof. The checker also confirms that every stored certificate fails without its multipliers, and that 34 of the 37 for each M fail when the largest multiplier is removed. With the labels of weight 572 it reproduces the archived rows, including those with a triple imposed. [The script](verify_580.sh) runs all checks at weight 580, and [the transcript](quartic580_checks.txt) records its output.
