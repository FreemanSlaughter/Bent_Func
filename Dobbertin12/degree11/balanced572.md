# Balanced parity is impossible at weight 572

Take the [unique varying model](vary572.md) in the [rank-ten normalization](allranks.md), with T=q(x)+z. Use the four labels

    e=(x₁, 1+x₂+x₃+x₄),   index e₁+2e₂,   L=e₁e₂,   S={e=3}.

The normals pair to one under the inverse polar of q. As in the [balanced translation](boundary532.md), write M for the z difference of F. The slope of M+L can be changed by the image of pol(q)+pol(L), and its constant can be changed freely. Since the two normals are complementary to this image, we may take M to indicate one label, retaining all four choices.

## Integer bounds

Use the notation of the [four-section reduction](boundary532.md). Put B=1+σ₃+σ₄, m=⌈wt x/2⌉−1, q₀=m mod 2, r=(−1)^q₀, d=2m−3, G=rd, R=(−1)^q. For active and inactive X values a,i and signed odd values cⱼ=(−1)^T Z on slice j, put

    u=a−i,   v=a+i,   c=c₀+c₁,   l=c₀−c₁,   D=F(x,0)+qM.
    a≡2−4(D+M mod 2),   i≡4D,   cⱼ≡1+4(B+jL)    modulo eight.

Use binary digits, dividing first in integers,

    P=(v−2+4M)/8,   H=(Z₀+Z₁−4L)/8,   H₀=(l−4L)/8=H+qL,
    π=(a−2(−1)^(D+M))/8,   V=(c₀−G)/8.

P,H have degree at most three, their sum degree at most two and V degree at most four by [the same divisibilities](boundary532.md). On each label D,D+P,B,B+H₀ have the fourth part of the nonsingular eight-bit problem, so their weights belong to [46,210].

The [integer checker](check_balanced572.py) uses the [local maximum rule](bal10.md) and [multipliers](balanced572.json) with the same inequalities as [the earlier four-section reduction](boundary532.md). These are the two energy identities, the inequalities on v,c,u and the occurrence of i=0, the section bounds, the exact counts of (B,G) per label, the bound |Σ Gc|≤6144 and the two tests on v against each character of e with or without the factor (−1)^L. It gives wt P<128, then wt H off S <128. Therefore P=0. Now H is quadratic or lower, so a nonzero common quadratic part on the three outside sections would cost at least 192. A nonzero affine restriction costs at least 128. Thus H=εL for a bit ε. Also N=(v−2+4M)/16 modulo two is quartic or lower and has weight below 64, giving N=0. V has fewer than 90 ones outside S.

Use H₀=L(q+ε). Since q+q₀ is affine, the 2048 affine choices for q+q₀+ε give fourteen triples counting the ones of H₀ at G=1,−3,5. Impose the counts for each triple separately. Also impose |Σ Gl|≤6144 as for c, and

    |Σ L(−1)^H₀ c| ≤ 1024,     |Σ L(−1)^H₀ l| ≤ 1024.

Indeed on S the sign here agrees with R up to a global sign and the normalized spectral absolute sum of L is one.

The following bounds hold for every M. The two alternatives for V are exhaustive by the quartic minimum.

| Hypothesis | wt π | 22 wt π − wt D |
|---|---:|---:|
|V≠0, wt V≥64| <10 | <−64 |
|V=0, triple other than (56,64,0)| <22 | <−64 |
|V=0, triple (56,64,0)| <22 | <1 |

In the last row, given wt π≥8 and wt D=240, the same checker also bounds the weight of ((−1)^H₀ l−4L)/16 modulo two by less than 128.

## A section moment test

Use y on eight bits. At e=0 set x₁=0 and take x₂,…,x₁₀ to be (y,parity y) plus the constant vector with entry 1+y₁+y₂+y₃. Add to x the masks 1009 and 1022 for e₁ and e₂ respectively, with x₁ least significant. This is an affine bijection. Put

    Q=⌈wt y/2⌉ mod 2,   A=[wt y≤2 or wt y≥7],   δ=[y=0],
    R₃=y₁y₂+y₁y₃+y₂y₃,   h=y₁+y₂+y₃.

By substitution the checker verifies

    q₀=Q+h+e₁+e₂+L,
    B=A+Uₑ,    Uₑ=e₁(1+R₃+h)+L(Q+1+h).

Let Γ denote the exterior divided square of a polar, interpreted as a quartic modulo cubics. For E=(1−4B−G)/8 modulo two, the checker also verifies on every section

    Eₑ=δ+(A+Q)Uₑ+Γ(pol Uₑ)   modulo cubics.

Write Dₑ=A+Kₑ, pₑ=pol Kₑ and U=F(x,0)+B, of degree at most two. On each label Kₑ=U+Uₑ+qM is quadratic or lower there. Use identity (1) in [the section argument at 532](cells532.md), with P=0. On a section it reads

    πₑ=Eₑ+Vₑ+(B+q)U+Γ(pol U)+(1+q)MF(x,0)   modulo cubics.

Substitution gives

    πₑ=Wₑ+Vₑ modulo cubics,     Wₑ=δ+(A+Q)Kₑ+Γ(pₑ).

Indeed the cross term of Γ on two quadratics is their product modulo cubics. Adding qM to K contributes M times A in Γ, as well as the cross term Mq(U+Uₑ). These terms combine with (A+Q)qM to give the last term displayed above, since q+Q is affine. Each πₑ therefore has odd weight.

Apply [the moment bounds (3)](cells532.md), using only the general matrix inequalities there. Let j be the rank of the degree-two moment matrix of Vₑ, the same at every label. If the common fourth part on y is nonzero then j≥6 by the six complementary pairings on one four-set. One outside section has at most 29 ones, and at least 16 by minimum distance. The span of affine evaluations on this support has dimension at least five and belongs to the radical of the degree-two evaluation span. Thus j≤29−10. The [new program](check_moments572.cpp) verifies for every Kₑ up to permutation and every 6≤j≤24 that (3) exceeds three. This gives wt π≥20, contrary to the bound below ten for V≠0.

Hence j=0. In this case obtain a further floor on wt πₑ by subtracting an unknown cubic or lower word from Wₑ by majority, in descending degree. At most fifteen errors leave a strict majority of correct third derivatives, and likewise at lower degrees. Cap the returned weight at seventeen since the true weight is odd. Take the larger of this and the moment floor. The program constructs Wₑ directly from the entire quadratic Kₑ, using the fixed A above.

## Four polars

The four pₑ are the polar of U on y plus

    e₁ pol R₃ + (L+M) pol Q.

Thus they consist of two pairs differing by pol R₃, two pairs differing by pol R₃+pol Q, or a translate of the plane spanned by these two forms. Since wt π≤20, one section has floor at most five. Take this as the first section and use the same permutation on all four sections to put its polar into one of the 436 representatives on the [even-subset model](cells532.md). The permutations preserve A,δ and pol Q, so they preserve the bounds on Wₑ modulo cubics. The polar of R₃ becomes that of the sum of pair products on some triple among ten positions. Complementing all coordinates simultaneously according to one bit changes this quadratic only by an affine term.

Three representatives have a possible first floor at most five. Try each of the 120 triples, all three polar patterns and arbitrary affine corrections in all four sections. Among 7235 records with sum of floors at most twenty, the test 22 wt π−wt D≤0 leaves 121 records with repetitions. Every one has two zero polars and two copies of pol R₃+pol Q in the permuted coordinates. Each requires wt D=240 and wt π≥8, so only the exceptional triple with V=0 remains. The same inequality forces wt π=8.

Returning to the original coordinates, M must indicate label 1. The program verifies that at exact total eight every zero polar section has D=A, π=δ. The other two have D=A+Q+R₃ and π the indicator of y masks 3,5,6. The latter error sets are checked modulo cubics and are unique by the minimum cubic distance 32. The two types may occupy either pair of equal first label bits.

## Final two spectra

The exceptional triple has H₀=Lq₀, checked on the four affine choices giving it. In particular q+q₀ is constant on S, so χ=Rr depends only on the labels. Put

    n=(r l−4L)/16 modulo two.

The numerator is divisible by sixteen using H₀. This is the same digit as in the last integer bound, since l is divisible by sixteen off S. It is cubic or lower. Indeed Z₀+Z₁=Rl, and v+Rl has order-four and higher coefficients divisible by 32. But v≡2−4M modulo 32 and M,χL depend only on the two labels. Dividing Rl−4χL by sixteen therefore gives a cubic or lower digit. The bound below 128 gives n=0.

Write σ=(−1)^z. From v≡2(−1)^M and u=2a−v modulo 32, and from V=0 and n=0 on the odd side, we obtain

    X ≡ X*=(−1)^M − σχ r(−1)^M(1−4D+8π)     modulo sixteen,
    Z ≡ Z*=χ(2L+σ(d−2L))                     modulo sixteen.

Both templates are bounded by nine. The checker verifies on both choices of D,π that r(−1)^M(1−4D+8π) and d−2L have the same twelve nonzero normalized Fourier positions, all of magnitude one half. Multiplication by χ shifts them together. The two terms independent of z have the same four nonzero Fourier positions, again of magnitude one half.

Thus the mean of X*²+Z*² is eight. The transforms of X,Z have just one entry of magnitude one half and one zero at each position. Parseval gives a combined mean inner product with the templates at most 16/4=4, so

    mean ((X−X*)²+(Z−Z*)²) ≥ 512+8−2·4 = 512.

Each difference is a multiple of sixteen of magnitude below 32. Hence each square is at most 256. At a zero of X its square difference vanishes because the template has magnitude below sixteen, a contradiction.

Run **python3 check_balanced572.py** with NumPy 2 and compile **check_moments572.cpp** in this directory with GNU C++17 and optimization. Run the compiled executable with assertions enabled. The multipliers were obtained using HiGHS via SciPy. Only integer verification is needed.
