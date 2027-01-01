# The surviving cubic has weight at most 784

Use the [four-cell result](quadraticcells.md). Write w=wt(J), h=wt(F₀), and A for the common nonzero cubic part in the nine internal coordinates. We use the following estimate for cubic signs.

## A cubic sign estimate

Let g be a nine-bit cubic with nonzero cubic part A. Suppose the integer multilinear expansion of its sign has degree at most four modulo eight. Then the absolute sum of the normalized Fourier coefficients of the sign is at most eight.

The hypothesis is stable under affine substitution. Indeed the sign expansion in products of monomials shows that degree-three coefficients are even and degree-four coefficients divisible by four. The integer lift of a binary affine form has order-j coefficients divisible by 2^(j−1) for j≥1, so raising the degree of a term by k costs at least k additional powers of two. Also the degree-six coefficients modulo eight are four times the divided square of A, so this divided square vanishes.

We show that every contraction of A has rank at most four. Otherwise restrict to the contracting direction z and six coordinates on which its contraction is nonsingular. After a change of basis and translation the cubic has the form

    z Q(y) + c(y),       Q=p₁+p₂+p₃+constant

over the binary field, with pᵢ disjoint paired products. The integer coefficient of z in the sign is −2Q(−1)^c, using the binary lift of Q. Therefore Q(−1)^c must have degree at most three modulo four. Expanding Q and using (−1)^c=1−2c gives the necessary condition that the Boolean polynomial

    p₁p₂+p₁p₃+p₂p₃ + Q c

have degree at most three. This is impossible. In Qc the sum of the three coefficients of pᵢpⱼ is zero. Each paired quadratic in c contributes twice, and each cubic containing a pair and a single coordinate in another pair contributes once. For each fixed single coordinate the two possible such cubics have equal coefficients, by vanishing of the degree-five term consisting of that coordinate and the two other pairs. No other terms can contribute. The three initial coefficients, however, sum to one.

We now apply [the contraction and support argument](../spectral/cubic.md) in the section on nonvanishing, which uses only the divided-square condition and degree of the sign modulo eight. If A has a linear factor, the two complementary quadratic restrictions have equal divided squares but different polar forms. Thus both ranks are at most four, giving normalized absolute sum at most 4+4. Without a factor, the contraction analysis for maximum rank at most four places A on at most six coordinates. The absence of degree-five coefficients in the sign implies g depends on those same coordinates up to affine terms. Cauchy and Parseval give the bound √64=8.

## Applying the estimate

For each active nine-cell i put g=Fᵢ and define

    Pᵢ=(Xᵢ−2(−1)^g)/8 mod 2,     Eᵢ=∑(324−Xᵢ²).

By the integer Walsh expansion all coefficients of order at least five in Xᵢ are divisible by 16. Thus Pᵢ has degree at most six, with degree-six part the divided square of A. Each one costs at least 224 in Eᵢ because |Xᵢ| is then 6 or 10.

If the divided square is nonzero, each Pᵢ has weight at least eight. Also h≥112. Indeed take six coordinates with nonzero divided square. On each of their eight parallel six-flats, expansion of the cubic sign modulo eight gives sum 4 mod 8 from the disjoint pairs of cubic monomials alone. Thus the weight is 2 modulo four. It is at least eight, and the Reed–Muller weight gap excludes ten, so it is at least fourteen.

If the divided square is zero, h≥64 by minimum distance. Each Pᵢ is either nonzero of weight at least sixteen or identically zero. In the latter case Xᵢ agrees modulo 16 with twice the sign of g. The cubic sign estimate applies. The normalized Fourier coefficients of X restricted to one cell have absolute value at most two, since each is a signed sum of four whole-space coefficients bounded by 1/2. Thus the cell average of Y=(−1)^g Xᵢ is at most 16. Since −14≤Y≤18 by its residue,

    Eᵢ ≥ 4∑(18−Y) ≥ 4096 > 16·224.

Finally Parseval gives a total cost at most 52·2048, as the mean of 256+68T−X² plus 256−(Z−r)² equals 50+2ρ≤52. This includes 256 at the origin and at least 112 per occurrence counted by h or w. In either case just considered,

    112 h + ∑ Eᵢ ≥ 112 min(112+3·2·8, 64+3·2·16) = 112·160.

Therefore w≤⌊(52·2048−256)/112⌋−160=788. Cubic weights on eleven bits are divisible by eight, so w≤784.
