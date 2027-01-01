# The balanced varying-radical case at 544 is impossible

In degree eleven at polar rank ten, **t=1024 and w=544 cannot occur together**. The [invariant case](fixed544.md) was excluded earlier. For the [unique varying model](vary544.md) we complete the [single-label reduction](bal544.md). This raises the general balanced lower bound to 548. It leaves the two biased parity weights separate.

Use the notation of the single-label reduction, with δ=[e=1111] and S=L−2δ in the integers. In particular

    A=[wt y=0,5,6],   Q=⌈wt y/2⌉ mod 2,   L=[wt e=0,3,4],
    B=A+LQ+δ,   M=L+φ,   q=Q+L+η,   T=q+z,   D=F₀+qM.

The labels e have four bits and y has six. The word φ is affine in e, and η is affine. The earlier proof gives P one whole label, H a word in e supported on L, and wt π≥8. Hats below are unnormalized transforms.

## Two lifts of Z

Put γ=(−1)^Q, R₀=(−1)^(Q+L), χ=(−1)^η, d=2⌈wt y/2⌉−3. At all seven weights of y we have γd=1−4A. Take

    G₀=R₀d+2γS,     G₁=R₀d−2γS,     Vⱼ=(cⱼ−Gⱼ)/8 mod 2.

Here cⱼ=(−1)^(q+j) Zⱼ and G₀ is precisely G in the previous comparison. Both differences are divisible by eight. Indeed Gⱼ is congruent to 1+4(B+jL) modulo eight. In the original signs the two lifts together are

    Z* = χ((−1)^z d−2S).

The normalized transform of d has eight entries of magnitude 1/2, from the constant, the six coordinate signs and their product. The corresponding transform of S has six entries of magnitude 1/4 by direct calculation. Thus Z* has fourteen coefficients of magnitude 1/2 and no others. In particular the integer coefficients of order five or higher in Z* vanish modulo sixteen by the character expansion. The same holds for Z. Thus both Vⱼ are quartic or lower. From the difference c₀−c₁ modulo sixteen,

    W=V₀+V₁=H+δ+(1+η)L.

Define r as the weight of V₀ on L=0 and b as the total weight of the two Vⱼ at B+jL=0. We use the following integer bounds, with the last line also using wt π≤76 from the single-label proof.

| Extra condition | Consequence |
|---|---|
| None | wt W≤191 |
| wt W=128 | b≤44, r≤31 |
| wt W=128 and b≥44 | wt π≤8, wt D≥441 |
| W=0 | wt V₀≤81 |
| W=0 and wt V₀≥64 | b≤41 |
| V₀=V₁=0 | 3 wt(π outside P)+wt(π on P)≤100 |

The [verifier](check_close544.py) uses [integer multipliers](close544.json), by the local maximum formula of the [balanced proof](bal10.md). Start with all rows of the [single-label calculation](check_bal544.py), and impose wt P=64, H zero outside L, wt π≥8. Keep the individual multiplicities for G₀,B,L and split G₀=1 on L=1 by the sign of γS. There are 36 occurrences with γS=−1. The other types already determine γS. Add the absolute correlation bounds on each of c,l against γS and R₀d, respectively 1536 and 4096. Indeed the transforms of (−1)^q times c or l have maximum magnitude 1024, and the two test functions after multiplication by that sign have normalized spectral absolute sums 3/2 and 4.

## Both corrections vanish

A nonzero y slope of η would give wt W=192. Thus η depends only on e. Now W is cubic or lower since H and δ have the same fourth part, and is supported on L. It must be zero or exactly two labels.

Suppose W occupies two labels. On L=0 the cost b is twice the weight of V₀ outside A. On L=1 where W vanishes it is the weight of V₀. On the two exceptional labels it is the weight of V₀+B.

By r≤31 each V₀ section has degree at most two in y. Indeed a nonzero common fourth part would cost at least 10·4 on L=0, and a nonzero affine family of cubics at least 4·8. A nonzero quadratic y polar can appear on at most one label of L=0 by the minimum 16. If it does, some polar coefficient is a quadratic or lower word on e with a single one outside L. It then has at least three ones inside L by the quadratic minimum, hence at least one on a nonexceptional label there. This costs at least

    2(16−8)+16+2·8=48

in b, using the weight-eight bound for the fourth part of B on each exceptional label. If all polar coefficients vanish outside L, each is zero or L by the [four-bit test](switch544.md). A nonzero polar would now cost at least 4·16 on the nonexceptional labels of L=1. Hence the sections are affine in y. But A+Q has distance 22 to affine maps by its maximum transform magnitude 20, so b≥44.

Consequently wt π≤8 and wt D≥441. We can use the six-variable Gram comparison of the [single-label proof](bal544.md), with J=0 there, since V₀ has no fourth part in y. If the two complementary section polars occur, eight sections of π are odd and must have weight one, and the other eight vanish. The complementary-mask test gives wt D≤8·16+8·22. Otherwise all polars are the same with even edge parity, and at least twelve sections of π vanish. In these sections K=D+A is uniquely determined by its zero Gram matrix. Its slope is affine in e since η depends only on e, so the slope agrees everywhere. Each change of constant costs eight, and the constants have odd sum. There is exactly one change. The zero-matrix table gives wt D≤14·24+64. Both alternatives contradict 441.

Now W=0 and wt V₀≤81. If nonzero, V₀ indicates an affine six-flat by the quartic minimum and gap. Its fibers over e, when nonempty, are affine flats of dimension at least two. The eight points of A form an affine circuit, so a two-flat meets A in at most three points, and a flat of dimension at least three meets A in at most half its points. Therefore on each of the ten labels of L=0 the cost 2 wt(V₀ outside A) is at least wt V₀ on that label minus two. This gives b≥64−20=44, impossible. Thus **Z≡Z* modulo sixteen**.

## An identity independent of the label coordinates

Write λ=φ+η and R=(−1)^(Q+λ). The sum v+Z₀+Z₁ has no coefficients of order three or more modulo sixteen. Substituting 2−4M+8P and −4χS gives

    P+δ+Lλ = 0 modulo quadratics.

Indeed the integer lift of M is L+φ−2Lφ, and the two multiples of 4L combine into a quadratic correction after division by eight modulo two. Since D+A=δ+U+φQ+M(L+η), there is a quadratic or lower word K with

    D=A+P+K+φQ.                                                     (1)

Here K differs from the previous notation by P+φQ. The following identity holds modulo cubics in all ten variables.

    π = Γ(pol K) + (K+A)P + (A+Q)K + φ(A+Q(A+K+P)).               (2)

For a verification, at q=0 use X₀=i=v−a and at q=1 use X₀=a. Then modulo sixteen

    X₀+Z₀ ≡ (−1)^M − R(1−4D) + χ(d−2S) + 8(π+(1+q)P).

Use (−1)^λ d=R(1−4A) to combine the middle terms into

    4R(−1)^A (K+P+φQ mod 2) + 2φχ d − 2χ S.

Expand the XOR in integers modulo four. The lift of 4K contributes 8Γ(pol K) in order four. The terms 4φQ and −4φχQ combine to give 8φηQ. The label-only term

    (−1)^M − 2χS + 4P + 2φχ

has fourth coefficient 8(1+M(e*)) modulo sixteen, where e* is the unique label of P. The verifier checks this last identity for the 32·32 choices of λ,φ, determining e* by the four cubic coefficients of P+δ+Lλ. Thus that term cancels 8(1+M)P modulo lower orders. The remaining terms give (2), since λK is cubic or lower and X₀+Z₀ has no terms of order four or higher modulo sixteen.

Equations (1),(2) are preserved by simultaneously replacing φ by φ+1 and K by K+Q. In (2) the change in the divided square is A+QK modulo cubics and the whole change has degree at most three. We may relabel e affinely to make P the label zero. We may also permute the seven coordinates of the even vector (y,parity y), preserving Q and A. The final Fourier comparisons allow all nonsingular polars for M in e and arbitrary affine terms, so these reductions preserve every necessary test below.

## Enumeration on the fifteen ordinary labels

Let t₀ count π on the exceptional label and t₁ count it elsewhere. We have

    t₁≤33,    3t₁+t₀≤100,    t₁+t₀≤76.

Thus some ordinary section has weight at most two. Use the simultaneous replacement above if necessary so that φ=0 there. For a quadratic polar g on y also denote by g the corresponding squarefree quadratic. Write Kₑ=g+fₑ+bₑ, with fₑ linear in y and bₑ constant. The six slope bits are affine in e, and bₑ is quadratic or lower in e. Put kₑ=Kₑ+Pₑ so that Dₑ=A+kₑ+φₑQ. From (2), modulo quadratics on y,

    πₑ = C + (A+Q)kₑ + Γ(g) + g fₑ + φₑ(A+Q(A+kₑ)).               (3)

Here C is a cubic or lower word on y common to every label. To see the term g fₑ, expand the divided square of the polar of K. Products of a y pair with a mixed pair supply g times the varying part of the slope, up to quadratic and common terms. Terms PₑKₑ and PₑQ on their own have degree at most two in y.

The [enumerator](check_close544.cpp) does the following.

1. Generate the orbits of all 32768 polars g by adjacent transpositions in the even seven-set. There are 54. At an ordinary label with φ=0 and small πₑ, try each of the 128 affine corrections to g and each error set of size at most two. Compare (3) modulo cubics, leaving 217 choices. Each determines C modulo quadratics.
2. For each such C compute the distance to quadratics in (3) for all section data. On splitting off the last y bit, the two quadratic corrections on five bits have a common polar and independent affine parts. Try all 1024 such polars and sum the two distances to affine words. These latter distances are tabulated for all 2²⁶ five-variable words modulo affine terms by listing their coefficients of order at least two and testing all 64 affine words. The table uses Gray order to update the truth table by one monomial at a time.
3. The image of the affine map e ↦ (fₑ,φₑ) is an affine subspace of dimension at most four containing the chosen slope and φ=0. Enumerate its direction by appending the least missing vector of the target subspace at each step. Concretely, try larger basis vectors in increasing order, each smallest in its coset of the current span. This covers every target. For pruning, sum the minimum section costs on the current affine span, each minimized over the two constants. Subtract the largest since one label can be exceptional. This is a lower bound on t₁ even in any extension. For the current dimension multiply the sum before subtraction by the common multiplicity when testing this span as a completed image.
4. Try each image value at e=0. A linear change of e makes the first independent e coordinates give the chosen basis in order. Try all 2048 quadratic or lower choices for bₑ. The section costs and the three displayed inequalities leave 23478 records, with repetitions.
5. Evaluate (2) on each record and recover the missing cubic or lower word. For every monomial involving y, work downwards in degree from three to one. Sum modulo two on each parallel coordinate flat for that monomial disjoint from P. A monomial of degree j involving i label coordinates has (16−2ⁱ)·64/2ʲ such flats, at least 96. They are pairwise disjoint. After higher terms involving y are removed, at most 33 sums are wrong, and the unknown e-only terms contribute nothing. A strict majority therefore determines each coefficient. Finally a cubic on e takes arbitrary values on the fifteen nonzero labels, with the value at zero fixed by even total parity. Take the lighter choice on each nonzero label. If their sum is at most 33, at most one label can be changed and only if its lighter weight is at least 31. Try all choices meeting the bounds.

There remain **576 records**, including repetitions. Each specifies D and π on the ten-bit core.

## Final Fourier tests

Use u′=(−1)^M u and v′=(−1)^M v, undoing also any sign normalization used in forming the state table. Thus the difference-channel X word has sign modulation of γu′ by a character and an overall sign. The sum-channel X word is (−1)^M v′. The polar of M on the labels is nonsingular, and the verifier allows all 28 choices g₄. Let α,β be integer test words constant on each of the eight classes determined by D,π,P, and let θ≥0 be an integer. Then

    Σ (αu′+βv′+θc)
        ≤ Σ max(|hat(γα)|,32θ) + Σ |hat((−1)^g₄ β)|.

Indeed the transforms in the difference channel have disjoint support and magnitudes 1024 where present. The transform magnitudes of the quadratic sign for c are all 32. Character shifts thus do not affect the right side. The sum-channel estimate uses just its individual magnitude bound. Use the local comparisons with V₀=V₁=0 and the exact eight class counts on X. The verifier checks a nonnegative combination of these inequalities and the displayed test, using the [provided coefficients](close544.json) and the maximum over local states. Every one of the 28 polar choices fails on each of 523 records.

## Why a sparse lift also excludes a record

For the remaining 53 records take the centered residues in [−8,7]

    a* ≡ 2−4D+8π,     i* ≡ 4D+8(P+π)      modulo sixteen.

These represent (−1)^M a and (−1)^M i. Form a lift X* whose sum of slices is (−1)^M(a*+i*) and difference of slices is −(−1)^λ γ(a*−i*). Equivalently put the signed representatives on their actual active and inactive positions. Thus X≡X* modulo sixteen. The verifier checks for each record that

* the transforms of γ(a*−i*) and (−1)^g₄(a*+i*) are integral multiples of 1024 for all 28 choices,
* their sums of absolute values are at most 10240 and 6144 respectively.

Hence X* has half-integral normalized coefficients with absolute sum at most eight. Z* has absolute sum seven. Every nonzero normalized coefficient of the two lifts has magnitude at least 1/2, so the sum of their mean squares is at least half their total normalized absolute sum. Every normalized coefficient of X and Z has magnitude at most 1/2. Hence by Parseval

    mean ((X−X*)²+(Z−Z*)²) ≥ 512−(8+7)/2.

Both differences are multiples of sixteen with absolute value below 32. At each zero difference the sum loses 256 relative to its maximum. Across both 2048-point words the total number of zero differences is therefore at most (15/2)·2048/256=60.

On the other hand 1+(X−X*)/16 modulo two is the indicator of a zero difference. Its degree is at most five because the half-integral character expansions of X and X* have coefficients of order six and above divisible by 32 in integer monomials. It is nonzero at a zero of X, since |X*|≤8. Such a zero exists by balance. Its weight must therefore be at least 64 by the Reed–Muller minimum, a contradiction.

To reproduce the finite comparisons, compile check_close544.cpp with GNU C++17 and optimization. Give its executable a path for a temporary output file. Pass the same path to check_close544.py with close544.json and the earlier verifier modules beside it. All final inequalities are checked with integer arithmetic.
