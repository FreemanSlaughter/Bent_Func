# The high-correlation obstruction at 568

Use the [sparse parity reconstruction](sparse16.md), assuming t=1024, J independent of the radical, w=568, H=K=0 and wt E, wt C both at least twenty. We exclude these cases without enumerating twenty-point supports. Write g=(−1)^D. The [integer checker](check_corr568.py) applies the same two-channel inequalities to obtain

    Σ gv ≥ 29984,      wt E + wt C ≤ 43.

Both weights are even, so the latter bound is 42. In particular |supp(E+C)|≤42. Write U=D+B, P its polar and d the rank of P. Thus deg U≤2.

## A lower bound on d

Since |v−2|≤32 by the residues, we have

    Σ |32g−(v−2)| = 32768−Σ gv+2Σg ≤ 32768−29984+2(1024−2·232).

Here wt D≥232 is the core quartic minimum. The unnormalized spectrum of v is bounded by 1024, and the normalized Walsh absolute sum of the sign of U is 2^(d/2). Correlating the preceding approximation with this sign gives

    32(1024−2·284) = 32 Σ g(−1)^U
        ≤ 32768−29984+2(1024−2·232)+1024·2^(d/2)+2·1024.

This is impossible for d≤6.

## The common eight-bit section

Put S=E+C in binary arithmetic. We have **S=UB modulo words of degree at most four**. Indeed the two lift conditions give

    R(D−B)−2(E−C) ≡ 0 mod 4    in orders five and higher.

Over the integers D−B=U−2UB. The lift RU vanishes modulo four in orders five and higher because q and U are quadratic. This proves the identity. In particular S has sixth part Γ(Q)P. The [Gram estimate and simultaneous forms](r10pairs.md) give only (rank P,rank(Q+P))=(8,2) for d≥8 with weight at most 42. The checker compares all 512 forms.

Since these ranks add to ten, the two radicals are complementary. Use eight bits x and two bits y, with P nonsingular on x only and Q+P nonsingular on y only. On each y-section the sixth part of S is Γ₃(P), the sum of products of three whole pairs on x. The affine evaluation Gram matrix therefore has zero constant row and nonsingular linear block P⁻¹ by the full-degree rule, as in the [rank-eight argument](rank8_560.md). Every section has even weight at least ten. Since the total is at most 42 there are at least three sections of weight ten, and the last has weight ten or twelve.

The difference of any two y-sections of U is constant, and that of any two y-sections of B has degree at most two, since Γ(Q) has no term with exactly one y coordinate. By S=UB modulo quartics, the two S sections differ by a quartic or lower word on eight bits. Fix one section of weight ten. Its support A spans affinely and sums to zero, so the ten points have just one affine dependence, on the whole set. If another section differs, their difference has weight at most 22. By the [low-weight theorem](../spectral/zero.md) it must indicate an affine four-flat. That flat contains at least (10+16−12)/2=7 points of A, whereas even six points of A are affinely independent. Thus all four sections coincide.

## A single support

We now have supp S=A times the two-bit plane. The two supports of E and C have at most one common point by the bound on their total weight. A common point must have x coordinate p outside A. Let l(x)=(1,x) as a column. The affine Gram matrix on E restricted to these nine rows equals the Gram matrix of A, by the inverse-polar formula for both. Hence, if such a common point exists, the sum of l(x)l(x)ᵀ over the x in A at which the E fiber size is even equals l(p)l(p)ᵀ. Any proper subset of A has independent columns, so its sum has rank equal to the number of terms, while the full set gives rank eight. Rank one therefore forces a singleton x and p=x, impossible.

The supports are disjoint and both have weight twenty. The same Gram argument with zero right side forces every E fiber size over A to be odd. Exactly five fibers have size one and five have size three. For each x in A let y(x) be the sum of that fiber in the two-bit plane. Since the mixed Gram block and constant row vanish, the two coordinates of y(x) each give an affine dependence on A. Thus y(x) is constant. Translate it to zero, so the singleton fibers consist of zero and the triple fibers consist of the three nonzero points.

An affine change sends A to zero, the eight units and the all-ones vector, in any chosen order. Indeed the first nine points form an affine basis and the tenth is forced by the unique dependence. Use this order with singleton fibers first. The [reconstruction](check_sparse16.py) on this one E yields D of weight 280 or 744. In either case the absolute sum of the unnormalized transform of g is 16864. This bounds Σ gv from above and contradicts 29984.
