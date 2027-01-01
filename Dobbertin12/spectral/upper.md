# Upper bound for the exceptional positions

In the notation of zero.md we prove that c≤536. Together with the lower bound, the odd half has between 256 and 536 occurrences of absolute Walsh value 24 or 40, counted together.

Suppose c>536. Then c≥540 since a quartic in eleven variables has weight divisible by four. This divisibility follows, for example, by expanding its sign in products of monomials. Recall

    d0 + 3c/4 + z1 = 480 − e/2,     28e ≥ 768 − c.

Thus d0≤75, and H0 must vanish since otherwise d0≥1+3·128/4. Consequently Y0 takes only 0,±8 and d0 counts the zeros. Their indicator 1+Y0/8 modulo two has degree at most five by the coefficient divisibility of Y0. It is nonzero at the origin. The Reed–Muller minimum weight and the gap below 96 give d0=64. In particular e≤22 and e is even. Combining the two displayed relations gives 41c≤22528, so c≤548.

Use the notation of rank2.md, with q in paired coordinates. For clarity, the two values of the radical coordinate give two values G₊,G₋ above each ten-bit position. We use

    L = G₊+G₋ = (4+Kδ)/8,      ∑ L = 512+4e.

Since |Kδ|≤e entrywise, L≤3. Among the 2048 individual G values the number equal to 2 is z1, and the number odd is c.

In fact e is divisible by four. On the physical ten-flat in rank2.md let u₀ be the restriction of the half-sum of the two input signs. Its support is precisely where δ=1, since the half-difference v₀ is zero exactly there. Its ten-bit transform is twice the sum of the two corresponding Y0 values, hence divisible by 16. Thus u₀ has even sum on every flat of codimension at most two, by expanding its indicator into at most four characters. The support of u₀ consequently meets the support of every quadratic in an even number of points. In a fixed row of K the negative entries are the support of a quadratic, since s is the dual of a bent quadratic. Therefore each entry of Kδ is e modulo four. The formula for L now gives 4|e.

If e<20, then L≤2 and 512+4e=c+2z1. Substituting z1=416−3c/4−e/2 gives c=640−10e. No multiple of four for e gives 540≤c≤548.

Only e=20 remains. Then c=540, z1=1, and the number of individual G values equal to 3 is (512+4e−c−2z1)/2=25. Thus there are 25 or 26 positions with L=3, as at most one can arise from 1+2. But L=3 means Kδ=20=e. Thus on the support of δ every column sign r(a)(−1)^{a·x}s(x) is positive. Relative to one fixed column, equality of all these signs imposes affine linear equations on a. Wherever the signs agree they cannot be negative, since then Kδ=−20 and L<0. Hence the positions with L=3 form a nonempty affine flat, of size a power of two, a contradiction. This proves c≤536.
