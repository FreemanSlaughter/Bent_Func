# A nonzero H at u=384

Continue with the [joint test and notation](joint384.md). Here H is nonzero, so V is nonzero. It is quartic or lower since the order-five coefficients of Z and of the half-integral lift Z* vanish modulo sixteen. The fourth part of D on the six e variables is σ₄, by [the difference calculation](u640.md). Thus D has odd weight on each M=0 section and d₁≥6.

## Cutting down the signs

For wt V<256 the [seven-flat](flat548.md), [nine-flat](plane548.md) and [remaining low-weight](higher548.md) estimates imply W≥46. Therefore

    7k+36+48+270 ≤ E+Δ/32+6(W−1) ≤ C.

At n=528,m=576 strengthen the bound by replacing 36 with 108. To see this, either p₁≥20, which suffices, or on an ordinary label P vanishes on M=1. Indeed P is cubic or lower and its weight on M=1 is even for each label by the degree rule. Restriction of the 42-dimensional space of six-bit cubics or lower to L=0 has [rank 35](check_mix384.py). Its kernel is precisely L times the affine words since L=1 contains an affine basis. Therefore on M=0 the P section in question is affine. The other sections differ by quadratics or lower, as the pure cubic part is fixed. Now D=S+T+P on M=0 costs at least three on every circuit label by the six-bit minima, so d₁≥18 as claimed.

If wt V≥256, the [second budget](pure448.md) gives

    E+6 wt V ≤ (192n+6912−56(m+384))/32 + 16.

Indeed the inactive M=1 count is (m+384−n)/2 and Z* has fourteen normalized coefficients of magnitude one half. One position of magnitude seven permits an absolute difference of 24, adding at most 512 before division by 32. At m=512 this gives k≤9 or 37 at n=496 or 528. The [six-bit minima](check_mix384.py) for the common e polar of T give k≥34 and 38, respectively, by adding the ordinary-label minima on the two levels. The pairs (1,7) and (5,3) give the two minima, with all other pairs costing more. At m=576 we get k≤21 but k≥30. This leaves just m=448 with k≤25.

## A search using only the signs of F

Enumerate T=g(e)+a(y)·e+c(y) by the same subspaces, offsets and parity checks as in the [previous case](joint384.md). The new cost is k alone. For each of the two cosets use the smallest six and four ordinary-label prices respectively, with repetition as before. At the final step take c(0)=0. Negating X then interchanging its z slices adds Q to T, preserving k, all the Z data and the spectral conditions.

The [checker](check_free384.cpp) uses three successive comparisons. Put h=45 for the low-weight rows, h=0 for the remaining row.

1. Compute Δ on Q=1,M=0 and the [unweighted odd bound](switch532.md) on Q=0,M=1, with signs of F₀. Let O denote the odd sign, zero elsewhere. The tests require

       32(7k+36+6h)+Δ+4 max(0,36 wt O−Σ|hat O|) ≤ 32 C.

   The coefficient 36 here uses the dropped 7p₁ term to cover the subtraction 8P inside the odd test. The six mandatory D ones are on the even test set.

2. Apply the [scalar comparison](scalar384.hpp) using (1) of the joint test with b=2 times the sign of q. For Z this gives the local maximum 255−112J. At J=0, except at most one point, V=1 costs another 192 since the adjusted entries have distance eight from one. On X use the two endpoints of each residue class modulo eight in [−18,18], since the objective is convex. One zero of X saves at least 256, since both 16 and −16 are then allowed. The transform magnitudes of b are 128 in the even channel and zero in the odd channel. Round the proposed X coefficients to multiples of 1/8192 and test in integers.

   Both comparisons allow A to be placed at zero. Moving its point changes A by Qλ for an affine λ since the difference has even parity on the circuit. Replacing X by its product with the sign of λ after substituting z+λ for z adds Qλ to F. The odd spectrum is unchanged and the even spectrum is permuted. This preserves both bounds, in particular the constant even threshold in the scalar test.

3. Finally test each of the six choices of the point of A by the [two-array validator](free384.hpp). Use (1) with arbitrary a,b, imposing only the separate residues modulo eight. The saving 256 at a zero still holds. For J=0 the two endpoints on Z are r±16 with r the sign of q. The maximum of z²−bz there exceeds the maximum at r±8 by 192+8|2r−b|. Thus 192h can still be deducted. This validator clears the denominator 16384 and checks every local bound and the joint transform bound with integers.

The entries of the table are counts of records after symmetry reduction. Repetitions are allowed. The last column counts records reaching the final test, each checked in six orientations.

| n | m | k cap | h | Sign records | After both channel tests | After scalar test |
|---:|---:|---:|---:|---:|---:|---:|
|496|448|97|45|3058|184|4|
|528|576|100|45|1696240|318784|2164|
|496|512|93|45|84508|2888|0|
|528|512|114|45|21469646|274352|980|
|496|448|25|0|2|2|2|

No record survives. In the output, the six columns for each slope rank are the sign count, the rejections by Δ, the further odd rejections, the scalar rejections, the number of successful final inequalities and the number of unresolved records. The last column must be zero. Numerical optimization supplies candidate inequalities only, so different machines can differ in when a record is discarded.
