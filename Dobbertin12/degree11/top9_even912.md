# Even spectra at 912 and 904

Work in progress. Not refereed. Proved here, with exact checks: the list of even types at 912 and 904 under the present bounds, the exclusion of k=0 with p=1024 at 912, the exclusions by the mod-eight test in the table below, and the structure of the three lists left at 912 with D=404. Everything marked open is open. The odd spectra are treated separately.

Notation and bounds are those of [upper712.md](upper712.md) and [top9_even920.md](top9_even920.md), where w≤912 is proved. Write t=|J|+2|Z|.

## Result

At w=912 the even types allowed by the present inequalities are the following.

| k | p | D | c | b and t | status |
|---:|---:|---|---|---|---|
| 0 | 0 | 400 to 412 | 80 to 104 | many | open, z₁≥8 when c≤88 |
| 0 | 1024 | 400 to 408 | 76 to 88 | | **excluded** |
| 1 | 512 | 404 | 100, 104, 108 | b=4, t=4 | 21 of 24 lists excluded, three left with κ=0 |
| 1 | 512 | 408 | 100, 104 | b=10, t=3 | **excluded** (538 lists) |
| 1 | 512 | 408 | 100, 104 | b=8, t=6 | lists with three points in Z **excluded** (1160), others open |
| 1 | 512 | 408 | 100, 104 | b=4, t=12 | open |
| 2 | 768 | 408 | 96, 100 | b=6, 8 or 10 | open, ordinary inequality nearly tight |

At w=904 the even types are k=1 with p=512 and D in {400, 404, 408}, and k=2 with p=768 and D in {404, 408}. The mod-eight test **excludes k=1 with D=400** (4 lists), and at D=404 it excludes b=10 (23 lists) and b=8 (24,120 lists). Left open at 904 are k=1 with D=404 and b=4 (t=11), k=1 with D=408, and k=2.

## The types

We use the defect formula D=7w/16+3b/4+|J|/2+|Z| with |Z|≥1 and four dividing D. For k>0, b is even and at least 2k+2, and b=6 is impossible at rank two by the [affine Gram argument](upper952.md#the-four-exceptional-points). For k=0, b is zero or at least eight. For even spectra four divides c by the [first congruence](differences712.md), since hat r(a)/8=4x(a). Even spectra with k=0 need w divisible by 16, so they occur at 912 but not at 904.

For k=1 and p=512 we use 84D+65c≤41216, c≥100 from [upper712.md](upper712.md#even-spectrum-with-512-odd-quotients), and the split of [top9_even920.md](top9_even920.md#uniform-consequences-at-rank-two) into 84D+67c≤41216 for κ=0 and 497D+390c≤243712 for κ=1. Here D+e/4≥D+60>448 excludes a linear structure, as the lower bound c≥100 requires. For k≥1 and p≥768 we use e≤1920−7D/2−p/4 with c≥94 for k≤3 and c≥96 for k=4,5, raised to multiples of four. A linear structure is excluded since D+60>480−p/16 in all these cases. For k=0 we use e≤1920−4D when p=0 and e≤1920−7D/2−p/4 otherwise.

For k=0 the arguments of [upper712.md](upper712.md#the-size-of-c) apply with the 912 numbers. If c≤84 then C has full affine span, c≥80 by the two contractions result, and C has an empty nine-flat. If c=88 a magnitude of at least 12 leaves a side of at most 38 points, which again gives an empty nine-flat. With z₁<8 the cost of an empty nine-flat is impossible for D≥400, both for p=0 and for p=1024. For p=1024 we have e≤264, while z₁≥8 and c≥80 would give e≥272. Thus **p=1024 is excluded at 912**. For p=0 the checker lists the 18 pairs (D,c) that remain.

## The mod-eight test

This is the test of [upper712.md](upper712.md#exceptional-positions-at-920) at 920. Put H=hat T/8, so H(0)=w/8 and ΣH²=32w. It uses

    H ≡ (1/2)·hat(3·1_S + 2·1_J + 4·1_Z)   (mod 8)

at every frequency. At 912 the residue at zero is two, so even residues occur. For a residue h put ψ=4−h. Then H+ψ≡4 modulo eight, so

    H² + 2ψH ≥ 16 − ψ²

for every H with that residue, which equals h(8−h). Summing over the 2^(11−d) lifts of each class, and using T=1 on J and T=0 on S and Z for the pairing with hat ψ, gives the lower bound of the cited test. A list is excluded when this bound exceeds 32w. If the default ψ fails, the checker tries integer changes of ψ by coordinate ascent. One list at 912 needs a multiplier found by a linear program, stored in the checker and verified exactly.

The exceptional sets are enumerated as in the cited checker. Each new point of J or Z lies in the current span or is the next basis vector. For rank two, b=4 gives a translate of V. The checker shows that all 420 eight-point sets through zero with zero sum and coordinate Gram rank two form one affine class, {0,1,2,3,4,5,8,9}. For b=10 we use the single class {0,1,2,4,8,16,3,5,6,31} of [upper712.md](upper712.md#excluding-b10).

## The three lists at 912 with D=404

The lists left at D=404 have J empty and Z={z,z+s} with s a nonzero vector of V. We now derive their structure.

**T is invariant under translation by s.** Restrict the test to the perpendicular of s, setting ψ and the bound to zero off it. The checker finds the floor 27776 there. Pairing frequencies a and a+s shows that the squared sum of H over a·s=1 equals 16 times the weight of the derivative Δ_sT on the ten-bit quotient. That weight is therefore at most (29184−27776)/16=88. A nonzero quadratic on ten bits has weight at least 256, so Δ_sT=0.

**Consequently κ=0.** Since Δ_sT=0 we get i_sA=0, so Δ_s q is affine, say λ·y+c₀. Then hat r(a)=±hat r(a+λ) for all a. The odd positions of x form the nine-flat L, a coset of V^⊥, so λ lies in V^⊥. The constant second difference of q on V is κ=λ·h for the other basis vector h of V, hence κ=0. Also λ≠0 since q has no linear structure. Now 84D+67c≤41216 gives c≤108.

**The even time word has a split autocorrelation.** Transforming the square identity (Y₀/2)²=16−7T−12·1_S−8·1_J−16·1_Z of [upper952.md](upper952.md) gives, off the origin,

    4(u⋆u) = −7H − (3/2)hat(1_S) − hat(1_J) − 2hat(1_Z).

At every a with a·s=1 all four terms on the right vanish, since H vanishes there and S and Z are unions of cosets of s. So the autocorrelation of u vanishes on that half-space. Equivalently the two halves of u on the cosets of the hyperplane a·s=0 have Walsh transforms with disjoint supports. In particular |Y₀| is invariant under translation by s.

These three lists are not excluded yet. Only κ=0, c in {100, 104, 108}, a nonconstant affine derivative of q along s, and the two symmetries above remain.

## The rank-four type at 912 is nearly tight

For k=2, p=768 and D=408 the ordinary even inequality of [the cubic reduction](../spectral/cubic.md#spectral-cost) is almost an equality. Its pointwise form is

    x² + 4|v| − (x mod 2) − 4xv ≥ 0,

and the slacks add up to 7680−14D−p−4e=1200−4e. This is 48−16z₁ for c=96 and zero for c=100. Every position with positive slack costs at least four. With zero slack, v=0 forces |x|≤1 and v=±1 forces x in {v,2v,3v}.

Thus for c=100 the word g=x−2v is ternary and supported exactly on the odd set Ω of x, the support of a rank-four quadratic of weight 768. Its transform is hat g=8y with y=r(4G−1), as in the p=512 comparison. For c=96 the same holds except at no more than twelve positions. Moreover Ω is a union of six cosets of the seven-dimensional annihilator of V=im Ξ. Hence on every coset a₀+V the restriction of y is a combination of the six characters of V given by those cosets. Its four-bit transform vanishes at the ten other characters. Here y takes only the values ±1, ±3, ±11 and ±15 when z₁=0. We have not yet turned this into a contradiction. It is the natural starting point for the rank-four type.

## Verification

Run `python3 -B check_top9_even912.py` with assertions enabled, or `bash verify_top9_even.sh`, which compares with the [transcript](top9_even912_checks.txt). It takes about 15 seconds.

* The type lists are generated by looping over k, p, D, c and b with the inequalities above, and the key sets at 912 and 904 are asserted. The k=0 reductions at 912 are checked over all (D,c,z₁).
* The test reproduces the 188 excluded lists of upper712 at 920 as a consistency check.
* The enumeration counts are asserted: 24, 4, 23, 24120, 538, 1160 and 22960 lists. As controls, three lists survive at D=404 and 1217 survive the default multiplier for b=8 with |J|=|Z|=2.
* The perpendicular floor 27776 is recomputed for each of the three lists.

## Scratch results, not in the checker

* For b=8 with |J|=|Z|=2 at 912, a linear program over real multipliers still leaves 738 of the 1217 lists. For b=8 with |J|=4 and |Z|=1 there are 642,672 lists, of which 64,717 survive the default multiplier. The case b=4 with t=12 has too many lists to enumerate this way.
* A linear program in the fibre and spectral variables of the p=512 comparison, with the fibre products fixed by κ, is feasible at D=404 for c up to 108 and at D=408 for c=100. It excludes D=408 with c=104 for κ=1, in floating point only.
