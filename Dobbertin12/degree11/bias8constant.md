# Biased weight 560, rank-eight variation with W zero at u=256

Use [the rank-eight comparison](bias8half.md). Here R=Q and both D+b and K are quadratic or lower because W=0. We exclude this case for both biases. We use an active parity bound from a binary Gram matrix and a spectral estimate that weights each coordinate separately. The [checker](check_bias8constant.cpp) uses only integer arithmetic.

## The four labels

Order the first three y labels so the four values of s are a,c,c,a. Up to permutation the four cases are (a,c) equal to 00, 11, 10, 01, in this order. The final label is Q=1. Write d₃ for the weight of D on M=0 there. At the first three labels let kᵢ count A on M=0, tᵢ count K there, and eᵢ count A there outside K. In the notation of (1) of the comparison,

    E=6d₃+7C+Σ(kᵢ−tᵢ+6eᵢ),    C=wt(K on Q=0).

In particular 6C≤E≤1500. Write g for the quadratic part on x of A+B. Enumerate it up to permutations of x as in the comparison. For each g use

    Xᵥ=hat([L=v] (−1)^(b+g)),    Nᵥ(i)=(136−16v−|Xᵥ(i)|)/2.

These are eight-bit transforms. For a first-label slope i of A+B the minimum kᵢ over constants is Nᵥ(i) with v the s value on that label. Over all graphs and slopes the checker verifies minima at least 10 on L=0 and 20 on L=1. This also bounds d₃ by 10+10a from below, since D+b is quadratic or lower. In (1),

    Δ=64(136−16a)−16Σ(|Xₐ|−16)₊,

since U is supported on the last label, with the transform shifted by a slope and repeated four times. For the odd test on TM the three slopes shift the three transforms on L=1−v. Their four signed sums up to overall sign give the transform across y. The constants on these three labels only apply an affine modulation in y. We may permute the three labels together with their s values, or order slopes at equal s values.

**Nonzero x polar of K.** All first three sections must be six-flats. A polar of rank at least four costs at least 3·96>250, while for rank two even one section larger than 64 costs at least 128+64+64>250. Thus C=192. Restricting L to a six-flat leaves rank at least four, so tᵢ≤40. Also eᵢ≥3 by the Gram bound in the comparison. Indeed the affine evaluation rows on the A support on M=0 have rank nine and the part in a six-flat has rank at most seven. The number outside is at least two by dimension alone. For the sharper bound, the sum of the support points is zero and their count is even, so if there were exactly two points outside, their images in the two-dimensional quotient by the six-flat direction would agree. This contradicts affine spanning. Thus use eᵢ≥max(3,kᵢ−40). Minimize each kᵢ separately. Even this relaxation fails (1).

**A single marked label.** For zero x polar and C>0, only one nonconstant affine section of K is possible, with C=128. Call it marked. On it write k′ for the weight of A+K on M=0 and t for that of K there. The contribution 7·128+k−t+6e equals

    7·128+4k+3k′−4t.

Take the two slopes i and j of A+B and A+B+K on the marked label, necessarily distinct. The slope of K there and on the last label is i+j. Hence if f and g′ are the two unmarked slopes of A+B then D+b has last slope j+f+g′. Use the corresponding N values independently for k,k′, the unmarked counts and d₃. For t use its maximum at slope i+j from the transform of [L=v], at most 72−8v. The lower bound 7·128+k−t is also used before choosing j. In the odd test h=128−t and the total charge decreases with t even after the odd test. The checker tries both types of marked label when s varies. It excludes every choice by (1) and the unweighted odd test.

## The Gram test when C=0

We now have K=κQ for a bit κ. Thus E=7Σ kᵢ+6d₃. The last slope of D+b is the sum of the first three slopes of A+B, and either last constant is allowed.

First suppose V=0. At a fixed label with Q=0 put H equal to the integer sum of the monomials of g, the binary dot product specifying the slope and the constant of A+B. Then X₀+Z₀≡1+4H modulo eight, and its difference from 1+4H has integer coefficients divisible by sixteen in orders at least four. Consequently on M=1 the active parity π=(X₀−2(−1)^A)/8 agrees modulo a cubic with

    (1−(−1)^s(1−2S)+4H−2(−1)^A)/8.

Here and below take these quotients modulo two. With vₓ=(1,x), the matrix Σ Mπ vₓ vₓᵀ over the binary field is unaffected by a cubic correction since 2+3+2<8. Its rank bounds the number of π ones from below. Compute this rank for each constant, add half the excess of its kᵢ over N, then take the minimum. Let r₀ be the sum of these three minima.

For V nonzero instead take r₀=0 and charge O≥44. Indeed the [seven-flat and nine-flat estimate](bias8half.md) gives this through weight 224. At larger weight the identical slices of V give O≥wt(V)/2−40, since the only core positions with both J entries one have L=0 and b=1.

Use units of four in the rest of the proof. On TM=1 the two active parities agree since K=0. Put uₓ=X₀−X₁ and G=TM(−1)^A. The active pair defect divided by four is at least 112π and also at least

    96π + w(36−G uₓ)

for any w in [0,1]. This follows by summing the [two active bounds](aff528.md). Hence after using the minimum kᵢ counts we can charge

    max(112r₀, 96r₀ + 36Σ w − Σ |hat(wG)|),                      (3)

with w zero outside TM. The half excess in r₀ is valid because a unit of excess costs 56. Arbitrary constants on the three labels are harmless by affine sign modulation.

## A weighted test on the even channel

Let p=136−16a, and write

    v=(−1)^(s+κ)(X₀+X₁),    c′=(−1)^T(Z₀+Z₁),    t₀=(−1)^(L+Q).

The normalized transforms of v and t₀c′ have complementary supports and nonzero entries ±1 by common modulation with the sign of s. Thus for real masks γ,β,

    Σ(γv+βc′) ≤ Σ max(|hat γ|, |hat(t₀β)|).

We give an improvement to the charge 20p+Δ/4 already included in (1). The loss in sign correlation on Z in these units is 16384−Σ c′/2. On X take γ=0 off Q=1. On the last label take the following ranges and contributions P to the lower bound.

| Case | Range of γ | P |
|---|---|---|
| M=0, D=0 | [0,1] | 36γ |
| M=0, D=1 | [−1,0] | 8−28γ |
| M=1 | [−2,2] | min(4γ,−28γ) |

Indeed after deducting 48D for M=0 or 28 for M=1 and the reserved 64 for any distinguished zero, the remaining X pair defect in these units plus γv is at least P. On M=0 the active sign after modulation is (−1)^D. The allowed v are −28,−12,4,20,36 and the least remaining defects are respectively 64,112,32,80,0 for D=0 and 8,24,40,56,∞ for D=1. For M=1 the analogous values are 0,32,0,32,∞ before a possible zero charge. A pair containing a zero has v equal to 4 or −12 and still has nonnegative remaining defect. These lists follow from the residues of the two slices and v≡4 modulo sixteen.

Put λ=β−1/2 in [−2,2]. After the baseline and O charges, the remaining Z defect plus λc′ is at least min(lλ,hλ) with the following endpoints.

| Case | V=0 | V nonzero |
|---|---|---|
| L=0,b=0 | −30,34 | −30,34 |
| L=0,b=1 | 2,2 | −22,26 |
| L=1 | −2,30 | −26,30 |

For V nonzero these are immediate ranges. For V=0 each signed Z entry is fixed modulo sixteen by the lift. On L=0,b=1 the sum has value 2 or differs by sixteen at cost at least 32. On L=1 the only value below −2 is −18, also costing 32. The prescribed range of λ gives the bounds.

Combining the two estimates gives the permissible replacement

    20p+Δ/4  →  16384+ΣP+Σ min(lλ,hλ)−Σ max(|hat γ|, |hat(t₀β)|).     (4)

The checker starts with β=1/2 and γ=(−1)^D on Q=1,M=0, zero elsewhere. It verifies equality with the old term at this initialization.

The [local check](check_b8local.py) independently tests the X and Z bounds by enumerating the allowed pairs at the endpoints of each linear interval in the mask parameters. In particular it tests the zero charge on inactive pairs and both inequalities used in (3).

## Exact verification

Compile with GNU C++17, optimization and assertions enabled. The checker first discards slope tuples by the minimum costs in (1), using the sum of the remaining minima to prune the sorted slope lists. For C=0 it then uses (3), and tries both last constants through (4) for each surviving tuple. Functions opt and even generate masks by integer updates clipped to the stated ranges, in units of 1/1024. Every score is evaluated directly, so neither convergence nor optimality is needed. The maximum in (4) uses (|x+y|+|x−y|)/2. A nonnegative score can safely be rounded down in units of four. Negative terms in the odd test are dominated by the first alternative in (3).

The four rows below show the numbers reaching the marked-label odd test and the two C=0 even tests. The last four columns give maximum slack at the respective final tests in units of four. A dash means the preceding bounds already suffice.

| a,c | Marked | Even V=0 | Even V≠0 | C=192 | C=128 | C=0,V=0 | C=0,V≠0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 00 | 510 | 14 | 14 | −1088 | −1040 | −35 | −494 |
| 11 | 3060 | 4372 | 0 | −576 | −1072 | −1649 | — |
| 10 | 180 | 196 | 12 | −1488 | −2056 | −1036 | −1453 |
| 01 | 4356 | 1096 | 32 | −16 | −864 | −576 | −955 |

Every possible C is therefore excluded.
