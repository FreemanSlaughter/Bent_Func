# Balanced parity at weight 584 with varying radical

Use the [classification at 584](vary584v.md). It has three classes with Δ_z J≠0. We exclude **class I at t=1024** in the [rank-ten normalization](allranks.md). For classes II and III we record certified necessary conditions only. Those two classes remain open at t=1024.

## Class I

Here J=B+zL with

    B=1+σ₃+σ₄,   L=x₁(1+x₂+x₃+x₄+x₅),   e=(x₁,1+x₂+x₃+x₄+x₅),   L=e₁e₂,   S={L=1}.

This is the model of the [rank-two proof at 560](j2balanced.md) and of the [proof at 576](balanced576.md) with a different second normal. Those proofs use the following properties of the model and nothing else. The [checker](check_balanced584v.py) verifies each of them directly.

1. Q=pol σ₂ is J−I on ten coordinates and is its own inverse. The normals n₁=x₁ and n₂=x₂+x₃+x₄+x₅ satisfy n₁Q⁻¹n₂=|n₁||n₂|−n₁·n₂=4, even. Hence Q′=Q+pol L is nonsingular, and Q,Q′ restrict to the same rank-six form on the common direction space of the four label sections.
2. L is the product of two affine bits. These can be taken as coordinates, so the integer divisibility arguments at 560 are unchanged. The normalized spectral absolute sums of L and (−1)^L are one and two.
3. The core is the same B, with the lift m=⌈wt x/2⌉−1, r₀=(−1)^m, G=r₀(2m−3), G≡1−4B modulo eight. The normalized spectral absolute sum of 2m−3 is six.

By the first item the [translation argument](boundary532.md) gives F=F₀+zL. Take T=q+z, R=(−1)^q and D=F₀+qL. The fourth part of D is Γ(Q′). Keep a,i,u,v,c,l from the 560 proof and the digits

    P=(v−2+4L)/8,   H=(Z₀+Z₁−4L)/8,   H₀=(l−4L)/8=H+qL,
    N=(v−2+4L)/16,   N′=(Z₀+Z₁−4L−8H)/16,   E=(a−2(−1)^(D+L))/8,

each reduced modulo two, each later division used only after the earlier digits are fixed.

### Integer bounds

The rows are those of the 576 checker. They are both energy identities, the channel inequalities and the required zero of the [balanced proof](bal10.md), the label counts 256 on each side, section weights 32 through 224 and whole weights 232 through 792 for D and D+P, section weights 32 through 224 for B and B+H₀, the bounds |Σχv|≤1024 and |Σχ(−1)^L v|≤2048 for the four label characters χ, the exact counts of (e,B,G) on the Z side, and |ΣGc|≤6144. The counts are

| e | (B,G)=(0,1) | (1,−3) | (1,5) |
|---|---:|---:|---:|
| 00 | 208 | 48 | 0 |
| 10 | 184 | 68 | 4 |
| 01 | 212 | 42 | 2 |
| 11 | 188 | 62 | 6 |

with e written as e₁e₂. The [integer multipliers](balanced584v.json) and the [local maximum rule](bal10.md) give the following, in this order.

* wt P≤91. Since P is cubic or lower, P=0.
* Then wt N≤47. Since N is quartic or lower, N=0. As at 560, (−1)^L u≡2−8D+16E modulo 32 and the [sparse reconstruction](bal560.md) applies to D,E with Q′. Thus wt E is even and at least twelve.
* Then H has at most 83 ones outside S. It is quadratic or lower since P+H is. A nonzero common quadratic part on the three outside sections costs at least 3·64 and a nonzero affine restriction at least 128. Thus H=εL for a bit ε.
* Then N′, cubic or lower, has at most 29 ones outside S. The alternatives 3·32 and 64 show it vanishes there.

Put B₁=B+H₀=B+L(q+ε). As at 560, C₁=((−1)^L c−2+8B₁)/16 has even weight at least twelve, |ΣGl|≤6144, and |ΣL(−1)^H₀ f|≤1024 for f=c,l.

### Final cases

Group the 2048 affine corrections of q₀=m mod 2, absorbing ε, by the counts of H₀ ones at G=1,−3,5. There are seventeen triples. Two corrections that agree on S give the same H₀, so every multiplicity is divisible by four.

| Triple | Corrections | Triple | Corrections | Triple | Corrections |
|---|---:|---|---:|---|---:|
|56,56,0|4|90,33,5|168|104,36,4|180|
|76,30,6|12|92,32,4|240|106,17,5|24|
|80,28,4|60|94,31,3|640|108,34,2|60|
|82,45,1|24|96,30,2|240|112,32,0|12|
|84,26,2|180|98,29,1|168|132,6,6|4|
|84,44,0|16|104,18,6|16| | |

For sixteen triples, dropping the lower bound of the first energy identity gives Σ(u²+c²)≤1048157<1024². The largest value occurs at 82,45,1.

The remaining triple 56,56,0 is the single word H₀=Lq₀. There the checker gives

    wt E≤17,      364≤wt D≤510.

By [reconstruction through eighteen](bal560.md), a support of size 12 for E forces wt D=232 or 792, size 16 forces wt D in {288,348,676,736}, and sizes 14 and 18 do not occur. Since wt E is even, at least twelve and at most 16, every possibility contradicts the interval for wt D. **Class I is excluded at t=1024.**

As a second route, wt B₁=232 at this triple, so the [moment enumeration at 560](j2balanced.md) applies as at 576. Its four possibilities have wt D=232,792,328,696. None lies in the interval.

## Classes II and III

Both have rank pol L=4 and rank(Q+pol L)=6. Let U be the radical of pol L and K the radical of Q+pol L. Then U∩K=0, since a common vector lies in the radical of Q. So the ten-bit space is U⊕K with dimensions six and four, and for r in U, k in K we have Q(r,k)=(Q+pol L)(r,k)+pol L(r,k)=0. Thus Q is the orthogonal sum of its nonsingular restrictions to U and K, and the images of pol L and Q+pol L are complementary. This is the structure used for the [varying model at 544](bal544.md). Take four label coordinates e vanishing on U, so L depends only on e, with six ones among sixteen labels. As there, translation gives M=Δ_z F=L+φ(e) with φ affine, and the digits

    P=(v−2+4M)/8,   H=(Z₀+Z₁−4L)/8,   H′=(l−4L)/8,   π=(a−2(−1)^(D+M))/8

have the same properties. In particular P and H are quartic with fourth part Γ(pol L), the product of the four label coordinates, by the [digit lemma](r10pairs.md). Write h for the weight of H on L=0.

The [second checker](check_bal23_584v.py) uses the rows of the [544 calculation](check_bal544.py) with the following changes. Counts, section bounds 8 through 56 and exact types (e,B,G) are imposed on each of the sixteen labels. The character bounds are imposed for all sixteen label characters χ, namely |Σχv|≤1024, |Σχ(−1)^L v|≤4096 and |Σχ(−1)^L f|≤8192 for f=u,c,l. The lift of the core in class III is the weight-260 lift of the [balanced proof](bal10.md) with |ΣGc|≤7168. With [integer multipliers](bal23_584v.json) it gives

| Assumptions | Class II | Class III |
|---|---|---|
| None | wt P≤129, h≤73, wt π≤56 | wt P≤129, h≤79, wt π≤56 |
| wt P≥128 | h≤22 | h≤22 |
| wt P=64, wt(BH(1+L))≤28 | h≤58 | |
| wt P=64, wt(BH(1+L))≤10 | | h≤52 |

Weights of quartics on ten bits are divisible by four by McEliece's theorem, and wt P≥64. The U slopes and U polars of P and H are words in e of degrees at most two and one, and P+H is a quadratic plus a word of e alone, as at 544.

**Weight 128 is impossible.** Suppose wt P=128, so h≤22. A nonzero common U cubic in H costs 10·8 on L=0. A nonzero U polar, affine in e, costs 4·16 there, since a nonconstant affine bit on the labels has at least four ones on L=0. Thus H is affine along U on every label. The U polar of P is then common, and it vanishes since it would cost 16·16. The slopes of P are not all constant, since wt P is neither an odd multiple of 64 nor 512. Each label with a nonzero slope costs 32, so at most four labels occur. A nonzero quadratic on four bits with at most four ones indicates an affine plane, so all nonzero slope components of P indicate one plane. The same component of H differs from it by an affine bit. Its polar has rank two, so it has 4, 8 or 12 ones. The six labels of L=1 contain no affine plane, since no four of them sum to zero. Hence this component is nonzero at a label of L=0, and h≥32. This contradicts h≤22.

**One label.** Hence 64≤wt P≤124. Every difference of P along U is quadratic or lower with weight at most 2 wt P≤248, below 256, so it vanishes. Thus P is a union of labels of 64 points each, hence one label, and wt P=64. Now H is a quadratic plus a word of e alone. A nonzero common U polar of H would cost 10·16 on L=0, and nonzero U slopes would cost 4·32 there. Both exceed h. Hence H depends only on e, and h is zero or 64. If h=64, then H is one label on L=0 and wt(BH(1+L)) is the weight of B on that label, at most 28 in class II and equal to 10 in class III. The last two rows give h<64. Therefore

    P is one label,     H is an odd set of labels inside L=1.

The parity of the set comes from the fourth part of H.

Nothing further is proved here for these two classes. The later steps at 544, in the [single-label reduction](bal544.md) and [its completion](close544.md), depend on the core sections, which differ. On the labels the section weights of B are 28 once, 8 nine times, and 22 six times in class II, and 40 once, 24 five times, and 10 ten times in class III, against 8 ten times, 22 five times, and 42 once at 544.

## Verification

Run in the degree-eleven directory with NumPy 2 and assertions enabled.

    python3 check_balanced584v.py
    python3 check_bal23_584v.py

Both use integer arithmetic only and take about one second together. Each comparison is also evaluated without multipliers and with single multipliers removed, as controls that the required limits can fail. The reconstruction and moment checks cited from 560 are run by [the 560 script](verify_progress560.sh).
