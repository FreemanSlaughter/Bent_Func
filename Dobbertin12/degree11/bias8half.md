# Biased weight 560, rank-eight variation and nonconstant shift

For the [rank-eight model](rank8_560.md) with t=992 or 1056, we show that the only possible weight of T+Δ_z F on the ten-bit core is **256**.

## Coordinates and charges

Use x on eight bits, y on two and the radical z. Put

    L=σ₂(x),  b=1+σ₃(x)+σ₄(x),  Q=y₁y₂,  B=b+LQ,  J=B+zL,
    A=F₀,   M=Δ_z F=L+s(y),   R=T+M=Q+α(x).

Here A+B is quadratic or lower, s and α are affine. To arrange the stated split, translate the X half alone and modulate both halves by the character given by the change of T as in [the switched case](switch532.md). Indeed the polar of M acts nonsingularly on x and that of R on y, so we remove the x slope of M+L and the y slope of R+Q simultaneously. The translated A is modified by T times an affine word, cancelling the cubic introduced on translating B by contraction of its fourth part. This preserves the vanishing of X at some point. Permuting the first three y labels 0,1,2 (fixing 3 where Q=1) leaves four choices for s, namely 0, 1, y₁ and 1+y₁.

Write n=wt T on the core, ℓ=wt M, u=wt R. These belong respectively to {496,528}, {480,512,544}, {256,512,768}. Set

    χ=(−1)^(α+s),  δ=(−1)^Q,  σ=(−1)^z,
    S=L−2b with the value changed to 2 at x weights 1 and 8,
    Z*=χ(δ−2σS),    V=(Z−Z*)/8,   W=V₀+V₁,
    D=(X₀−X₁−4M)/8,    K=A+D+LR.

Take the quotients modulo two. As in [the balanced model](j8balanced.md), Z* has fourteen normalized Walsh coefficients of magnitude 1/2 and all others zero. The values of (−1)^T Z* are 1 on J=0 and 5 or −3 on J=1. The correction V has degree at most four and W at most three by integer coefficient divisibility. The z difference of X+Z equals

    4M−4χS+8(D+W) modulo sixteen.

All coefficients of order at least three vanish modulo sixteen. Expand M=L+s−2Ls and S≡L−2b modulo four. Thus modulo quadratic and lower terms

    D=b+Lα+W,    K=W.

At fixed y, the fourth part of D on x is Γ₂ of the polar of L. Its ones at L=s span the eight-space and number at least ten by the [sixth-part Gram argument](rank8_560.md) applied to D(1+M).

Put

    p=wt(T on M=0)=(n−ℓ+u)/2,  U=(−1)^A T(1−M),
    d=wt(D on M=0),   O=wt(V on J=0),   C=wt(K on R=0),
    h=wt(K on T=M=1),   k=wt(A on T=M=0),
    I=wt(D on T=M=0),   i=wt(AD on T=M=0),   j=I−i,
    E=7(k+h)+6(d−i)=6d+I+7C−8j.

Indeed j counts KD on T=M=0. Hence E≥6d and E≥6C. With unnormalized ten-bit transforms the [paired inequalities](switch532.md) give

    32E+192O+Δ ≤ H(n,ℓ,u)=152n+63232−112·560−16ℓ−96u,
    Δ=64p−4Σ(|hat U|−16)₊ ≥ 0.                                  (1)

Here D uses the opposite difference from that reference, so on T=M=1 the active parity difference is A+D. There are (ℓ+u−n)/2 inactive M ones charged 112 apiece. The odd-channel estimate allows adding 4(36 wt(TM)−8h−Σ|hat((−1)^A TM)|) to the left. The [second comparison](pure448.md) also yields

    32E+192 wt V ≤ 192n+6912−56(ℓ+u).                            (2)

This uses only the fourteen half coefficients of Z*, |Z−Z*|<24 and the same inactive and active charges, dropping the signed tests.

For u=768 the right side of (1) is negative. Henceforth u=512, so α is nonconstant. We have d≥40, H≤23936, d,C≤124 and wt V≤234.

## Cost of a nonzero V

We show O≥44. By the [small weight classification](cubicfactor.md) the only possibilities are 128,192,224. An affine seven-flat has at least 44 points off J by [the balanced analysis](j8balanced.md). A sum of two such indicators with weight 224 therefore has at least 88−32=56 off J.

Otherwise V is a quadratic q of rank four or six on a nine-flat P, zero off it. Write w=wt(J on P). Then

    2O = wt V + wt(J+q on P) − w.

On P the ambient rank-ten polar restricts with rank at least six, or at least eight if the direction excludes z. The [quartic bounds](quartic8.md) therefore give at least 8·8=64 or 2·46=92 respectively by slicing along a nonsingular subspace. The [nine-flat check](check_bias8flat.py) gives w≤200 or w≤208 respectively. This settles weight 224 and all but 930 flats at weight 192.

At 192 the sign of q has sixteen normalized coefficients of magnitude 1/4 on a linear four-space, positive at zero. Thus for the unnormalized transform h of J restricted to P,

    8O ≥ 3(512−w)−Σ |h(a)|,

summing on the fifteen nonzero frequencies in that four-space. For each remaining P use the fifteen largest nonconstant magnitudes. Where that fails, the checker verifies that at most five of the fifteen can exceed twenty, since every six such frequencies have rank at least five. This suffices. The enumeration uses two independent normals i,j ordered by i<j<i+j, both levels independently, and the least representatives of the quotient by their span. Those representatives form a linear complement by pivot elimination.

## The two scans

Both parts of the [C++ checker](check_bias8half.cpp) use quadratic corrections on x, enumerated by the 12346 simple graphs up to permutations of the eight coordinates. Permutations preserve L and b. A quadratic on the core has a common quadratic part g on x, four slopes whose sum is zero and four independent constants, and conversely.

**W nonzero.** On M=0, A=b plus a quadratic since LQ=sQ depends only on y. For each graph and each nonconstant α, on a label with s=v the signed transform of b+g on L=v and a·x=f is

    (Xᵥ(m)+(−1)^f Xᵥ(m+a))/2,

where a is the slope of α and Xᵥ transforms (−1)^(b+g)[L=v]. Thus each slope gives a minimum k contribution by choosing the constant, and the opposite level gives the signed transform for Δ. On both levels adding a to the slope only changes signs, so reduce the first three slopes modulo a and take the fourth by addition. Order the slopes at identical (s,Q) labels. For Δ try both sign parities on the four labels, sufficient up to affine y modulation. This relaxes the link between active and inactive signs.

Prune whenever 224k>H−192·44, using remaining minima. Since the D support on M=0 spans each x section, it meets the opposite α level at least once per label. Thus d−i≥max(4,40−k). Among 1140773 trials the largest value of H−192·44−224k−Δ−192 max(4,40−k) is −32.

**W zero.** On M=0 now D=b plus a quadratic since Lα=sα there. The scan of these words through 192d≤H(528,ℓ,512) gives 118 records. Write D₀ for the corresponding b plus quadratic on the full core. K is quadratic. Use α as one x coordinate and call the remaining seven x′. On R=0 substitute α=Q. A nonzero common x′ polar costs at least 4·32=128 in C. Thus the four restrictions are affine, and either they all vanish or exactly one label is marked by a nonconstant affine word g(x′), costing 64. In the latter case subtract ([marked]+R)g, a quadratic since [marked]+Q is affine. A quadratic vanishing on R=0 equals Rλ(y) for affine λ, since its derivative in α is affine and any x′ slope in it would give a cubic Qx′ term. Thus K equals Rλ, plus the marked term if present.

In the marked case E≥6d+7·64−7 max dᵧ, where dᵧ are the four row counts, since j≤I and j≤max dᵧ. This leaves only two records, both d=40 with M=L and D=b on M=0. For Δ we may ignore affine modulation on M=0,R=1 and sign D only by [marked]g there. Test every affine g on x, both types of marked label (0 or 3), every weight of a and both constants in α. The largest remaining allowance is −2176.

In the unmarked case E=6d+k and Δ is computed with D₀ in place of A. Every nonconstant α is tried. The scan leaves 1020 records at d=40 and 80 records at d=80. In fact

    A=D₀+MQ+Rλ+sR+cM

for a constant c. The two sides agree on M=0 and have identical terms of orders at least three. A quadratic vanishing on M=0 is zero or M. Indeed at fixed y its sign transform at zero plus that after adding M must sum to at least 240. Unless one word is constant, the sum is at most 160 by the complementary rank bound, and the common x polar fixes the same choice for every y. On T=M=1 the formula gives A=D₀+Q+c. The odd test in (1) now excludes d=80 with largest slack −992.

## The records at d=40

All have M=L and D=b on M=0. Thus A=B+Rλ+cL after adjusting c. Put

    X*=(−1)^λ(1−χδ)+2σ(−1)^c χS.

This agrees with X modulo eight, since it differs from 1−Z* by 4Rλ+4cL modulo eight. Its normalized transform shares the fourteen half magnitudes of Z*, with one extra unit character, disjoint from these since α is nonconstant and the character is z-even. Thus the mean of X*²+Z*² is 8, and the mean of XX*+ZZ* is at most 4 by frequency disjointness and the half bound on X,Z.

As in the [sparse comparison](biascells.md), let a′, c′ and f′ count odd, zero and magnitude-three entries respectively in the two integer quotients (X−X*)/8 and (Z−Z*)/8 together. Their magnitudes are at most three. Expanding the squared differences gives

    2048 = 4 mean(X²+Z²) ≤ 2048−3a′/8−c′/2+f′.

Magnitude three requires |X*|≥6, possible only on the ten x points with |S|=2 and for at most one z per core point. Thus f′≤40. Both parity words have degree at most four by the half-integral spectra, so a′ positive implies a′≥128, impossible. Now f′=0 and c′≥1 since X vanishes somewhere and |X*|≤6. This final contradiction excludes u=512.

Run the Python checker with NumPy 2 or later and compile the C++ checker with GNU C++17, optimization and assertions enabled.
