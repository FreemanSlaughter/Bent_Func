# Biased rank-eight variation at u=256, C=0 and W nonzero

Use [the half comparison](bias8half.md) with u=256. Thus α=0 and R=Q. We exclude C=0 with W nonzero. In addition to the section costs, we use a pointwise consequence of the disjoint channel spectra.

## Two section bounds

Number the y values 0 through 3 with Q=1 only on the last. Since K is cubic or lower and vanishes on the first three sections, it equals Q times an affine x word. Thus D=A there. Write k for the total number of A ones on M=0 in these three sections and d₃ for the last D count on M=0. Then E=7k+6d₃. Define

    Bₒ = max(0, 36 wt(TM) − Σ |hat(TM (−1)^A)|).

By (1) and its odd-channel refinement,

    224k+192(d₃+O)+Δ+4Bₒ ≤ 152n+512−16ℓ−96·256.          (3)

The [checker](check_bias8zero.cpp) uses the same graphs and four affine choices of s as the half comparison. Put a=s(3), and order the first three labels so that their s values are a,b′,b′. The pairs (a,b′) are 00,11,10,01. Write g for the common quadratic part on x in A+B. For v=0,1 form the eight-bit transform

    Hᵥ = hat([L=v] (−1)^(b+g)),    Nᵥ(i)=(136−16v−|Hᵥ(i)|)/2.

Take the x slopes in A+B in that order to be k′,i,j,i+j+k′. The last equality follows by degree. Use Nₐ(k′)+N_b′(i)+N_b′(j) as a lower bound on k by optimizing the constants. For Bₒ, at each x frequency take the three values of H on the complementary L levels shifted by the respective slopes. Sum the absolute values of the four signed sums with first sign positive. This is exact since the four characters on any three y values give these patterns up to sign, regardless of the constants. Finally

    Δ=64(136−16a)−16 Σ (|Hₐ|−16)₊

because T(1−M) is supported on the last y value, L=a. The x slope there only shifts the absolute spectrum.

First assume O≥44 and charge 44. Since K on the last label is affine, d₃≥min Nₐ. The checker tries all slopes surviving (3) with Bₒ dropped, then calculates Bₒ. It orders i≤j and k′≤i when all three labels have the same s, and tries slopes by increasing cost. The maximum remaining allowance is 5952, so O≤44+5952/192=75. This bound also holds when O<44.

## Determining V

Each of the four W sections is quadratic or lower with common polar since K+W is quadratic or lower. If that polar is nonzero, it has rank two. Indeed higher rank forces total weight at least 384 while wt W≤wt V≤340 by (2). So each section w has

    2 wt(w on L=0)=wt w+wt(w+L)−120 ≥64+112−120=56.

Here the polar of w+L has rank at least six. On L=0 the support of b consists of the ten points I of [the rank-eight model](rank8_560.md), of which any nine are affinely independent. At weight 64 the support of w is a six-flat meeting I at most seven times. At higher weight the same displayed estimate with at least 128 instead of 64 suffices even subtracting ten points. Consequently each section has at least 21 ones with L=b=0, charging O≥84, impossible.

Thus the W sections are affine. Each nonconstant affine word has at least 56 ones with L=b=0 by direct enumeration, and the constant one has 126. Hence W has exactly one nonzero section, a nonconstant affine word. We claim wt V=128. Otherwise wt V≥192 by the quartic gap.

On the three remaining labels V₀=V₁. Any one of these identical pairs with support of size at least 32 contributes at least 22 to O since only points in I can have J=1 at both z values. The fourth part on x is common. If it is nonzero then all three pairs have support size at least 16, and each contributes at least eleven. Indeed at 16 a four-flat contains at most five points of I, and the next weight is at least 24. With fourth part zero a nonempty pair already costs at least 22 by the cubic minimum. Finally if those three labels are empty then the exceptional label has at least 32 double ones outside W, again contributing at least 22. Each possibility gives O≥56+22>75.

Thus V is a minimum quartic, an affine seven-flat, projecting bijectively to the affine hyperplane in x on the one label where W is nonzero. Write w for that hyperplane indicator and e for its slope. The graph of z is affine on the hyperplane. Minimizing O over graph choices gives

    wt(w on L=b=0) + (wt(wL)−max |hat(wL (−1)^b)|)/2.

The constant Q on the chosen label may be absorbed in the graph. Testing both constants for all nonzero e gives only 64 or values at least 78, with 45 possible slopes at 64. The slope of K on the last label is also e. Indeed summing the four sections of K+W gives a constant. We may now charge 64 and use the strengthened bound

    d₃ ≥ min Nₐ(i+j+k′+e)

over these 45 slopes.

## A spectral correction to Δ

Let r=(−1)^T, U=T(1−M)(−1)^A and let t,z be the normalized transforms of X₀+X₁,Z₀+Z₁ on ten bits. At each frequency one is ±1, the other zero. In deriving (3) the [sum channel](aff528.md) replaces

    4 hat(U)t + 2 hat(r)z

by its maximum max(4|hat(U)|,64) at each frequency. Indeed the active sum contributes the first correlation and the odd-half reserve contributes the second. Thus we can add the total loss in this maximization to the left side of (3).

Put h(v)=|Hₐ(v+i+j+k′)|. Thus |hat(U)| equals h at all four y frequencies above v. Define the provisional spectrum z* to be sign(hat(r)) where h<16 and zero elsewhere. At frequencies other than ties h=16 the loss is at least λ|z−z*| with

    λ=min({64} ∪ {4|h(v)−16| : h(v)≠16}).

This follows by checking the four possible pairs (t,z). To bound the discrepancy, average the inverse transform against ψ=(−1)^(Q+s) over y at a fixed x. The actual average of (Z₀+Z₁)ψ has magnitude at most

    P(x)=34−4L−8(1−L)b,

since |Z|≤17 on J=0 and |Z|≤13 on J=1. The provisional average is the eight-bit transform evaluated at x of

    2 sign(hat((−1)^L)) [h<16].

Indeed r=(−1)^L ψ and the normalized coefficients of ψ have magnitude 1/2. Each spectral discrepancy contributes at most half its magnitude to this average. The four frequencies over a tied v cost at most two in the average with no loss charged. Hence if F denotes the provisional average and t₀ counts tied v, the additional charge is at least

    2λ max(0, max_x (|F(x)|−P(x)) − 2t₀).

After charging O=64 and using the 45 slopes, just 258 triples pass (3), all with (a,b′)=(0,1). Adding this last charge gives maximum remainder −320. This proves the exclusion. Compile with GNU C++17 and assertions enabled.

    g++ -O3 -std=c++17 check_bias8zero.cpp -o /tmp/bias8zero
    /tmp/bias8zero
