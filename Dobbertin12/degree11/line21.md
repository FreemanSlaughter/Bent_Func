# Type 21 on a matrix line at weight 1088

We treat both offsets in the [line comparison](detline1088.md). Write W,P,R for the residual polars in w,v,u order. Here W has half-ranks 2,1 before and after adding Q. The residual index y has seven bits. The class bit t is chosen for F. We have

    F = tuv + Uu + Vv + λw + A.

Here U,V,λ are the labels of F. Write C=Γ(Q) for the degree-four part of A on either class. The [finite check](check_line21.py) reruns the previous comparison for this type before the minimum over the full ranks of λ is taken. There are two extensions of one ordered row for offset zero, nine extensions of seven rows for offset one. For each, subtract just the bounds f,j for F,J before the mixed and parity tests, including the earlier frequency gain in f.

* The remaining allowance is at most 144. On t=0, V is zero. Thus P=0 and V is affine on t=1.
* On t=1 more than half of the active indices have λ=1. The word T+λ has weight 32 on that half. The allowance after charging six per active λ zero is at most 24.
* In increasing order the types of R and R+W are among (03,21), (12,30), (12,31), (21,22), (22,31). In particular they are distinct.

The [whole-cell parity](mv8.md) on active F is 1+K at t=0 and λ+K at t=1 for an affine K. A varying residual K costs at least 144 on the first half and a positive amount on the second, since a word of type 21 cannot vanish on its active set by the scalar weights. The constant choices on the two halves force K=1 on both, by the same allowance. On t=0 the mixed uv parity at w=0 equals the quadratic correction Y in the uv coefficient of X, since V=0. Each active one costs twelve by equal parity on the two slices. The allowance of 24 forces Y to vanish on the active set by the quadratic weight counts. Thus on the entire class Y is zero or 1+T. Its residual polar S is zero or Q.

## Three avoiding hyperplanes

On t=1 write D=A+UV, and form the [paired word](detline1088.md) E=D+T H. Here H is the mixed correction on that half plus U+V up to a constant, with polar S+R. The fourth part of E is

    f₄ = C + QR,

since P=0 and the exterior product Q times Q is zero. At T=λ=0 an E one costs fourteen by the inactive discrepancy. At T=λ=1 the active mixed coefficient at w=0 is E, and whole-cell parity is zero. Both w slices therefore contribute an error if E=1. This costs twelve. These positions are disjoint from the active λ zeros already charged.

Write Q=W+ab in exterior coordinates, with W the sum of two independent pairs disjoint from a,b. This splitting follows by rank additivity. The weight-32 word T+λ is a minimum rank-two quadratic, so it is a product of two affine bits with linear parts spanning a,b. The three hyperplanes with normals a,b,a+b avoiding its support lie in T=λ. Each index in the complement of the support belongs to exactly two.

We claim that at least two of these hyperplanes retain a nonzero fourth part. Otherwise take the two vanished normals as a,b. Complete the coordinates by the four-dimensional W block and the radical coordinate z. Write

    R = R₀ + aL + bM + kab

on these blocks, with R₀,L,M involving only the four W coordinates and z. The two vanishings imply

    Γ(W)+WR₀=0,    WL=WM=0.

Multiplication by W is injective on linear forms in these five coordinates, so L=M=0. The same injectivity on the W block shows R₀ has no z term. On four dimensions Γ(R₀+W)=Γ(R₀), so R₀ and R₀+W have the same rank. Indeed both are nonzero by WR₀=Γ(W) and their Pfaffians agree. Consequently R and R+W have equal rank, as do R+Q and R+W+Q. This contradicts their distinct types.

Each retained fourth part forces at least four ones on six bits. Thus E has at least four ones on T=λ, costing at least **48 against 24 available**. This excludes type 21 for either offset.
