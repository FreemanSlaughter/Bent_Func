# The biased case with wt(q+M)=576 and M independent of y at 544

Take the [varying-radical model](vary544.md) with parity T independent of z. Write q=T on the ten core bits and M=Δ_z F. We exclude wt(q+M)=576 when M is independent of y in the following coordinates. Use the split coordinates e,y of dimensions four and six with

    L=1+σ₁(e)+σ₂(e),   δ=[e=1111],   Q=⌈wt y/2⌉ mod 2,
    A=[wt y in {0,5,6}],   B=A+LQ+δ,   J=B+zL.

Indeed replace the last six input coordinates in the varying-radical model by y+parity(e)·111111. The assertion about B follows by checking the weights of e and y. The polar of q is the sum of those of L and Q. Since M+L is affine, q+M has polar that of Q. Weight 576 forces q+M independent of e. In this argument we restrict to M independent of y. By translating the X half in e, and then in y, we may arrange

    M=L+b,     q=Q+L+1+b,      b in {0,1}.

Use the common affine sign of the [translation argument](tenzero.md) to preserve J. The change to M under translation of X is just translation of M since the correcting sign is independent of z. Each nonsingular block can have its linear part adjusted arbitrarily. The weight fixes the constant term of q+M.

## Costs

As in [the switching argument](switch532.md), put

    σ=(−1)^z,   χ=(−1)^(1+b),   Z*=χ(2⌈wt y/2⌉−3−2σ(L−2δ)),
    V=(Z−Z*)/8,    H=V₀+V₁,    D=(X₁−X₀−4M)/8,
    K=F₀+M+D+L(q+M).

Reduce quotient words modulo two. Here Z*≡(−1)^q+4J modulo eight and equals (−1)^q on J=0, by the seven weights of y. It is a sum of half-characters with signs, since the four-bit word L−2δ has coefficients zero or ±1/4. Hence V is quartic or lower and H cubic or lower. The difference along z of X+Z modulo sixteen is

    4M + 4χ(L−2δ) + 8(D+H) ≡ 4b+8(δ+D+H).

Thus D+H+δ is quadratic or lower by divisibility at order four and higher in X+Z. In particular K=A+H plus a quadratic or lower word.

Write k=wt(F₀ on q=M=0), p=wt(K on q=M=1), d=wt(D on M=0), i=wt(DF₀ on q=M=0) and W=wt(V on J=0). For U=q(1−M)(−1)^F₀ and unnormalized ten-bit transforms put

    Δ=64 |supp U| − 4 Σ (|hat U|−16)₊ ≥ 0.

Exactly as in the switching proof, with no exceptional point of Z*, we require

    224(k+p)+192(d−i)+192W+Δ ≤ C,
    C=152 wt(q)+63232−112·544−16 wt(M)−96·576.

Here C is 21120 for b=0 and 12160 for b=1. In a label with L=0 the contribution to W is at least the weight of H outside A. This is at least half the weight of H on that label, since A+H has the same fourth part as A and weight at least eight by the [six-variable bound](../spectral/degree9.md).

If H has a nonzero pure y cubic, so does D. Their weight on each label is at least eight, giving W≥40 and d at least 80 or 48 according to b. Already 192(d+W)>C. Hence both have degree at most two in y. In every label both k and p are measured on Q=1, the former when M=0 and the latter when M=1. On that level each counted word is A plus a quadratic or lower word in y.

## The six-variable calculation

The [checker](check_label544.cpp) takes all 32768 y polars g and for each counts A+g plus each of the 128 affine words on Q=1. Here g also denotes the square-free homogeneous quadratic with that polar. The minimum μ for a given g is always at least three. If μ is three or five there is just one minimizing affine word. All other corrections cost at least nine or seven respectively. Adding Q to g leaves these statements unchanged since Q is constant on the counted level.

For b=1, p≥30 so k≤24. The six labels of M=0 have the same y polar for F₀+A. Necessarily μ=3, and at most one affine correction can deviate from the minimizer, with cost at most nine. Trying any exceptional label and all these corrections gives 4032 tests including repetitions. The minimum Δ is 5248, and 224·48+5248>12160.

## The ten labels for b=0

The y polars of H and D are affine functions of e differing by a constant. If nonconstant, each is nonzero on at least four labels of L=0, since every affine hyperplane meets these ten labels in four or six points by the nonsingular polar of L. Then d≥64, W≥32 by the quadratic minimum of sixteen. But

    192d+32k+224p+192W ≥ 192·64+32·30+224·18+192·32 > C.

Constant nonzero polar of D or H would give d≥160 or W≥80, also impossible using k+p≥48. Thus both polars vanish.

All sixteen counted words now share the y polar g after removing A and absorbing LQ on the counted level. Necessarily μ is three or five since k+p≤94. The slope λ(e) of the affine correction for F₀ on M=0 extends affinely in e by F₀=B plus a quadratic. If no label of M=0 attained the minimizing slope, the next-cost bound on ten labels and minimum bound on six would exceed 94.

Suppose λ has rank at least two. At most four of the ten labels hit the minimizing slope. Put h=6 or 2 for μ=3 or 5 respectively, the minimum penalty for a miss. If any of the ten D sections is nonzero it costs at least 32 in d. Writing k₀ for the k contribution there, we have

    224(k+p)+192(d−i) ≥ 224(15μ+5h+k₀)+192(32−k₀) > C

using k₀≥μ. Thus D vanishes on those ten labels. Its y slope has degree at most two in e since D+H+δ is quadratic or lower. Each component vanishing on L=0 is a multiple of L. Indeed these ten labels have weights one and two, so evaluating a quadratic there determines its linear and quadratic terms from its constant. The D slope is therefore constant on L=1. On those six labels the slope for K is λ plus a constant. At most three can attain the minimizing slope, since the six points form an affine circuit and a plane contains at most three of them. This gives k+p≥16μ+9h>94.

Consequently λ is constant or has rank one. The six L=1 labels form an affine circuit spanning four-space. All their permutations extend to affine permutations, and a nonconstant affine Boolean function takes its two values there two and four times. Up to these permutations we use the first coordinate or its complement to specify which labels deviate from the minimizing slope, and try all 63 nonzero slope differences. This preserves the absolute transform of U. The checker allows both constants independently on each M=0 label, subject to 224(k+6μ)≤C. All 115472 comparisons have 224(k+6μ)+Δ>C.
