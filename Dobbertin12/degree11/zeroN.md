# Nonconstant affine N in polar span zero

In the [hyperplane setting](nlinear1024.md) take M,N,H affine with N nonconstant. We show this is impossible. Write T=q+z, K=q+M, E=A+qH, and

    F=A+uM+vN+zH+zu.

The rank of K on either N hyperplane is six. Thus s=|{K=N=0}| is 56, 64 or 72, and t=|{K=1,N=0}|=128−s. Let e count the ones of E in the first group. A nonzero affine label of J costs j≥80 by the [affine-label argument](nlinear1024.md), too much with the inactive price 14(256−s). Hence J=B with j=wt B≥46.

## Frequency prices on N=0

The [signed estimate](constbal8.md) on the s group gives

    56j + 14(256−s) + 28e + (18s−128·9−36e)₊.

Indeed both signing exponents H and H+q are affine there up to the relation q=M, and the Fourier absolute sum of the indicator is at most (1+8)/2 by restriction to N=0. The last two terms together are at least (7/9)(18s−128·9)₊.

On the t group use the actual active sign with exponent P=E+H. The active label is zero and q=1+M there. Thus the two z frequencies use the same multiset of magnitudes of the unnormalized transform of the signed indicator. With x a uniformly sampled magnitude, the [zero-label comparison](manybal8.md) gives the additional price

    18t − 128 E[x+(x−16)₊].

Here the subtraction of sixteen before taking the positive part accounts for the eight units of correlation loss per used index frequency at z frequency one. This estimate is disjoint from the nonzero active label used on the s group.

All magnitudes are multiples of four and exactly half are four modulo eight. In fact put D₀=(1+N)K. With a linear frequency ℓ the raw signed coefficient is t−2wt(D₀(P+ℓ)). This weight is even by degree seven. Modulo four its variation from ℓ=0 equals −2wt(D₀Pℓ), since wt(D₀ℓ) is divisible by four. The latter divisibility follows by restricting K to the affine flat N=0, ℓ=1. It is either empty or of dimension at least six, so the quadratic weight formula applies. The parity of wt(D₀Pℓ) is a nonzero linear function of ℓ, since the seventh part of D₀P is NqC, with C=Γ(q) and N here denoting its linear part. In paired coordinates qC is the sum of the four products of three complete pairs and has no linear factor. This proves the assertion.

Since the second moment is t and

    16(x+(x−16)₊) ≤ x²+64−16[x≡4 mod 8],

the additional price is at least 10t−448. This leaves the following allowances below 6256 at j=46, before parity charges.

| s | t | Total so far | Allowance |
|---:|---:|---:|---:|
| 56 | 72 | 5648 | 608 |
| 64 | 64 | 5456 | 800 |
| 72 | 56 | 5376 | 880 |

For s=64 one may further charge 28e. Here e≥2, because (1+N)(1+K)E again has seventh part NqC.

## Pair coefficients

No frequency estimate was used on N=1. Thus each active parity occurrence there costs fourteen. As in the [hyperplane argument](nlinear1024.md) the v difference on that half has at least eight occurrences at each fixed u, for a price of at least 224. The active uv coefficient is

    W=(1+K)N+U₀+(1+q)D

for U₀ quadratic or lower and D affine. Write Y₀,Y₁ for the uv coefficients of Z divided by eight modulo two on the two z settings. They are quadratic or lower with common polar that of U₀. Their sum has linear part that of D by fourth-order divisibility of X+Z.

If either Y word is nonzero their combined weight is at least 128. Indeed if their polar is nonzero each weighs at least 64, and otherwise a nonzero affine word suffices. Since B+Yᵢ retains fourth part C, the two Y words together have at least 64+46−j occurrences off B. This gives at least 768 units at j=46, with any loss 12(j−46) absorbed by the excess 56(j−46). Together with 224 this exceeds all three allowances.

Thus U₀ is affine and D is constant. At D=1, W on N=0 has rank six, costing at least 12·56, in addition to 224 on N=1. Their sum 896 is too large. At D=0, W on N=1 has rank six, costing at least 14·56=784. This exceeds the first two allowances after charging 28e at s=64. For s=72 the affine U₀ must vanish on N=0 since a nonzero restriction would cost at least 12·64 there. Hence U₀ is constant on N=1. On that half K is balanced, because K on N=0 is unbalanced and the two restrictions differ by a form nonconstant on the common one-dimensional radical by nonsingularity. Therefore W weighs 64 there and costs 896. This excludes the last case.
