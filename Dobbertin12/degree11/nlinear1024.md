# Weight 1024 with a nonconstant affine second free label

In the [small-span problem](lowzu8.md) suppose N is nonconstant affine, M has positive rank and H is affine. This last condition is automatic up to a shear of u by z in polar span one. Then this case is impossible.

Write T=q+z, K=q+M, E=A+qH and

    F = A + uM + vN + zH + zu,     J = B + uG + vL + zR.

The corresponding polar parts agree. Use [the 6256 ceiling](zu8.md) with multipliers 56 on j,h and 12 on parity points, raised to 14 on active groups with no frequency estimate. The inactive nonzero label count on the eight-bit index is at least 128, so h≥32. Thus j<80, forcing L=R=0. Indeed any nonzero affine label already costs at least 80. For a nonconstant label its ones contribute 64. Its zero half contributes another 16 by a remaining nonzero label of weight at least 32 there, or by two rank-six sections of B if all vanish.

## The hyperplane estimate

Let i,k be the half-ranks of M,K restricted to the seven-dimensional direction of N=0. Then i,k≤3 and i+k≥3. Use j≥j₀ where j₀=60 if i=3 and 56 otherwise. These bounds follow from the [single-label estimate](const960.md) and, in full polar rank four of G, from the [fixed-cubic table](quartic8.md). Indeed twice j is the sum of the weights of B and B+G, which are distinct with sum at least 112.

Put s=|{K=N=0}| and e=wt(E there). The [signed test](constbal8.md) restricted to this group gives

    56j + 14(256−s) + 28e + (18s−128b−36e)₊,

where b is the sum of the normalized Fourier absolute sums of the group indicator signed by H and H+q. Extending a function on N=0 by zero preserves this norm. On the hyperplane expand the indicator of K=0 into two signs. Since H is affine and q restricts with half-rank three,

    b ≤ b₀=(1+2^k+8+2^i)/2,     s ≤ s₀=64+64/2^k.

Take 7/9 of the positive-part bound to absorb e. The price is decreasing weakly with s, giving

    56j + 14(256−s₀) + (7/9)(18s₀−128b₀)₊.

## Parities

On N=1 each of the two fixed u settings has at least eight active v-difference errors by the [hyperplane argument](gram8.md). The fourth part before restriction has the form C+qQ and has no linear factor. This gives 224 units since the frequency estimate was confined to N=0.

A second test uses the active uv coefficient

    W = (1+K)N + U₀ + (1+q)D

with U₀ quadratic or lower and D affine. Write m(k)=64−64/2^k. We will use the following alternatives.

* When D is constant the two N sections of W have quadratic parts differing by the restricted K. They therefore have total weight at least m(k). This follows from rank subadditivity and the quadratic weight formula. Use the better of 12m(k) and 224.
* When D and N have independent slopes, restrict to the four parallel sections at fixed N,D. At each fixed N the difference of the two quadratic parts across D has rank at least four since q lost only two coordinates. Each pair thus weighs at least 24. The price is at least 576.
* When the slopes agree, the difference of quadratic parts across N is the restricted M, giving at least m(i) active occurrences. Write Y₀,Y₁ for the corresponding uv coefficients of Z divided by eight at z=0,1. Their sum has slope that of D by fourth-order divisibility for X+Z. Hence their combined weight on G=0 is at least m(i) if i>0. In fact it is at least the weight of 1+G on one of the two N sections. If i=0 this last weight is at least 64, since G cannot equal one on an entire half. Otherwise the other half would be nonconstant affine by positive rank, forcing j≥96.

   On G=0, every Yᵣ one off B charges a parity point. Replacing B by B+Yᵣ preserves the j₀ bound by the same scalar argument, so the two Y words together charge at least half their combined weight on G=0 plus j₀−j. The possible loss 12(j−j₀) is absorbed by 56(j−j₀). If i>0 the total additional price above the j₀ base is at least 18m(i)≥576. If i=0 combine the Y price 12·32 with the first 224-unit test to give at least 608.

Thus one may take the extra prices 224,384,576,576 respectively at k=0,1,2,3. Substituting in the hyperplane estimate with j=j₀ gives the following totals rounded down.

| i versus k | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| 0 | — | — | — | 6400 |
| 1 | — | — | 6549 | 6350 |
| 2 | — | 6357 | 6449 | 6288 |
| 3 | 6272 | 6382 | 6474 | 6512 |

Every total exceeds 6256. Together with [the case of affine M](lowzu8.md), this excludes nonconstant affine N throughout polar span one.
