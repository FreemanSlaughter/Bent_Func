# Shared mixed coefficients at full variation, weight 1024

The [new comparison](check_detthree1024.cpp) refines the [five-bit sieve](bal3.md) using the [shared mixed coefficient argument](detplane1024.md). It leaves 74 ordered assignments in 21 symmetry classes. For rank four of the restricted index polar Q the residual label polars now span exactly a line.

| Rank of Q | Prior ordered | Refined ordered | Representatives by polar dimension 0,1,2,3 |
| --- | ---: | ---: | --- |
| 2 | 150 | 60 | 1, 8, 5, 3 |
| 4 | 78 | 14 | 0, 4, 0, 0 |

    g++ -std=c++17 -O3 -march=native check_detthree1024.cpp -o detthree
    ./detthree

The program reruns the earlier tests. It uses the same units of 1/504, class masks b+2c+4t, polar triples P,R,S and output format. In the new comparisons treat each b,c setting as one affine class at t=0 and one paired class at t=1. Both b and c now vary.

On the affine class let N,W be the two inactive labels, with polars X=P+cQ and Y=R+bQ. As before let U=U₀+zU₁ be the binary correction in the mixed uv coefficient of the integer Walsh difference. Write H for the residual polar of U₀ and L for the residual slope of U₁. On each U₁=i level the two mixed coefficients are

    G=(N+c)(W+b)+D+i,     D=U₀+iq.

Thus the active coefficient G has full weight p and the inactive coefficient D has weight d on the common zeros, computed by summing the two levels when necessary. With s common zeros, e wrong inactive constants there and the old class frequency numerator M, use the plane price

    126(32−s) + 252e + max(126p,108p+9(M−36e)) + 108(d−e)₊.

For the preliminary scalar floors replace 64 by 32 and use the corresponding five-bit minima. For a nonconstant slope the mismatch G+D=1 occurs on at least s minus the largest possible number of common zeros in a single four-space. The latter upper bound is 16 minus half the sum of the three minimum weights on that space, with the code representing those weights by half the five-bit weights. For QL nonzero use the old cubic floor as well.

For the actual small comparison, the routine table enumerates the two quadratic labels with affine corrections, and all affine corrections of the quadratic D at its required polar. One can interchange the labels while also swapping b,c. By translating the coordinates we need only try one slope for the first label modulo its polar image, since the other affine corrections are free. Keep both constants. On the common zeros D differs from G by i+bc. At each s retain only undominated pairs (p,d). For nonzero L, use the same restricted H on the two levels and all four b,c pairs, enumerating the two level tables independently. For L=0 use all eight affine functions i of b,c on t=0. On t=1 their values change by a common bit ε. In particular i cannot agree everywhere with bc.

The paired discrepancy xor δ has polar

    H+S+(1+c)R+(1+b)P+(b+c+i+ε)Q

for L=0. For nonzero L restrict the forms to the four-space and sum the two minima obtained by adding or omitting Q. Retain also the previous global seven-bit cubic test on δ and the earlier paired frequency estimates.

When L=0 apply the plane test on the corresponding coefficients of Z to the J classes. Use the same zero-class projection sum, the selected z on the other three affine classes, and the triangle estimate on the four paired classes, replacing the six-bit quartic floor by two for a nonzero five-bit top. The previous joint six-space extension estimate is retained as a separate lower bound. No extra J price is added to that joint estimate.

Finally, if Q has rank four and all three label polars vanish, take j≥71 in unscaled units. A nonzero affine label at the zero matrix already costs at least sixteen beyond the baseline 56. Otherwise that class still costs at least two by its quartic top. Extend the radical label λ of J by zero on the zero matrix. If λ vanishes, the [alternating-slope argument](mv8.md) gives 56+46/2. Otherwise its degree is at most three on the eight index bits, so it weighs at least 32 and costs at least eight. Each nonzero matrix class where λ vanishes costs one more, since the paired discrepancy retains the quartic top when its labels are affine. Thus if λ occurs on at most two classes the total is at least 56+2+8+5=71. If it occurs on k≥3 classes, each such class contributes at least four by the affine minimum and the total is at least 56+2+4k+(7−k).

These are necessary conditions only. In particular the 21 representatives are numerical profiles, with no assertion that functions realize them.
