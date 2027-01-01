# Refining the 313 plane profiles with varying uv

Use the [initial plane comparison](uvsix.md), at residual rank four. The [new check](check_uvrefine.cpp) repeats its orbit calculation and reuses the 1/504 scale, labels P,R,S in v,u,z order and two matrix offsets. These rows are necessary numerical conditions only.

## Improvements for J

On a nonzero matrix class take the radical label λ of polar l and paired discrepancy of quartic top D as in the previous comparison. At nonzero l, charge the lesser of using the next allowed weight for λ and using minimum weight with the following numbers of discrepancy errors on λ=0.

* At rank two the support of λ is a four-flat. If lD is the volume, each of the three parallel four-flats outside the support gives odd weight. Otherwise count the nonzero d in the two-dimensional image of l with dD nonzero. Each gives at least two errors on the avoiding hyperplane since D restricts nontrivially. Each point is counted at most twice. Round the resulting count up to even by lD=0.
* At rank four contract D with a basis for the two-dimensional radical of l to obtain a two-form V on the four-bit quotient. The sum modulo two on every fiber of that quotient has degree at most two with polar V. If V is neither zero nor l, the number of odd fibers outside λ is at least (m(V)+m(V+l)−24)/8, where m denotes minimum six-bit weight. Indeed twice the number equals the sum of the two quotient weights minus six. Also retain the parity bound from lD. At rank six keep that bound alone.

If the J offset is zero, J is affine in v,z, with nine-bit variable x,u and coefficients coupled to u through two independent class bits. The [rank-two split](balplane.md) applies to J on renaming the internal coordinates. Its argument uses only the nonsingular polar on the eight x bits and the rank-four restriction on the common class direction. The three global half-ranks are at least one plus the respective residual half-ranks of P,S,P+S, by eliminating u and its partner. Sum their minimum nine-bit weights and divide by eight.

We can always take j≥71 in this zero-offset case. If there is no rank-two global projection take 72 by the preceding sum. If all three have rank two use the [three rank-two bound](balzero9.md), also 72. Otherwise either every rank-two projection is nonminimum, giving at least (256+128+192)/8=72, or the rank-two split applies. There the z=0 price is at least 28 since t≥1 (t=0 in the split table would force three rank-two projections). The remaining prices are 32 and at least 11, or at least 32+10 with the first price at least 32 at r=0. If two residual half-ranks are at least two while a third is zero, we may take 73. In a minimum rank-two split the other projection retains half-rank at least two after fixing the class direction and its partner since the residual six-space is contained in this seven-space. Thus the three prices are at least 29,32,12. The nonminimum case gives even more.

## Improved frequency estimates for F

At t=0 fix b, put a=b+2c, and use the two inactive labels of polars X=P+cQ and Y=R+bQ. Enumerate all possible six-bit quadratic weights of these labels and their sum, satisfying triangle and perimeter inequalities. Thus s, the number of common zeros, is 64 minus half their sum. For the e constant errors on these zeros, if s=64 use the quartic floor for C₃+QS. Take

    126(64−s) + 252e + max(126v,108v+9(M−36e)),

where v is the active parity count floor from the uv coefficient. Here M is the better of the full and restricted [class estimates](balvar8.md) before absorbing e, on the frequency (b,c). For nonzero a take M=18s−128 min(B,B'). For zero a take M=max(16s−128B₀,18s−128·2^I₄−128). The code keeps the direct floor and the average using weight 7/9 for the second term in the maximum, giving 112v+7M above 126(64−s).

On t=1 we improve the paired mean-frequency estimate when c=1. The test uses the sign of λ from the [paired comparison](pairvar8.md). At the two b settings these exponents have polars S+cR and S+cR+P. For the second z frequency add Q to each. If their half-ranks are i,k, the six-bit spectral supports have sizes x=4ⁱ and y=4ᵏ. Each contribution to the eight-bit transform divided by two has magnitude a=32/2ⁱ or b'=32/2ᵏ. At common frequencies the two extra bits give two copies each of the absolute sum and absolute difference. Take g(t)=t in the first z frequency and (t−8)₊ in the second for correlation loss. Thus the upper estimate is the maximum over the endpoints of max(0,x+y−64)≤o≤min(x,y) of

    4[(x−o)g(a)+(y−o)g(b')] + 2o[g(a+b')+g(|a−b'|)].

Add the two maxima to get β. Using the same 7/9 averaging as above on the [paired estimate](uvline.md) gives the extra price 112c₁+7(1152−β) over the paired baseline 16·504, where c₁ sums the two floors on paired discrepancy weights. Use this version only together with the class estimates just described, since when c=1 they use nonzero free frequencies. Keep the old combined estimate separately.

## A common quadratic across the four classes

Use U=(X_uv+4t)/8 modulo two from the earlier comparison, writing this quadratic as U₀+zU₁. Here X_uv refers to the integer Walsh difference. Let δ_b denote the xor of the two discrepancies on each t=1 class. If U₁ has nonzero residual slope, δ_b has nonzero cubic top Q times that slope, hence at least eight ones. The affine-class mixed coefficient is the active label product plus U evaluated at z=1+q. Thus if either inactive label or their sum is constant, or both are affine, its cubic top is also nonzero. In those class-weight choices increase v to at least eight.

Otherwise, let H be the residual polar of U₀. On each class the substituted U has polar H or H+Q. Try all 16384 pairs modulo Q. The polar of δ_b is

    H+S+(1+c)R+(1+b)P   up to adding Q,

by the [discrepancy sum formula](uvsix.md). Use the lesser of its two quadratic minima. On t=0 take I=H or H+Q, using the better allowance for each b. The mixed count is at least

    [m(I)+m(I+X)+m(I+Y)+m(I+X+Y)−64]/2,

by the [four-weight identity](npos1024.md) for a quadratic plus a product. Keep the original quartic floor as well.

On t=1 the two discrepancy weights on each class sum to at least the larger of twice its quartic floor and the lower bound for wt δ_b. This gives a direct price of 126 per point above the paired baseline, as an alternative to the frequency price. On t=0 any increase over the original parity floor can be charged at 108 per point. The check stops the H search once any choice leaves the row viable. Its printed prices are therefore witnesses to survival at this stage.

## Result

The 313 incoming profiles reduce to **150**. In J,F offset order 23 have 00, 125 have 02, and two have 22. Offset 20 is excluded. To reproduce the list run

    g++ -O3 -std=c++17 check_uvrefine.cpp -o uvrefine
    ./uvrefine
