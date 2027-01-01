# A coupled comparison for two-dimensional variation at weight 1088

This section assumes zero internal cubic, a two-dimensional range of matrix differences, and an F matrix attaining zero. The [six-variable nonsingular case](sixplane1088.md) leaves only rank four on the six residual bits. The [initial comparison](mv8.md) yields 139 profiles when J attains zero and 12 when it misses zero. We reduce these to F lists 022020 and 111120, the latter only when J misses zero.

## Coordinates and comparison

Let the class index be i=(x,y), with x the low bit, and write the internal bits as u,v,w. The matrix terms for F are w(yu+xv). Write A,M for the constant and the three linear labels in F, and B,L for those in J. When J reaches zero use the same class indexing with its own origin. Otherwise write its matrix as uv+w(yu+xv). Translating class coordinates by a constant on J preserves the common quadratic parts of corresponding labels. On four core coordinates and two further bits U,V we use

    Q=z₁z₂+z₃z₄,   T=1+Q+(x+c₁)U+(y+c₂)V.

Indeed the residual radical pairs nonsingularly with the class space. Use shifts in the core coordinates to clear their mixed terms and affine changes in U,V to absorb remaining terms involving the class bits. The weight fixes the constant. Denote class restrictions by subscripts. The quartic of A and B is the divided square of the full polar, so each class has fourth part C=z₁z₂z₃z₄. The cubic parts on classes i,j differ by Q times (i+j)·(U,V).

Write a,b,p for the three residual label polars and Pᵢ=xa+yb. On each nonzero F class its radical bit λ is xM₁+yM₂. With zero in the J image the corresponding formula uses L. **The slopes of these two bits differ by the projection on i of the two zero-class label differences.** This follows immediately from the affine difference of aligned labels. Constants can be relaxed independently. If J misses zero its four radical polars are p+Pᵢ.

Use [the original prices](mv8.md). With n the active count on F class zero the baseline is 7 times (56+n) plus 7 times 192 or 256 according as J attains or misses zero. We then include the following costs.

* 14 times the number of discrepancies between the nonzero-label indicator and T on F class zero, plus six times the active weight of 1+K there.
* On every nonzero F class, seven times the inactive weight of λ, five times the active weight of 1+λ and six times the active weight of λ+K, where K is a single affine target on the eight index bits.
* On J class zero when present, the greater of 112 and fourteen times the nonzero-label count. The first bound comes from the weight-four minimum for each fixed internal point.
* On each nonzero matrix of J, seven times the weight of the radical bit. When the bit vanishes add 56 if C plus the product of the two paired polars is nonzero in degree four. This is the cost of at least four constant errors. For an affine radical with slope zero we can therefore charge 56 in this situation, since constant one costs more.

## Two small refinements

For the F list 021111 the checker uses a=0 and b=z₁z₂. Suppose J reaches zero, L₁ vanishes at class zero and its radical vanishes at (1,0). On y=0 we have L₁=0. Thus L₁=yD for an affine D. Clear L₁ by translating w by D. On y=1 the radical bit is now quadratic L₂ and the paired discrepancy is the new B, still with fourth part the divided square of a rank-six form. If both radical weights on this half attain 16, the combined weight 32 makes the support a codimension-two flat. Each of the three avoiding hyperplanes gives at least four B errors by restricted polar rank at least four. Each error is counted twice, giving at least 84 extra units. To cover larger radical weights we cap the prices for these two classes at 140 apiece in this test. A departure costs at least 224 instead of 140, covering the 84. A constant one at (1,0) also covers the charge.

For 020202 the first two labels are affine on every class. If both vanish on J class zero and all J radical bits vanish, use the [two-bit shear](mv8.md) to clear both labels globally in J. Its total excess over baseline equals

    14 (wt B + wt(B₀+L₃,₀)) ≥ 14(46+4)=700.

Indeed w=1 pays the baselines on nonzero classes, and the w=0 slice contributes B. Use [the eight-variable bound](quartic8.md). When p=Q improve this to 728. If the second word has weight four it indicates an affine two-flat and its fourth part C forces it to depend on the core alone. Consequently B₀ weighs at least 24−4 and has no cubic involving U,V. On each other class one of the U,V differences of B has quadratic part Q. That difference weighs at least 24, forcing B to weigh at least twelve there. This gives wt B≥56. Otherwise the second weight is even and at least six, as required.

## The finite comparison

From this directory run

    python3 check_detplane_inputs.py > /tmp/detplane.rows
    g++ -O3 -march=native -std=c++17 check_detplane1088.cpp -o /tmp/detplane
    /tmp/detplane < /tmp/detplane.rows

The [input generator](check_detplane_inputs.py) retains the F list and the sorted list of all eight polar pairs for each offset and n. The [checker](check_detplane1088.cpp) tries both a and b among all 32768 alternating forms using the rank pairs for a,b,a+b in sorted order. A class basis change realizes any ordering. It groups them by symplectic transvections on the core and elementary shears adding linear forms to the radical coordinates. These preserve the residual polar and fix the coefficients on U,V in every class. An affine shift in the core depending on the class clears the resulting mixed terms. Then shift U,V by affine class functions to restore T. Adding a combination of u,v labels to the w label is realized by adding w to u or v. This is allowed in the offset case too, since the linear part of the matrix map is unchanged. The checker therefore takes p modulo a,b and uses only generators fixing both when further shortening the p list. The result is 205 tuples. No transitivity assumption on this group is necessary.

The zero-price tables minimize over the three affine corrections independently for M and L, retaining the first two slopes. The minimum sum for each xor of slope pairs is found by trying both tables. The unadjusted F zero price is never above 896, so the 1024 cutoff discards no valid choices. For each common affine K and each fixed xor, minimize the combined nonzero-matrix prices independently by trying both radical slopes with that xor in the selected projection, and both constants. With J missing zero we simply minimize its radical prices separately. The special 021111 check splits on L₁ at class zero. For 020202 distinguish any nonzero first or second label there (mode 8) or, when both vanish, use the three-bit mask of nonzero J radical functions. In mode zero the shear bound replaces the three 56 charges plus the J zero price if greater.

### Finishing 020202

All remaining comparisons in this F list have p=Q and both first labels zero on J class zero. The two slope differences vanish, and there is at most one nonzero J radical. The function `finish` uses 15 cases of mask and c. In the case of one nonzero radical at i it tries its entire affine word Z. On the other two classes j,k the first two J labels are multiples of the corresponding paired coordinate, with affine multipliers Dⱼ,Dₖ. The slope of their sum equals that of Z, by affinity of the label slopes and j+k=i. The constant discrepancies on j,k are B plus the multiplier times the third label.

* If the U,V projection of the slope of Z equals i, the restriction to Z=0 on i still contains the full four-coordinate core. Its constant discrepancy has fourth part C, so at least two errors add 28.
* Otherwise a difference in direction U or V of the sum of the two discrepancy words on j,k has quadratic part Q. Indeed their cubic difference is Q times a linear form with nonzero U,V projection. The two discrepancy weights sum to at least sixteen. To see this, weight four means a two-flat parallel to U,V and hence zero difference in either direction. The other word then has at least twelve ones from its difference of weight at least 24. Weight six is impossible. On a six-element support the six points sum to zero by degree, and their affine span has dimension four (any proper even dependence would leave a two-point dependence). Their matrix of affine coordinates has rank five and its Gram matrix has rank four, since the all-ones vector spans the row-space orthogonal complement and lies in that row space. But C gives Gram rank two by complementary coefficients. This adds 112 beyond the two four-point floors.

The three F radicals have these same slopes with arbitrary constants. If on two nonzero classes the radical and K both vanish, add 96 to the F charge. On the seven-flat consisting of these two classes let t distinguish them and write the polar S of T as Q+tH of rank six. Choose paired internal coordinates with one pair coefficient fixed at one on this flat. One paired label has top tD and the other has top Q+tD′, for linear D,D′. Their product at fourth order is StD. By the [paired coefficient argument](planeoff1088.md) the discrepancy word has top Γ(S)+SR for some two-form R. This is nonzero by the odd sum on the three pairs of symplectic pairs. Each of at least eight ones costs fourteen inactive or at least twelve active, in addition to the zero-frequency charge, because the two active parities agree. The final test tries every affine K. No 020202 case survives.

The output after the 15 tests has 62 lines. The leading columns are the mode, the J offset, the F list, the eight-polar list, a,b,p, the exceptional class c and the K category (0 for constant one, 1 for other class constants, 2 otherwise). Only the two F lists stated above remain.

The [zero-class completion](detplane_zero.md) excludes every case in which J attains zero. The [offset comparison](detplane_off.md) reduces the other branch to two polar tuples and three rows. The [frequency argument](detplane_tail.md) eliminates those rows. This completes two-dimensional variation at weight 1088.
