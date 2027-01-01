# Two-dimensional variation at 1088 with J missing zero

Use the [first comparison](detplane1088.md), the [seven-flat paired estimate](detplane_zero.md) and the same class numbering 0,1,2,3. Put P=z₁z₂ and R=z₃z₄, so Q=P+R. In this section the J matrix term is uv+w(yu+xv). Its radical bit and constant discrepancy are

    λ_J=L₃+xL₁+yL₂+xy,       D=B+L₁L₂.

Indeed (u+xw)(v+yw) differs from the matrix term by xyw. A discrepancy on the zeros of the radical bit costs fourteen units. The sum over all classes of the residual slopes of λ_J agrees with the sum over the three nonzero F classes of the corresponding slopes. In both cases this is the sum of the mixed slopes on y in the first label and x in the second label.

**Remaining possibilities.** The exceptional 40-point active class must be class zero. K is identically one. There are at most two polar tuples (a,b,p), either (0,Q,P) or (P,R,0). The J radicals attain the minimum weight of every prescribed polar and the F radical on class 3 equals T. This is a necessary condition.

## Finite check

Run the [offset checker](check_detplane_off.cpp) on the saved first comparison output.

    g++ -O3 -march=native -std=c++17 check_detplane_off.cpp -o /tmp/doff
    /tmp/doff < /tmp/detplane.first

The checker groups the incoming lines by tuple and c and rechecks all eight class-constant K. The F zero table retains the slope of M₁ (after removing the fixed core quadratic), the U,V part of the slope of M₂, and whether M equals (0,T,0) there. A radical slope below means the U,V part. For the three F radical bits retain the full first slope and the two other radical slopes. Require the slope sum identity on U,V, minimizing the four J prices independently at fixed radical slopes. Separate equality with T on F classes 2,3.

For a=0 write I for the mixed slope of x in M₁, equally in L₁. It is the sum of the first F slope and the M₁ slope on class zero. The [seven-flat bound](detplane_zero.md) replaces the two F prices on classes 2,3 by 112 if stronger, unless

    U C = Q I p

in exterior degree five on the residual space. Indeed multiplication of the common paired top by S=Q+xU gives x times the sum of the displayed forms. For p=P the condition requires radical slope U in I. For p=z₁U it requires a z₂ coefficient one and a V coefficient zero in I. It cannot hold for any other p in this list.

For a=p=0 both J radicals on 0,1 vanish. A nonzero affine radical costs at least 224 instead of 56. For K=1 the preceding paired bound saves another 112 over the original comparison with independent F radicals on classes 2,3, where both prices could be zero. The original allowance is at most 240. For the other K the original allowance is at most 56. If I does not project to U, add 112 more on J. In fact D on classes 0,1 has fourth part C and the cubic difference is Q times U+I. The derivative argument in [the affine case](detplane1088.md#finishing-020202) gives combined weight at least sixteen instead of eight.

## Final tests

The checker uses the following implications before printing the remaining rows.

### The tuple (P,R,0)

The J radical on class zero is zero and those on 1,2 are minimum words of polars P,R. Indeed the allowance is at most 64, smaller than every departure. On class zero D has degree at most three, so its eight-point minimum forces it to vanish. The radical slope of the x term in L₁ must be U. Otherwise the cubic part of D on class 1 contains a term R times a nonzero linear form on U,V. This follows by taking the difference with class zero. On each of the three settings of z₁,z₂ avoiding the first minimum support this gives at least two D errors by degree three on four bits. The same argument on class 2 requires radical slope V in the y term of L₂. These two tests leave only c=0. The last J radical then has zero radical slope and weight 24 since the opposite bias costs 112 more.

### The tuples with a=0

Only p=0,P,z₁U reach these tests. Both F radicals on classes 2,3 equal T. If p=z₁U or c is nonzero the allowance is at most eight. If c=0 and p=0 it is at most 24. At c=0 and p=P it is at most 80. All cases here have K=1 and all J radicals attain their minima. For p=0 or P their radical slopes vanish, so any bias reversal or nonzero constant exceeds the allowance. For p=z₁U a minimum with each listed radical slope is available because the polar images of z₁U and Q+z₁U both project onto the U coordinate. Equivalently this follows directly by checking the costs in g.

If p=z₁U the F paired discrepancy on class 2 must vanish by the small allowance. Its fourth part on the class is C+QH with H the polar of the uw transfer plus p. On J class zero let Y be the transferred parity at v=0 as in [the parity transfer](detplane_zero.md). The coefficient at v=L₁ equals Y plus a constant multiple of L₁. Off λ_J the uw slice at this setting is constant D. Thus this quadratic has at most one one outside the minimum radical support. Its polar must be zero or p. Otherwise both it and its sum with the radical word have weight at least sixteen, forcing at least eight ones outside. Since L₁ is affine on the class the polar of Y is zero or p. Neither gives QH=C.

For nonzero c and p=0 the F label on zero is exactly (0,T,0). The two J discrepancies on 0,1 have weight four, as any extra error exceeds the allowance. In particular D on class zero depends only on the core. Thus the cubic coefficients involving U,V in B on that class are multiples of Q from the product of L₁,L₂. The same holds in A on F class zero, since the two constants have equal cubic parts after allowing for a class translation. Substituting T=0 solves for one radical coordinate by 1+Q plus a possible linear term in the other. The fourth part C survives because Q squared as a Boolean word is Q. This gives an inactive error where all F labels vanish, impossible.

For nonzero c and p=P there can be no J discrepancy off any radical support. In each class record the two quadratic parts on the core multiplying U and V in D. On classes 0,1 these form a vector of multiples of P, and on 2,3 a vector of multiples of R. Indeed D is supported on the corresponding codimension-two flat, so factors as its indicator times a word of degree at most two. Write E for the radical slope of the mixed y term of L₁. From class 0 to 2 the vector changes by (V+E)Q, using U,V also for basis vectors. Therefore modulo the span of Q it is (V+E)P on both classes, and the same is true for A on class 2 because multiplying L₁ by L₂ only contributes multiples of Q.

The paired F discrepancy on class 2 must vanish. Write it A+M₁M₃+TH. Its fourth part requires the residual polar H₂ of H to satisfy QH₂=C. Thus H₂ has no terms involving U,V, since multiplying a core linear form by Q is injective into core cubics. Also H₂ is nonzero modulo Q. The first label on F class zero has zero radical slope in the surviving tests. Comparing the two quadratic parts multiplying U,V in the vanishing discrepancy now gives modulo Q

    V P = (c+V) H₂.

For c=V or U+V, the only nonzero c reaching this comparison, that is impossible.

For c=0 and p=0 the F zero label is (0,T,0). Use the internal frequency of v on all forty active points there and the 64 active points in classes 2,3. Its sign magnitudes are respectively one and one half since on those classes the radical is T. With the [weighted frequency argument](mv8.md) this gives at least 18·56−128√56 extra, where 56=40+64/4. Indeed multiply the cell estimate by the magnitude and sum with the actual signs for the transform estimate. For this test discount the paired bound 112 to 96 by using six per parity point instead of seven. The gain exceeds 24 even after that discount.

The output columns are a,p,c,K, a string of 14 digits, total price and allowance. The digits record the two zero-class radical slopes, nonzero first residual slope flag, exact zero-label flag, radical slope of I, three F radical slopes, equality mask on 2,3, four J radical slopes and the possible cancellation flag. The two rows for (0,Q,P) leave 80 or 24 units according as the first zero-class slope vanishes or not. The row for (P,R,0) leaves 64.

The [frequency argument](detplane_tail.md) excludes all three rows.
