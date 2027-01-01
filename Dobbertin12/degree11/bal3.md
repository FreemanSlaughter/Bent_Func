# Weight 1024, variation dimension three

The [initial comparison](balvar8.md) has 7049 ordered assignments of the seven half-rank pairs for d=3. The [refinement](check_bal3.cpp) leaves **228 ordered assignments in 54 symmetry classes**. In particular, when the five residual variables carry rank four, the three residual label polars cannot be independent. Survival in this test does not imply realizability.

| Residual rank | Incoming | Local and joint tests | All relabelings | Representatives by polar dimension 0,1,2,3 |
| --- | ---: | ---: | ---: | --- |
| 2 | 3666 | 150 | 150 | 1, 10, 16, 9 |
| 4 | 3383 | 93 | 78 | 1, 8, 9, 0 |

    g++ -O3 -std=c++17 check_bal3.cpp -o bal3
    ./bal3

Standard output gives r (half the residual rank), polar dimension and seven pairs. The diagnostics give counts by dimension before the refinement, after its numerical tests, after requiring all relabelings to survive and after selecting representatives.

## Five-bit classes

Use the notation and 1/504 units of [the plane refinement](uvrefine.md). All eight classes b+2c+4t occur for each matrix map, possibly at different offsets. Write Q for the restricted polar of q, C for its divided square and P,R,S for the polars of the v,u,z labels. Write Z for the list of their sums by mask. For five-bit polar L with half-rank i put m(L)=16−16/2ⁱ. The quartic weight floor w(D) is two for nonzero D and zero otherwise.

Enumerate ordered P,R pairs up to invertible substitutions preserving Q. The program uses transvections in direction d with linear form Q(d,−) when nonzero, and coordinate shears in radical directions. It checks preservation of Q. Traversing these orbits gives 155 and 334 representatives respectively. Any subgroup suffices. For each pair try all 1024 choices for S. The four-form product is stored as a five-bit vector by complementary coordinates. At the end require survival under the six basis changes on u,v and the four translations of u,v by multiples of z. These preserve T and the full matrix image. On residual polars they change the basis of P,R and add any combination of them to S. Any extra linear label terms from these substitutions are affine on a class.

For J retain the old bound. Alternatively on class zero charge the larger of 504w(C) and 63 times the sum of the seven minimum scalar weights. On each nonzero class a the baseline is 8·504 plus 126m(L) where L=Z[a]. The paired discrepancy top D is C+PR for t=1, C+RS for t=0,b=1 and C+PS otherwise, as in [the plane calculation](uvsix.md). When L=0 add 252w(D). At rank two add 252 if the contraction of L with the complementary vector D is nonzero. Indeed a minimum radical label has support a three-flat. Some linear combination of its two defining equations pairs nontrivially with D. The avoiding hyperplane then has an odd number of discrepancy errors. A nonminimal radical label costs at least 16 in weight, enough in either case.

## A joint test across J and F

On t=0 use all eight variables consisting of the seven x directions and z. The three free label projections, indexed by a=1,2,3 in v,u order, are quadratic. Let e,f be their half-ranks before and after adding T. Eliminate z with its nonzero partner. The remaining six-space contains the five residual directions plus the class direction a, since that direction kills the coefficient of z in projection a. Thus e is i+1 or i+2 for i the half-rank of Z[a], and f is k+1 or k+2 for k the half-rank of Z[a]+Q. Also e+f≥4 since q has rank at least four on the six-space.

If e=i+2 the slope change from class zero to class a lies outside the image of Z[a], by the alternating matrix rank increase. This change agrees for J and F since the label polars on x agree. Thus for J at least one of the two projections is balanced. Add 63(16−m(Z[a])) to the J bound using the projection sum on class zero. This is valid also if the balanced word occurs on class a, where its extra cost at rate 126 covers both the increment and any discrepancy charge just imposed. The three increments are additive since the zero-class estimate sums projections and the three nonzero classes are distinct.

For each projection enumerate inactive and active weights

    p=64−u−v,   t'=64−u+v,   u in {0,±64/2ᵉ},   v in {0,±64/2ᶠ}.

These follow from the two quadratic biases since T is balanced. Require triangle and perimeter inequalities in each triple. The inactive nonzero-label count p₀ is half the sum of the p's. The active zero-label count s is 128 minus half the sum of the t' values. Therefore the affine half costs at least 126p₀+9H(s) plus 108 per active parity point, using H from [the initial comparison](balvar8.md) and rounding H down. Take the better of this and the earlier affine estimate for each extension before minimizing jointly with J.

## Additional class bounds for F

For a=b+2c put X=P+cQ and Y=R+bQ. The t=0 mixed coefficient has floor vₐ=w(XY), while each paired discrepancy on t=1 has floor pₐ=w(C+QS+XY). Repeat the [plane class estimates](uvrefine.md) with class size 32, replacing 64 by 32 in the weight enumeration and 128 by 64 in the zero-frequency correction 2n. A common-zero count of 32 forces at least w(C+QS) constant errors. Keep the old affine bound separately. For the paired half take the baseline 16·504 plus the larger of

    126 Σ max(2pₐ, lower bound on wt δₐ),
    108 Σ pₐ + 7(7·128 − 128 Σ 2^Iᵢ),

with the last sum over masks 4 through 7. Here δ is the xor of the two discrepancies. The second estimate is the original paired frequency test. Its use together with the affine estimates is justified by their disjoint test sets and the squared-norm bound in the initial comparison.

Write U=U₀+zU₁ as in the plane refinement, and L for the residual linear part of U₁. If QL is nonzero, δ has nonzero cubic top on every class, forcing at least four ones per class. Raise vₐ to at least four in each scalar weight choice with a constant label or constant sum, or with both labels affine.

For L=0 try all residual polars H of U₀ modulo Q. For each class bound wt δₐ by the smaller quadratic minimum for

    H+S+(1+c)R+(1+b)P   up to adding Q.

Use the four-weight bound for the affine half from the plane refinement, replacing 64 by 32. Retain vₐ and charge 108 per additional point. At rank two there is another possibility, namely nonzero L with QL=0. Such L is one of the three nonzero forms in the image of Q. Restrict to each level of L. There Q restricts to zero and the substituted U has polar H restricted to this hyperplane. Repeat both estimates with all polars restricted, summing over both levels. The five-bit minimum for a restricted polar is exactly twice its four-bit minimum.

Finally, on the entire seven-space t=1 the formula for δ in [the plane calculation](uvsix.md) has cubic terms from bMᵥ+cMᵤ and q times an affine form with residual slope L. At L=0 the terms containing b or c and two residual variables cannot both cancel unless P,R each belong to {0,Q}. At nonzero L with QL=0, restriction of the two residual arguments to ker L gives the same test on the restricted forms. When cancellation fails, wt δ≥16 on the seven-space. This also bounds the sum of the paired discrepancy weights.
