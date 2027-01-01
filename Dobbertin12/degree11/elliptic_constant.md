# Weight 1280, zero internal cubic — constant matrices and nonzero odd matrices

Continue [the matrix argument](elliptic_variation.md) and [the two-dimensional check](elliptic_two.md). We exclude d=0 and show that in d=1 the odd matrix must attain zero.

## When the odd matrix never vanishes

Take d=0 or 1. Use the same zero, low, high costs and the same allowances b. The counts on the parallel classes of inactive indices are 6 or 2,4 respectively. The only surviving possibilities when the J matrix never vanishes are as follows. All J matrices are low.

| K | all F matrices | largest b |
|---|---|---|
| zero | low | 240 |
| zero | eight zero, eight low | 112 |
| nonzero | high | 208 |
| nonzero | eight low, eight high | 16 |

In the first row the matrices jointly use at most four coordinates. Indeed for d=1 the common direction generator is the sum of two low matrices. In rank four it determines their joint four-space for both maps, and in rank two each map adds at most one coordinate to its two-space. In the second row three coordinates suffice. As before no J coefficient outside this span is possible and any corresponding F coefficient would be affine, costing at least 448. The shifted costs are at least 4944,4048 respectively, exceeding 64+256√(10·2^s) for s=4,3 respectively.

In the last two rows some high F cell must attain K=C(B_F). A rank-six divided square has no linear divisor, since on any hyperplane the restricted rank is still at least four. Thus in that case each J cell would owe at least 48 extra. For decomposable K the same applies to each low J matrix outside its supporting four-space. Consequently all J matrices lie on those four coordinates (each repeats at least eight times), and so do all F matrices by the common direction. A nonzero projected J coefficient again costs at least 448 and an affine F projection at least 224. Thus s≤4, contradicting the shifted bound.

## Constant zero odd matrix

Now let d=0 with vanishing odd matrix. Write J=L(x)·w+C(x) and let n count the indices S on which L is nonzero. By [the index exclusion](elliptic_index.md), L is nonzero, hence n≥4. The dimension of its value span is at most n−1−dim aff(S), since each component has degree at most two and is orthogonal to the affine functions on S. In particular n=5 is impossible (a five-point set spans at least three dimensions, so only a scalar even weight would be possible). The span bounds at n=4,6,7,8 are 1,2,3,4.

Let the common F matrix have rank 2k. Write λ(x) for the linear vector of F projected modulo that matrix's support, and m for the count of nonzero λ on the inactive set. Its difference from the same projection of L is affine. Write u for the count of constant-one J cells off S. In particular J costs at least 448n+896u, and when K≠0 at least another 96(16−n−u).

For K=0 the allowance after the origin, the inactive F minima and active F costs is at most 2608,3824,2672 for k=0,1,2. For k=3 each active parity has weight at least sixteen from the rank-six divided square, so the allowance falls below 1792. For k=0 this leaves n=4 and m≤1 (each costs 448). The F vector modulo the span of L is affine and thus zero, since a nonzero affine vector is nonzero on at least two inactive points. Hence at most one internal coordinate is used, which violates the shifted bound.

For K≠0, k=0,1 give insufficient allowance even at n=4. For k≥2 one needs K=C(B_F), since otherwise all ten active cells would owe 112 each. Rank six would then force at least sixteen ones on R on every zero J cell. This is impossible since 16+6·392+4·448+12·192>5824. In rank four we have n=4 or 6. When n=6 the total minimum cost is 5680. A nonzero L projection outside the four-space would occur at least four times, and on each such cell R on the complementary hyperplane J=0 has the nonzero quartic top K, so adds at least 4·12. This is impossible. Thus λ is affine and vanishes, since each inactive nonzero value adds 112. Four coordinates cannot meet the shifted bound. For n=4 a constant-one J cell off S would add 800 to the cost 4976, forcing m=0. Then λ takes values in the projection of L as above, giving at most five internal coordinates, again impossible. For K=0 and k=2 the allowance 2672 likewise forces n=4,u=0.

## Rank two and matched active pairs

It remains to reduce k=1,K=0. Put s equal to the number of distinct λ on active indices. If j is the span bound for L given above then s≤2^(j+max(0,m−1)), by the inactive affine span bound applied to λ modulo the projection of L. For the positive multiplicities p₁,…,p_s of these values, the shifted upper bound is at most

    64+512 ∑ β(p_i),

with β as in [elliptic_index.md](elliptic_index.md). Indeed each label gives four frequencies of normalized magnitude 1/2 on its cells.

An index translation maps at least c=ceil(10(16−n−u)/16) active cells to zero J cells by averaging. Among those one can make at least max(0,min(floor(c/2),c−max p_i)) disjoint pairs of different labels, by pairing across label classes. On each such pair the rank of F is four including the extra cross term, and the translated P+R has nonzero divided square. Each pair therefore contributes at least sixteen to a+b in the notation of the index exclusion, or 192 extra in the shifted budget. The [check](check_elliptic_constant.py) compares these bounds with the shifted minimum 16+448n+224(6+m)+896u and the unshifted minimum adding 640 before the pair cost. Only n=4, m=4 or 5, s=10, u=0 survive.

## Averaging over the three hyperplane directions

In every remaining case k=1,2 the map L is constant nonzero on an affine plane S and zero elsewhere. Also u=0. Thus

    λ(x)=Ax+c+1_S(x)v.

Write D₀ for the inactive F support, h its size, a the weight of P off D₀ and b' the weight of R off all cells indexed by S. Put h₀=384−(64/2^k)(6−m). Then h≥h₀. As in the index exclusion the shifted minimum is at least 16+7(h+256)+12(a+b').

For each translation of Z there are three index hyperplanes disjoint from the translated S. On any such hyperplane Y the two parity sums of the index proof have quartic tops the divided squares of two quadratics differing by T. Their internal matrices are the fixed F matrix and their cross terms on its radical are given by λ restricted to Y, since J after translation vanishes and normalization affects only index terms. This restriction of λ is affine because Y is parallel to the direction of S. If it has rank r, the half-ranks are at least k+r, by completing the cross pairs. At r=0 or 1, when T is nonaffine on a fiber of λ in Y, at least one half-rank increases by one. Indeed the two reduced index quadratics on the kernel still differ by the restriction of T. At r=0 every three-dimensional direction has nonzero restricted polar.

For each of the six hyperplanes Y parallel to the plane direction take twice W(k+r), adding W(k+r+1)−W(k+r) when the preceding improvement applies. Here W=(0,0,64,128,184,232) as before. Let E be the sum of these six bounds divided by eight. Then

    (3/4−b'/1024)(a+h/2)+b' ≥ E.                              (1)

Indeed after translation each point off the translated plane of cells is counted twice, and each of the six hyperplanes occurs half the time. The average half-sum is given by (1) as in the index proof. Replace h by h₀ and a by a+(h−h₀)/2, preserving (1) and weakening the budgets.

For k=1, the affine map modulo v has rank at least three since ten different labels occur. If this rank is four then r=3 on all six hyperplanes. In rank three, if its kernel line does not lie in the direction of S, four hyperplanes have r=3 and the other two at least two. If the line lies in that direction, the indicator is invariant along it. There is an active pair in this direction, and their different labels force A to be nonzero on it, again giving r=3 on all six hyperplanes. Thus E≥248. But h₀ is 320 or 352 and a+b'≤(5184−16−7(h₀+256))/12, making (1) impossible.

For k=2 the verifier tests all affine A,c into three bits and v=0 or a fixed nonzero vector. Only one S per inactive intersection size 0,1,2,3 is needed. Indeed every permutation of the six inactive points extends to an affine automorphism because they form an affine circuit. Planes with three inactive points are determined by those three. With two inactive points the remaining active pair has the same difference, and the stabilizer of the inactive pair permutes the three possibilities transitively by permuting the partitions of the other four inactive points into pairs. There are 20,45,60,15 planes with 3,2,1,0 inactive points respectively. For one inactive point the three active points correspond to three triples of the six inactive labels modulo complementation. Represent each triple by the one containing the specified point. Their remaining pairs on the other five labels form a triangle, by the zero sum. For zero inactive points represent all four triples by those containing a fixed inactive point. The four pairs on the other five labels form a four-cycle. This proves transitivity in all cases.

As above the shifted upper bound is at most 64+1024∑β(p_i), with β(4) reduced from two to 3/2 when the four active indices do not sum to zero (their characters are independent up to an overall sign). Also use 5824 from the unshifted budget. When K=0 require a≥80 from the ten active cells, and otherwise b'≥96 from the twelve zero J cells. At fixed a+b' the left side of (1) is convex in b', so it suffices to use both endpoints at the largest permitted integer sum. The verifier excludes all cases.
