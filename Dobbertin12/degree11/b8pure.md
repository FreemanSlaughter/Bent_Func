# Weight 256 of T+M with a cubic on the eight x bits

Use [the biased rank-eight notation and both budgets](bias8half.md). We exclude every W with a nonzero x-only cubic part. Recall R=Q=y₁y₂, M=L+s(y), T=M+Q and K+W is quadratic or lower. The first three y labels have Q=0 and the last has Q=1. Write s on these four labels as (p,s₀,s₀,p) after ordering the first three. The budgets divided by 32 have the following right sides.

| Case | p | s₀ | n | wt M | First | Second |
|---|---|---|---|---|---|---|
|0|0|0|496|480|1364|1904|
|1|1|1|528|544|1484|1984|
|2|1|0|496|512|1348|1848|
|3|0|1|528|512|1500|2040|

On each of the first three labels let c be the weight of K, k the number of A ones on M=0, t the number of K ones there and a their overlap. The contribution to E is

    e=7(k+c−t)+6(t−a)=6c+k+(c−t)+6(k−a).

The last label contributes six times the weight of D on M=0, at least 60. Hence E≥6C+90 for C the sum of the three c values. All four K sections have the same nonzero cubic part on x.

Since W≠0, wt V is 128 or at least 192. At 128, O≥44 by [the seven-flat result](j8balanced.md), so C<192. In the second case C≤133 by the second budget. In both cases at least one of the three K sections must be a five-flat indicator. Indeed in the second case three nonminimum cubic sections cost at least 3·48 by the cubic weight gap. In the first case V indicates a seven-flat, the z projection is injective, and W indicates a seven-flat projecting onto every y since its x cubic is nonzero. Its four sections are parallel five-flats. Any K section equals its corresponding flat plus a quadratic or lower word. Such a sum has weight 32 or at least 64. For a nonzero quadratic correction of weight below 96 one need only check a six-flat, which either contains the five-flat or meets at most half of it.

## The remaining shapes

All five-flat sections of K have the same normal space because their cubic parts agree. A nonflat section differs from a flat by a quadratic, so has weight at least 64. When wt V≥192 this leaves only the possibility of a single nonflat section together with two flats, apart from the all-flat case.

At wt V=128 the shape is more restrictive. For a fixed system of three independent normals the eight flat indicators, indexed by offsets in three bits, have pairwise differences whose quadratic parts are injective linear functions of the offset difference. This follows by expanding the product of three affine factors. Since one K section is flat, the common x quadratic part of K+W therefore corresponds to one offset shift. On every label K equals the corresponding shifted W flat plus an affine function. A nonflat section has weight at least 96. Since C<192, such a section can only cost 96 with two other sections of weight 32. In this case the nonflat support lies in an affine hyperplane, hence meets L=s in at most 72−8s points by the quadratic spectrum.

## Cost calculation

The [checker](check_b8pure.cpp) enumerates the 12346 graphs of the common x quadratic correction to A as in [the half-weight scan](bias8half.md). At a given L=s write m for the minimum weight of b plus this quadratic and an arbitrary affine correction on the level. At the last label the level is L=p and the additional LQ is constant there. Hence Δ is independent of the slope and sign, determined by the eight-bit transform on this level, repeated four times in absolute value.

On a flat section c=32, the five-flat meets L=s in at most 24 points since the polar rank there is at least two. Also k+t−2a≥10 by the degree-six Gram bound on D. Thus

    e≥224−t+7k−6 min(k,t,⌊(k+t−10)/2⌋).

The right side increases with k and decreases with t. Use k=m,t=24 for an initial bound. In the nonflat row use 6·64+m at wt V≥192, or 6·96+m+24+8s at wt V=128. The second or first budget respectively excludes every such record. This leaves three flat sections.

## Parallel flats

Try all 97155 three-dimensional normal spaces in eight bits. The basis is obtained by taking the least vector outside the previous span at each step. For each direction and each of the eight offsets, minimize the exact e over all affine corrections on each of the first three labels. The fourth K section is the flat at the sum of their offsets plus an affine word. Indeed the four K sections sum to an affine word and the four corresponding flat indicators do also, by expansion. Thus on the fourth label minimize k+t−2a independently over affine corrections to obtain the lower bound for D. The sorted search stops when even a=t cannot improve either minimum. In the second budget no triple of offsets passes for wt V≥192.

When wt V=128 the direction of the W flats agrees with this normal space. Record the sorted multiplicities of its eight cosets on the ten points of b on L=0. The [price computation](check_b8prices.py) takes the least O in each such profile over the [207 types](j8balanced.md) with full x projection onto the three normal coordinates. Also the rank of the offsets as a function of y is zero, one or two according as the first three K offsets are all equal, have two values or are distinct. This uses the common shift proved above. The respective floors for O are 44,58,64. Use the larger of the two lower bounds.

For each surviving triple the program tries all slopes on the first three labels satisfying the first budget, leaving the last D at its minimum. Permutations of labels with the same s are harmless here. For the odd test on T=M=1, the three signs are arbitrary up to a character in y. Each x frequency gives the four magnitudes |X±Y±Z| from the three signed transforms on the opposite levels L=1+s, shifted by these slopes. Thus constants have no effect. Apply the additional first-budget charge in [the paired inequalities](bias8half.md). The following slacks are measured in units of four before division by 32.

| Case | Offset records | Slope trials | Maximum slack |
|---|---:|---:|---:|
|0|37026|37026|−944|
|1|3914|3914|−1776|
|2|0|0|—|
|3|2524|17224|−1632|

Thus no section choices pass. The enumeration permits repetitions and relaxes the fourth slope constraint throughout.
