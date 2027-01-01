# Weight 1088, affine cells and a two-dimensional label space

**Update.** The two triples below are now excluded in [the completion](plane_end.md).

This is a partial result. Use the [affine setting and notation](many960.md) with n=136, hence ceiling 3264/28. Assume the values of M span dimension two and their polar components are independent. The following are the remaining triples of scalar profiles. A profile (i,k,u,v) records the half-ranks before and after adding T, the inactive count and the active count.

| First | Second | Sum |
|---|---|---|
| (2,2,44,52) | (2,2,44,84) | (4,0,0,136) |
| (2,3,36,60) | (3,2,36,76) | (4,0,0,136) |

In particular **one projection must be T** in this case. Existence of the displayed configurations for a Walsh spectrum is open here.

## Comparing a plane of quadratic functions with a parallel plane

Write M=(P,Q,0). Apply the [paired-coefficient test](const960.md) to P,Q for each fixed third bit. To avoid confusing P with a parity bit, call the active parity bit π. Its paired coefficient is PQ+U for some quadratic or lower U. The coefficient from Z is Y with the same polar as U.

Use the four scalar functions Bᵢ=0,P,Q,P+Q and the parallel plane Wᵢ=U+P+Q+Bᵢ in the same order. Label their active group sizes sᵢ and inactive sizes hᵢ in the order 00,01,10,11 of (P,Q). Equivalently group i>0 is the nonzero label at which Bᵢ vanishes. We use the following facts.

1. The four bits 1+W₀,W₁,W₂,W₃ are the indicators of the four groups, each toggled by PQ+U. If p counts active toggles and pᵢ those in group i, the four active weights are sᵢ+p−2pᵢ. Thus their sum is 136+2p.
2. On the inactive zero group, the number d of U ones is one quarter the difference of the sums of the inactive weights of the W and B planes. For group i>0 subtract from d half the sum of those weight differences with indices other than 0,i to obtain the count of W₀ ones there. This follows by character inversion. Require every count to be between zero and the group size.
3. Let m(i)=128−128/2^i and let j₀ be the lower bound for j on the fixed slice, where j on this slice uses weight divided by four. If M' is the sum of m over the four half-ranks of the W plane, add to j₀ at least

       (3/7) max(0,M'/4−j₀).

   Indeed on this slice write J as two affine internal terms plus a constant term, with labels L₁,L₂. For the parallel plane Y+span(L₁,L₂) the sum of the four weights divided by four is half the nonzero-label count plus the number of Y ones on zero labels. It is at least M'/4 by matching polars. The excess over j is covered by Y ones where the whole J slice vanishes. Each costs 3/7 in these slice units. Increasing j above j₀ cannot lower the bound.
4. Above half the inactive nonzero-label count use a lower bound a on the number of inactive errors of A on the zero group. Add a+(3/7)max(0,d−a), since an unaccounted U one on that group forces an X/8 parity error.
5. In each active group use the [frequency charge](many960.md) and add 3pᵢ/7 for the paired π coefficient. For a nonzero label with sᵢ≤50 the frequency charge vanishes and we can take pᵢ/2 by 324−X²≥224π. The frequency term is applied to both slices together, using the actual sign of F. All other estimates are averaged over the two slices, so a common lower bound found by minimizing over one parallel plane suffices.

For a nonzero active group of size s the absolute transform of its signed indicator has entries all congruent modulo four, since the support has xor zero by degree at most six. The cardinality is even for the same reason. In the frequency bound replace √s by the larger of

    (s+r(r+4))/(2r+4)

over even r≥0 bracketing √s between r and r+4. This is the chord bound obtained by averaging (|W|−r)(|W|−r−4)≥0 for the appropriate residue class of the transform.

## Finite comparison

The [integer check](check_plane1088.cpp) uses units of 1/28000. The scalar formulas now have u−v=−8 plus a signed term. At full rank the bias is nonzero. For a triple adding to zero apply rank triangles with zero or two copies of T added, trace additivity where determined and the count triangles on each side. When adding T to one or three terms gives half-ranks summing to four, the polar images split, so if all biases are nonzero their product is negative. Use the same tests on each triple containing two W entries. The program enumerates W in order, pruning by the current bound on p and |p−2pᵢ|. In the output a two-digit code gives i,k.

For j₀ start with the sum of m for the three B projections divided by four. For half-ranks 111 use 64, and for 112 use 65. For the latter take the nine six-flats obtained by avoiding both minimum supports, with three choices of equation in each. Each retains rank at least four for q, giving four ones per flat with multiplicity four. A nonminimum rank-two support already increases the bound by sixteen.

In the remaining improvements use the [two-column argument](many960.md) at a minimum rank-two support. For codes 13,31,40 and 13,31,41 add three, and for 14,31,31 add two as there. For 14,41,41 add three since the dual for 41 has full rank by trace zero. For 14,22,23 add two since the plane of 14 cannot pair trivially with the image of 22. Otherwise those images would be disjoint by nondegeneracy of the latter and their sum would have rank six. For 14,40,41 add four. Here the two equations have zero pairing in the dual q, so the count with both equations one is even, as are the other two counts outside the flat. Two independent columns then require at least four.

For F with a projection T and another a minimum rank-two support the same argument gives a=3 or 4 according to whether the plane is nondegenerate or isotropic. For a nonminimum projection of type 13 take a=1 since the parity of the weight of (1+T)(1+P)A is the trace of P by the volume coefficient.

The check leaves eight rows and verifies the effect of increasing a in the cases below. Specifically the largest possible margin decreases by at least one unit per additional error through the tested increments, even after allowing the d term to decrease.

## Six exclusions among the eight rows

**23,31,41.** Adding T to the last two functions gives two rank-two functions of weight 64. Their sum has weight 128. Their six-flats must be disjoint, impossible because rank four of the sum gives independent defining equations.

**22,22,41.** The margin is zero and the active zero group has size four. Equality in its frequency bound would require exactly 16 nonzero X coefficients at internal frequency zero, by maximizing 8√(4m)−4m. But a sign on four points has transform magnitude at most four, so the correlation contribution is at most 16·4/2, strictly below 8√(4·16).

**13,31,40.** The rank-two P has weight 64 and the projection T is present. On P=0 there are three parallel six-flats. The active sizes are 36,36,28 since each has rank six and the total is 100. The inactive error count a is odd on each section by the degree-six coefficient. The margin at three errors is four. At seven errors equality in Cauchy would require a signed indicator with all transform magnitudes ten, impossible by inverse transformation since ten does not divide 256.

At three or five errors we use the [six-bit calculation](check_sixsign8.py). For an inactive singleton on a section with 28 active points the absolute spectrum is {2:56,14:8} as in the [960 proof](many960.md). On 36 active points the options are {2:30,6:22,10:10,14:2} and {2:54,14:9,18:1}. For the latter calculation fix the error at zero. Translation by any inactive point leaves a nonsingular quadratic with the same bias and zero constant, hence the same normal form after linear change. The restricted cubic evaluation has kernel dimension 15, with seven dimensions giving affine modulations on the active set. All 256 remaining representatives are checked.

At each frequency the three magnitudes a',b',c' contribute max(4 max(a',b',c'),2(a'+b'+c')) to the full absolute sum, by the four-point transform. The program checks additive upper bounds on this expression. At five errors use Parseval on the one nonsingleton section whose magnitudes remain two modulo four by parity. The resulting full bounds are 2320 and 2400 respectively. Thus the frequency charge for this group exceeds (1800−1280)/28 by more than four or two respectively, as needed.

**14,31,31 and 13,31,41.** Add T to the last two projections, obtaining two rank-two minimum supports D₁,D₂. Their sum has weight 128 and rank two, so they are disjoint and impose opposite values on a shared equation. Their complements in the respective seven-flats are two six-flats. On these complements all active labels coincide and the inactive labels are zero. For each frequency on the common seven-dimensional direction let b,c be the two absolute sums on these complementary sections. The mean absolute transform on eight variables is the mean of max(b,c), since the two choices of the remaining frequency give the sum and difference. Each section's spectrum on its own six coordinates occurs twice in this mean.

For 14,31,31 the common active group has size 64. Both complements have rank six so their active sizes are 28 and 36, giving at least two inactive errors overall. Four errors exceed the margin of 64000/28000. At two, both spectra are singleton spectra above with every magnitude at least two. The full absolute sum is at most 4(224+320)−512=1664, more than sufficient in place of 2048.

For 13,31,41 the size is 60. The second support has 40 active points, so its parallel complement has 32. Indeed for its isotropic equation plane only one of the four parallel six-flats has bias, by nondegeneracy of q. The first complement therefore has 28 active points. The numbers of inactive errors have odd and even parity respectively by the top coefficient. The margin before counting them is 125376/28000. The first four errors use four units by the check and a fifth uses at least 4/7 by the d comparison. Thus only one or three errors need consideration.

If the 28-section has one error, b has the singleton spectrum. The other magnitude c is a multiple of four with mean square 32. The mean of max(b,c) is at most 6.75. Indeed max(2,c)≤8/3+c²/12 and max(14,c)≤14+c²/12. This replaces the earlier frequency estimate of at most 7.667 and saves more than 4.1 units, besides the error itself.

Otherwise the 28-section has three errors and the 32-section none. The check of the 7140 triples gives b≤14 and mean b≤4.5. On the 32-section take T=t+q₄ with q₄ on four bits and one extra variable z. Vanishing of A on T=0 gives A=T D with D independent of t and of degree at most two, since the quartic top does not involve t. The quadratic part of D contains no z, since multiplication by q₄ is injective on linear forms in the four bits. Moreover q₄ times that quadratic part equals the four-bit volume. Thus the quadratic parts of D and D+q₄ have the same nonzero rank, by the four-coordinate Pfaffian formula. On the active graph this gives c=16 on one eighth of the frequencies or c=8 on one half, with zero elsewhere.

In the former case the mean maximum is at most 4.5+14/8. In the latter the support of c is an affine half specified by the z frequency. The mean of b² times that half's indicator is at least (28−12)/2=8. Indeed the Fourier coefficient of b² at any nonzero direction is the signed autocorrelation on the 28-section. Its magnitude is bounded by the overlap with a nontrivial translate, at most twelve by the bent difference formula, and is zero for directions outside the section. On the half, max(b,8)≤b+6−(b²−4)/32, checked at b=2,6,10,14. The mean maximum is at most 4.5+3−6/32. This saves more than 1.5 units besides the three errors, completing the exclusion.

**14,40,41.** Write the first two projections as P,T. The P support is a six-flat with isotropic equation plane. It has 40 active points, so the three parallel sections with P=0 each have 32 active points and 32 inactive. Let a be the total A errors there on inactive points. The second-moment argument for (1+T)A gives at least two sections with errors, with even weight on each. Even ignoring the paired parity comparison, if b is the mean absolute transform of the signed active indicator on the three sections then

    80 + 12 + a + (18·96−128b)/28 ≤ 3264/28.

Here 80 is the j bound and 12 comes from the 24 inactive P ones. Hence b≥8.125+7a/32. Since b≤√96, the only possible error counts on the three sections up to order are (0,2,2), (2,2,2) and (0,2,4).

On any one section take coordinates t,y with y of dimension five and T=t+q₄(y), where q₄ is a sum of two paired products. The top of A is the product of those pairs. Write A=B(y)+tU(y), with U of degree at most two. On the inactive graph let E=B+q₄U, so that on the active graph A=E+U. The 64 transform magnitudes come from the two five-bit signs with exponents E+U and E+U+q₄. All are multiples of four by evenness.

For at most two errors there is a short classification. The xor of the support of E is fixed by its quartic coefficients, hence by the quadratic part of U. If the xor is zero then E is zero. Otherwise the errors must occur at a pair with that difference. Translate to make one of them zero, changing each quadratic sign by at most an affine modulation. The [check](check_iso1088.py) therefore enumerates just the 1024 quadratic parts on y. For a section with four errors use only the second moment 32.

Write 4i,4j,4k for the three magnitudes at a common frequency on the direction of the six-flats. The contribution averaged over the four remaining characters is max(4i,4j,4k,2(i+j+k)). The check bounds five times this expression by 24 plus three individual costs. Use max(0,20i−24) as cost on a section with zero or two errors, setting the cost at i=1 to six on a zero-error section and to two on a two-error section in the (2,2,2) case. On a four-error section use 4i². The pointwise inequalities are verified for 0 through 8 in all three coordinates. Averaging yields b≤8.9, 9.075, 9.25 respectively. Each contradicts the required lower bound. This leaves the two triples in the opening table.
