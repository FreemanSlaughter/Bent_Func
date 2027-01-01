# Three independent label polars at weight 1024

Use [the weight-1024 notation](cubic1024.md) and assume the seven nonzero combinations of the three label polars all have positive rank. Here ranks refer to these seven polars. A type ik denotes half-ranks i,k before and after addition of the nonsingular polar of q. Put h equal to the least half-rank outside the plane of the two M polars when they are independent.

* If any rank is at least four, then J*≥170.
* If any rank is at least six, then J*≥174.
* If every rank is at least four, then J*≥178.
* A plane of types 22,22,22 gives J*≥174 even when h=1.
* A plane of types 13,22,31 with h≥2 gives J*≥182.

## Mismatch counts

Write μ=[L≠0], l=wt(μ), d=wt(B+μ), b=wt_{L=0}(B). As in [the weight-1088 argument](cubic1088.md), J*=l+d+2b is 2 modulo four. Each nonzero scalar combination R of the three L components has weight at least 64,96,112,120 in ranks 2,4,6,8 respectively. The seven weights sum to 4l. Call a rank-two combination small. It is either the indicator of an affine six-flat, called minimal below, or has weight at least 128. Each nonminimal small combination therefore adds at least 16 to the bound for l from ranks alone.

Let c_R count mismatches B≠μ on R=1. Then Σc_R=4(d−b). We have c_R≥4 in all cases, c_R≥6 in rank four and c_R≥8 in type 13. In fact the support indicator R(B+1) has degree-six part RC, where C is the divided square of q and products of leading forms are exterior products. The Gram matrix of the linear coordinates on the support has entries given by the complementary six-subset coefficients of RC. Swapping the partners in every symplectic pair on both axes gives the alternating matrix

    R + τq,

where τ is the parity of the number of whole pairs in R, writing R,q also for their polar forms. Indeed a cross term selects the two remaining pairs in C, and a whole pair contributes to each other whole pair's entry. This matrix is nonzero since τ(q)=0. In rank four either choice of τ gives rank at least four. In type 13 the polar images of R and R+q split the space, so R is one paired product in adapted coordinates and the matrix has rank six. The [Gram bound](../spectral/zero.md) adds two to these ranks since the nonzero constant evaluation vector is orthogonal to itself and all linear evaluations.

Here are three counts for minimal small combinations. Their **equation planes** are the two-dimensional spaces of linear forms defining the six-flats. A line of combinations means a triple P,Q,P+Q.

1. Given two minimal small combinations P,Q, the mismatch count on P=0 is at least 12. For each of the three nonzero forms in the plane of P take the hyperplane at the level avoiding its support. There μ is the union of Q and a third independent label S. Its quartic part QS is zero or has a linear factor since Q is decomposable. On this seven-flat C has no linear factor, since on any six-flat the restricted q has rank at least four and hence its divided square is nonzero. Each hyperplane therefore has at least eight mismatches by the degree-four minimum. Each point with P=0 is counted twice. In particular d≥12+c_P≥16.
2. If the planes of P,Q are disjoint except at zero, equivalently their sum as polars has rank four, take all nine intersections of the avoiding hyperplanes. Each six-flat has μ equal to the third label, giving at least four mismatches. Each point with P=Q=0 is counted four times, so there are at least nine mismatches there. Such a bound belongs to the line P,Q,P+Q. Counts on simultaneous zeros for any three distinct lines sum to at most d+2b, since the three sets of nonzero label values are disjoint.
3. For a line of three minimal small combinations, the defining planes share one linear form. The two supports of P,Q have intersection size 32 by their weights, so they impose the same level on that form. On the opposite hyperplane μ is just the third independent label. There are at least 16 mismatches, by splitting into two six-flats of polar rank six and using the same Gram argument as above on six bits with quartic top C₃ (the complementary-pair matrix has rank six). This gives 16 on the simultaneous zero set. On the other hyperplane P,Q restrict to affine functions, so the quartic part of μ is zero or has a linear factor. This adds eight, giving d≥24.

## Counting small combinations

Suppose some rank is at least four. Put a equal to the number of small combinations and g the number of ranks at least six. Then

    l ≥ 168 − 8a + 4g

before charging for nonminimal small combinations. When a≥4 every other combination is a sum of two small ones, by pairing the other six directions under addition of that combination. Thus g=0 in this case.

* If a=0, g>0, use l≥172 and d≥4. For a=g=0 use 4d≥7·6. Both give J*≥178.
* If a=1 and g≤1, the c_R bounds give 4d≥38. Thus d≥10, sufficient in both cases. If g≥2 use l≥168 and d≥4.
* If a=2, use d≥16 from count 1 or the extra 16 in l.
* If a=3 and all are minimal, use d≥24 on a line. Off a line the three pairs have rank-four sums, giving d+2b≥27 by count 2. With one nonminimal use count 1 on the other two. Two nonminimal already give l≥176.
* If a=4 or 5, at least two nonminimal give l≥168 for a=4 or l≥160 for a=5. In the latter case use count 1 when exactly two are nonminimal. With exactly one nonminimal, a=4 gives l≥152 and d≥16. For a=5 the two nonsmall directions each occur as a sum of two small ones in exactly two ways, since precisely one of the three pairs involves the other nonsmall direction. At least two of these four distinct lines use only minimal summands. If fewer than three do, the four minimal directions contain a line. Indeed four directions containing no line are the complement of a line, so their six pairs include two decompositions of each nonsmall direction. Thus we can use count 3 as well when needed. In either case d+2b≥27 suffices with l≥144.
* Suppose a=4 and all four are minimal. If three form a line, the three pairs of the fourth with these three have rank-four sums. Count 3 on the line and count 2 twice give d+2b≥16+9+9=34, sufficient with l≥136. Otherwise the four sum to zero. Two disjoint pairs with the same rank-four sum have their equation planes in its common four-dimensional polar image. Thus μ depends on just four linear coordinates, which makes l a multiple of 16. But each nonsmall direction is the sum of two minimal small ones with disjoint equation planes and has weight exactly 96, forcing l=136, a contradiction.
* Suppose a=5 and all five are minimal. The two decompositions of a nonsmall direction described above put four equation planes in the same four-space, and these four combinations generate all seven. Again all nonsmall weights are 96. Now l=128, so μ has even weight on the four coordinates and degree at most three. Thus d≥46 by the [quartic bound](quartic8.md).
* Six small directions are impossible. If P+Q is the only nonsmall direction, use another decomposition R+S=P+Q. The plane of R meets each of the disjoint planes of P,Q in a line since P+R,Q+R are small. Choose bases giving P=xy, Q=uv and R=xu at top degree. Then S=xy+uv+xu has rank four, a contradiction.

Together with the congruence this proves the first three assertions.

## Two special planes

For types 22,22,22 the three polar forms are p₁+p₂, p₂+p₃, p₁+p₃ in suitable symplectic coordinates, where pᵢ are the paired products. To see this, identify alternating matrices with endomorphisms using q. Each type 22 yields a self-adjoint projection because its rank and complementary rank sum to eight. The two projections commute since their sum is also a projection in characteristic two. Their four joint eigenspaces are mutually orthogonal, and all have dimension two by the three ranks. This proves the claim.

All small directions are outside this plane, so no three lie on a line. If a≥3, three minimal ones give d+2b≥27 with l≥144 except when a=4 and all are minimal, already impossible. With fewer than three minimal ones the preceding nonminimal charges and count 1 suffice. If a=2 and both are minimal, their sum has type 22. The two rank-two polars and the complement of their sum therefore split q into a direct sum. Both small directions have type 13, giving d≥12+8 with l≥152.

It remains to consider a=1, g=0 with a minimal small direction P. If P has type 13, then 4d≥8+6·6. Otherwise on each of its three avoiding hyperplanes the quartic discrepancy is the restriction of

    C + (p₁+p₂)(p₂+p₃) = p₄q.

The only possible linear factors lie in the plane of p₄. Indeed after killing a form outside that plane the factors of p₄ stay independent, and killing those two factors as well leaves q of rank at least two. The plane of P cannot equal that of p₄ since P does not have type 13. At least two hyperplanes thus contribute eight each, with multiplicity at most two. Including c_P gives d≥12. This proves J*≥174.

Finally let the plane have types 13,22,31 and h≥2. Write P,R,P+R for its three combinations. At top degree the ranks of P,R,q+P+R add to eight, giving P=p₁, R=p₂+p₃ and q+P+R=p₄. Here l≥164. We may assume P is minimal. On its support c_P≥8. On the three other parallel six-flats the quartic mismatch is

    C₃ + R S,

where S is any outside label restricted to the six coordinates. If nonzero this adds at least 12 to d. Otherwise RS=C₃ forces S=p₄+W where W is on the two pairs of R and RW=p₂p₃. Indeed multiplication by R sends linear forms on its four coordinates injectively to cubic forms, so no mixed terms with the last pair are possible. Both W and W+R are nonzero, so the restrictions S,S+R each have rank at least four. For either one, of the two full polars lifting it and differing by P, at least one has rank at least six. If a lift has rank four, eliminating the nonsingular rank-four block leaves zero, and adding P gives rank two on the two extra coordinates. Thus l gains at least eight, enough with c_P≥8. In all cases the congruence gives J*≥182.
