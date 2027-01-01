# Constant internal matrices in rank six of weight 1152

Use the definitions in [the balanced calculation](constant6.md). Now x consists of six index bits, T=x₁x₂+x₁+x₂+x₃x₄+x₅x₆, and w has five internal bits. There are 28 inactive indices and 36 active indices. Assume the common internal cubic vanishes and the two internal matrices are constant. We exclude the case when **J depends on w**.

As before, j,f are the weights of J and (1+T)F divided by 32. Each cell now counts as one. In the unshifted Parseval bound, with the origin removed,

    (7/4)(j+f) + extra ≤ 361/8.                                       (1)

Equivalently in weight units j+f plus extra charges is at most 361/14. As before P on active cells costs 224/2048 per point and R where J=0 costs 192/2048 in (1). A nonzero cubic or lower parity polynomial on a full cell therefore costs at least 1/4 for P or 3/14 for R in weight units. The shifted bound is

    (7/4)(j+f) + 192·(p+b)/2048 + 1/8 ≤ 19/4 + 2√(36m),                (2)

where p,b count P=1 on active cells and R=1 where J=0, and m bounds the number of internal labels used by the sign of F on active cells.

## Frequency charges

Use β from [the balanced calculation](constant6.md). At a common label with magnitude b₀ on n active cells we charge (18b₀n−32β(n))₊/16 in (1). For label zero charge (18b₀n−2n)₊/16. Indeed all 64 index frequencies at internal label zero are in the support of the transform of the sign of T. The net contribution of each to the bound on the coefficient sum is at most (|s|−4)₊/2 ≤ s²/32, which gives 2n. These charges use the term 4(18−Y) as in the balanced case. They can be used jointly with the P cost reduced from 224 to 192, or in full on cells disjoint from those paying the P cost.

When B_F has rank two, the internal sign has four coefficients of magnitude 1/2 on a coset of its polar image. For n cells with the same coset, the sum of the correlations with X is at most 64√n. Indeed expand into the four characters and bound the corresponding coefficient sums separately by 32√n, allowing independent signs. Thus cells using at most two such cosets and totaling q cells can pay, in weight units,

    (18q−64√(2q))₊/28 ≥ (q−2(64/18)²)/4.                             (3)

The right inequality follows by the derivative at the positive root and convexity.

## Scalar counts

For a nonzero polynomial of degree at most two on the indices write x₀,x₁ for its inactive and active counts, and l for the minimum weight after affine addition. The [verifier](check_ellconst6.py) enumerates all 2^15 homogeneous quadratic parts and 128 affine terms, including the zero polynomial only when computing minima. It gives 51 triples (l,x₀,x₁). Here l=0,16,24,28 for rank 0,2,4,6. Only T among the nonzero polynomials has x₀=0. Otherwise x₀≥4, also clear since the inactive support has even weight and xor zero by summing against 1 and linear terms. A nonzero affine form has x₀≥12.

If the zero set of g independent affine components is nonempty, their linear parts are independent and that set is a flat of codimension g. The maximum inactive counts there are 16,10,6,4,2 for g=1,…,5. For g≤2 use the Walsh magnitude eight of the sign of T. For g=3 no affine three-flat is contained in the inactive set. In fact the restriction to a maximally isotropic direction has precisely one constant coset, of value one by the global sign sum, and all other cosets are balanced. For g≥4 use the size of the flat.

When B_J=0, let r be the dimension of the space of quadratic parts of the components of L, also those of M. Then

    j ≥ 16 if r=0,     j ≥ 11 if r=1,     j ≥ 18−16/2^r if r≥2.      (4)

For r=1 use at least three points of every six-bit J section outside the support of a minimum quadratic component, by [the support lemma](radical6.md). For r≥2 the sum of component weights divided by 2^r is a lower bound for j. A component of rank at least four gives at least 2^(r−2) such components by a nonzero Pfaffian. If all ranks are two with a common factor, the vector of r components is affine on each of the two index halves cut out by the factor. The sum of its two linear ranks is at least r since their difference has rank r. If both are positive the union count divided by two is at least 16(2−1/2−2^(1−r)), sufficient. If either half has a constant nonzero value that half costs 16 and the other costs at least eight. Otherwise a zero half supplies at least two ones of J for each fixed w by the support lemma, in addition to 16(1−2^(−r)) from the other half. Without a common factor the rank-two forms lie on three bits. The case r=3 then needs at least one nonminimum weight as in [the balanced argument](constant6.md), giving j≥16. This proves (4).

## Both matrices zero

Write h for the dimension of the span of the values of M. If r=0 and h≥2 the affine components cost f≥9. For h≥3 this increases to 11, impossible by (1), and for h=2 use (2) with m=4. For h≤1 use (2) with m≤2. In the case h=1,r=1 a component different from T costs f≥2. If that component is T, or h=0, only one active label occurs.

Let h≥2 and r≥1. Set N=2^h and Z=2^(h−r). Choose h independent components of M with matching components of L. For all N−1 nonzero combinations use the scalar data above. There are Z−1 affine components, and at most one combination equals T. Summing weights gives

    j ≥ ∑ l/N,       f ≥ ∑ x₀/N,       f ≥ f₀,

where f₀=0,6,9,11,12,13 for h−r=0,…,5 by the affine counts.

When h−r≥2 and r=1,2 we use the improved bound j*≥95/7,16 respectively, with j* counting j plus a parity charge in weight units. It suffices to consider j<16. For two independent affine components of M the matching L components must be zero. A combination equal to constant one would force f=14 since the internal restrictions are then balanced for every index. That component would be identically one on the active set as well. At most 2^(h−1) active labels occur, and for h≤4 even (2) fails. For h=5 at most sixteen labels occur, of which at most fifteen could be singletons. Each multiple label of size n≥2 has charge at least n/8 by the formula below, so at least 21/8 extra is required. This exceeds (1).

On the selected two internal bits use the same coefficient comparison as in [the balanced proof](constant6.md). If the coefficient in R is zero identically as a polynomial extended from the integer Z spectrum, P has a rank-two coefficient in the indices, up to affine addition. It is nonzero on at least six active indices by the scalar table. This gives an extra 192·6/(4·64)=4.5 in (1), where the reduced rate allows all frequency charges. Otherwise the coefficient in R is a nonzero polynomial of degree at most two on the nine remaining bits. Its normalized weight in cell units outside J is at least 19−j. Indeed if its full weight is below 24 then it is the indicator of a codimension-two flat. For each fixed choice of the other three internal bits the intersection with the x-space is empty or an affine flat. If every fiber has dimension four, the support lemma supplies three extra points of J outside on each fiber. If projection to the three bits is proper, at least half the fibers are empty and each gives at least eight extra points. This proves the claimed lower bound. Thus the R cost in (1) is at least 3(19−j)/4. Both comparisons imply the improved floors on j*. Elsewhere put j*=j. Write j₀ for these floors or (4) as applicable.

Let n_v be the number of active indices of label v in the h-dimensional space. The following identities use the linear characters of that space.

    ∑ n_v=36,      ∑ x₁=(36−n₀)N/2,
    ∑ (36−2x₁)²=N∑ n_v²−36².

The last identity is Parseval with the trivial character removed. In (1) label zero costs c₀(n)=n. Other labels cost c(n)=(18n−32β(n))₊/16. Thus

    (7/4)(j*+f) + ∑ c_v(n_v) ≤ 361/8.                              (5)

The [verification](check_ellconst6.py) supplies rational multipliers (a,b,u,v,w) indexed by h,r. Here v as a multiplier is distinct from the label subscript. For 0≤aN,bN≤7/4, a lower bound on the left side of (5) is

    (7/4−aN)j₀+(7/4−bN)f₀ +18Nu−1296v+36w
    + ∑ [a l+b x₀−u x₁−v(36−2x₁)²]
    + ∑ [c_i(n_i)−uN n_i [i=0]/2 +vN n_i²−w n_i].

This follows directly by the three identities. Minimize each scalar bracket independently, respecting the affine count and allowing at most one T. Minimize each label bracket over 0,…,36, discarding any count whose own cost already exceeds 361/8−(7/4)(j₀+f₀). The smallest resulting bound is 1085/24, strictly greater than 361/8. All arithmetic in this certificate is rational.

## Positive J matrix

Rank four costs j≥24. A positive F rank is then impossible. With B_F=0, (2) requires many M labels, but f<2 implies every M component is zero or T. So assume B_J has rank two. In adapted coordinates its paired term is w₁w₂. Every L component outside this pair raises costs by 1/4 wherever it is nonzero, above the baseline j=16.

Suppose B_F=0. Again h denotes the span dimension of M. For h≤2, (2) implies f<1 and hence M has at most a single active label, impossible. For h≥3 take h−2 independent M components outside the pair. If all the corresponding L components vanish, these M components are affine. At h=5 this gives f≥11, impossible, and at h=4 it gives f≥9. With only sixteen labels possible, the frequency charge of at least 21/8 computed above excludes the latter. At h=3 we have f≥6 and (2) with m=8 forces equality. The affine component thus has exactly twelve inactive ones, and on its zero half all other M components vanish on the sixteen inactive indices there. The restriction of T to that half is rank four and balanced. The only quadratic or lower polynomials vanishing on its inactive indices are 0,T, by substituting the sum of two pairs for the fifth bit. A nonzero linear term multiplying that bit would give a nonzero cubic on substitution. Hence sixteen active cells have one label in common. The price c(16)=10 is already too large.

If instead L has a nonzero component outside the pair, j≥20, so f<6. No nonzero affine component of M is possible. At least h−2 independent components of L outside the pair must therefore occur. By counting combinations their additional contribution to j is at least 8(1−2^(2−h)). Also f≥4(2^h−2)/2^h by the scalar counts allowing one T. For h=3 apply (2) with m=8, for h=4 include the same label charge 21/8 as above, and for h=5 use (1) directly. All fail.

A rank-four F matrix costs 10.5 and is impossible with j≥16. It remains to consider rank two for both. The baseline is now 16+7. Thus every L component outside the J pair vanishes. Let M* be the projection of M outside the F pair, i.e. modulo the polar image of B_F. No nonzero component of M* can be affine since it would add at least 12/4=3 to f. Hence its value span has dimension at most two. By (2) there must be more than two distinct M* values on the active set, since each gives four internal labels. Thus its two independent components have independent quadratic parts and no combination equals T. Write P₁,P₂,P₃ for their nonzero homogeneous quadratic parts, with P₃=P₁+P₂. Their span equals the span of the two quadratic parts in L.

Let X₀,X₁ count indices on A₀,A₁ where M* is nonzero. Each equals half the sum of the three corresponding scalar counts. We have X₀≥6 and f≥7+X₀/4. Completing the J pair gives j=16 plus half the weight of its residual constant. This residual polynomial has degree at most four, hence is identically zero since even weight four would exceed (1). Its quartic term gives

    C=P₁∧P₂,

where C is the sum of the products of two distinct pairs of T, and the wedge denotes multiplication keeping just top degree. The product is invariant under changing the basis of the two-space since the exterior square of a two-form is zero in characteristic two. All three Pᵢ have rank at least four. Otherwise C has a linear factor and so is annihilated in exterior multiplication by that factor, impossible since multiplication by C on linear forms is injective in the displayed coordinates of T.

On each of the 36−X₁ active indices with M*=0 apply the zero-frequency estimate at b₀=1/2, giving 1/4 each in weight units. Consequently X₀+36−X₁≤11. The [scalar check](check_ellconst6.py) records also the minimum weight of each scalar quadratic plus T after affine addition. There are twelve unordered triples of rows satisfying the numerical bounds and the condition that each scalar count is at most the union count. In each triple at least two T+Pᵢ have rank two, but the three rank pairs (rank Pᵢ, rank(T+Pᵢ)) are never all (4,2).

Take the first two sums R=T+P₁,S=T+P₂ of rank two, using quadratic parts throughout. Their divided squares vanish. Write D for the divided square operation, so D(T)=C, D(A+B)=D(A)+D(B)+A∧B. Then

    D(T+P₃)=D(T+R+S)=C+T∧(R+S)+R∧S=C+P₁∧P₂=0.

Thus all three T+Pᵢ have rank at most two and their sum has rank six. All three have rank two and their images sum directly, making the Pᵢ all rank four. This contradicts the finite comparison.

## Positive F matrix with zero J matrix

Here j≥11. Every zero J cell has a common quartic part K in w for R, given by the integer coefficients of Z divided by eight in order four. The quartic part on active cells for P is K plus the divided square of B_F, exactly as in the [balanced proof](constant6.md). If B_F has rank four, f≥10.5. Either all 36 active cells or at least 64−2j zero J cells have a nonzero quartic, giving additions in weight units of at least 36/8 or (64−2j)·3/28 respectively. Either fails since already 11+10.5+4.5>361/14. So assume B_F has just the internal pair w₁w₂. If K is nonzero both quartic charges apply, again impossible.

Let M* be the last three components of M, so f≥7+m/4 with m the number of inactive indices where M* is nonzero. The cubic coefficients in R on the zero J cells and in P on the active cells have the respective forms

    Y(x),        A(x)+E M*(x),       A=Y+c

where Y is affine, c constant, and E inserts a three-vector in the coordinates corresponding to the products of w₁w₂ with the remaining internal variables. This follows by the same lift as in the balanced proof. Let r₀ be the number of zero J cells where Y≠0. Then R contributes at least 3r₀/14 in weight units. On each active cell we may count 1/4 whenever the P cubic is nonzero, or 1/4 by the zero-frequency estimate when M*=0. The exceptions are the q active cells with A=E M*≠0. We obtain

    361/14 ≥ j+16+(m−q)/4+3r₀/14.                                 (6)

If the affine image of Y has dimension at least two then r₀≥48−2j. When the span dimension of M* is at most one, q≤16 since any one nonzero value of A occurs at most sixteen times. Otherwise if M* has a nonzero affine component then m≥12. If it has none, j≥14 by (4), and m≥4 since at most one combination equals T. Each of these cases contradicts (6), allowing q≤36 when needed.

Suppose the affine image of Y has dimension one. Then r₀≥32−2j. The q exceptional cells use at most two internal cosets, so (3) can be added to (6), replacing −q/4 by −(64/18)²/2. If m≥12 the resulting minimum is

    11+16+3+30/14−(64/18)²/2 > 361/14.

Thus M* has no nonzero affine component. For span dimension at least two we have j≥14 and m≥6 unless T occurs. If T occurs then j≥17 by pairing components whose sum has rank six, as in [the balanced proof](constant6.md). All these bounds contradict the strengthened (6). For dimension zero we have q=0. For dimension one, q≤20 since the active set has at most twenty points on an affine hyperplane. With j≥12, this suffices in (6) if m≥6 or j≥14. If m=4 and j<14 the table forces a rank-two component and q≤12, while m=0 implies j≥14. For j<12 the nonzero component must have rank two. If m<8 then it has at most twelve active ones by the scalar table, giving q≤12. If m≥8 use q≤20. These cases also fail.

It remains that Y is constant. A nonzero constant gives r₀≥64−2j, impossible even from j+7+3r₀/14. If Y=0 and c is outside the image of E, all 36 active cells pay, so write c=E d. For d=0 every active cell pays by the cubic or the zero-frequency estimate, again impossible. With d≠0 put Q=M*+dT. Counting its inactive support in f and its active support in P gives

    j+7+wt(Q)/4 ≤361/14.

Thus wt(Q)≤31. Two independent components would force weight at least 24, hence j≤12.5. Then the common quadratic space of L,M has dimension one by (4). If two components of Q are independent, their three combinations either include a nonzero affine component or their quadratic parts span a space containing the quadratic part of T. The former costs 32 positions and the latter at least (28+16+24)/2=34 by pairing, both impossible.

If Q vanishes, M* has a single active value, excluded by (2) with m there equal to four. Otherwise Q has one independent component and at most two active values, giving (2) with eight labels. The left side is at least

    (7/4)(j+7+(3/14)wt(Q))+1/8.

This forces j<12 and wt(Q)=16. But then all components of M* have rank at most two. In a coordinate where d is one the corresponding component of Q has rank at least four, contradicting its weight. This completes the proof.
