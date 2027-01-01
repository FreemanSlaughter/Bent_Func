# Weight 960, affine cells with at least two independent polar components

Use the [rank normalization](allranks.md). On eight index bits x the nonsingular quadratic T has n=120 ones. Consider

    J = B(x) + L(x)·v,    F = A(x) + M(x)·v,

where v consists of the three radical bits. Each label component has degree at most two. The quadratic parts match between L,M and have span dimension r≥2. Write q for the polar of T and C for the common quartic part of A,B. Let h be the dimension of the span of the values of M, so r≤h≤3. Use j=wt(J)/8, and f for the cost wt((1+T)F)/8 augmented by the available active and correlation charges. The ceiling is 2992/28. See [the single triple proof](cubic8.md) for the Parseval bound before including those charges.

## Prices

For each inactive M≠0 charge 1/2. The inactive total is at least ten by the Gram bound. On active indices with M=0 charge 1/2, and on each group of s active indices sharing a nonzero label charge

    max(0,18s−128√s)/28.

Indeed with g=(−1)^F the active cost uses 324−X²≥4(18−gX). Summing the mean of gX on such a group pairs the internal X coefficient with the sign (−1)^A on the group. Each of its 256 normalized x frequencies has magnitude at most 1/2, giving the bound by Cauchy. At label zero if m are in use the correlation loss in these units is at least m/7 by disjointness on the support of the transform of (−1)^T. The bound 8√(ms)−4m≤4s gives the claimed half. We may additionally charge 192/112 times the mean in each active cell of P=(X−2g)/8 modulo two, by 324−X²≥192P+4(18−gX).

For a projection R of M with half-ranks i,k for R and R+T and inactive and active weights u,v', respectively, we have

    u+v' = 128 ± 128/2^i,       u−v' = 8 ± 128/2^k,

allowing zero in place of each signed term. We have i+k≥4. At equality the two polar images are complementary, so when both signs are present they agree, by the positive bias of T. We also use the linear trace of a two-form, the sum of its coefficients on the four symplectic pairs. This is contraction with the inverse symplectic form, invariant under symplectic basis change. When i+k=4 its value on R is i modulo two, by the orthogonal splitting. For i=1 this trace is one precisely when k=3. Indeed the two covectors defining R then span a nondegenerate plane. If the plane is isotropic, adding R leaves the polar nonsingular, as is seen by extending the plane to the first halves of two symplectic pairs.

## Two independent polar components

Choose two M components with independent polars. Let I be the ordered list of half-ranks of those components and their sum. We have

    j ≥ (1/4) Σ_{i in I} (128−128/2^i).

Indeed every nonzero projected value is counted twice in these three components and each nonzero L costs 1/2. For I=111 the bound improves to 64. Unless all three corresponding J projections have weight 64 this follows immediately. Otherwise the two minimum supports are affine six-flats meeting in 32 points. Their union lies in a hyperplane, leaving an opposite hyperplane on which B has weight at least sixteen, by two six-dimensional rank-six sections. This adds sixteen to 48. Even if a third J component occurs, average first over its bit, retaining the same argument on each slice. For I=112 the bound improves to 60. In the only case needed, both rank-two projections have minimum weight. Some affine six-flat avoids both supports by fixing an excluding equation for each. The quartic retains a nonzero top there by rank at least four. This adds at least four to 56.

The [check](check_many960.py) uses the triangle inequalities for half-ranks of any three projections with sum zero, including when two have T added. Three weights of bits summing to zero have triangle inequalities too, and sum at most twice their domain size. For h=2 we enumerate the three rows (i,k,u,v'). The inactive and active nonzero counts of M are half the sums of the three corresponding counts. The multiplicity of any nonzero active value is the latter nonzero count minus one of the three scalar counts. For h=2 the surviving ordered rank pairs include

    (1,3),(2,2),(3,1)      or      (2,2),(2,2),(4,0).

The other four are treated below. For h=3 take the third M component E affine nonzero. Constant one is impossible since then f≥68. If E has a active ones, a=56 or 64. For each R as above take the two scalar rows for R and R+E. After subtracting the E counts from their sums and halving we obtain the counts u',v'' for R on E=0. Impose the triangle and size bounds with E and within E=0, and trace additivity when the three pairs each sum to four. Use

    f ≥ (128−a+n−a)/2 + Σ(u'−v'')/4.

The first pattern again has j+f≥106. Four further patterns remain, treated below.

**First pattern.** Even ignoring all nonzero-frequency costs the first pattern has j≥68 and f≥38 by the scalar bounds. If the cubic coefficient of P on the three internal bits is nonzero somewhere, it is the restriction of a nonzero affine form and costs at least 56·192/(8·112), impossible. Otherwise the quadratic coefficient of P on the two bits with half-ranks 1 and 2 equals

    R₁ R₂ + K,

where K is quadratic or lower, by expanding the sign and using the divisibility of the integer coefficients of X. The restrictions used for K exist on the whole index space because X is affine modulo eight on the internal bits. The polar forms of R₁ and R₂ occupy disjoint spaces by rank additivity for their sum. Their sum and its complement in q have complementary images, so in suitable coordinates R₁,R₂ have tops p₁ and p₂+p₃ with q=p₁+p₂+p₃+p₄ and pᵢ paired products. Multiplication by T gives a nonzero degree-six part p₁(p₂+p₃)p₄. There are at least four active failures, each costing at least 192/(4·112), exceeding the margin 6/7.

**Second pattern.** The rows are (2,2,36,60) twice and (4,0,0,120). The last projection is T. The other two are quadratics of weight 96 supported on complementary sets of four coordinates, since their sum is T and they have nonzero bias. Thus their nonzero active labels occur on the two rectangles of sizes 6 by 10 and 10 by 6. We have j≥78 and inactive cost at least 18. On each rectangle the sum of the means of gX is at most half of 35136/19 by [the rectangle lemma](rectangle.md). Hence the active cost is at least (2160−35136/19)/28, exceeding the remaining allowance 304/28.

**Additional rank-two projections.** In this paragraph a pair such as 13 means (i,k)=(1,3). The other h=2 cases are as follows. The margin is rounded up and uses only the basic bound on j.

| Pairs | j floor | Margin |
|---|---:|---:|
| 13,31,40 | 74 | 6.76 |
| 13,31,41 | 74 | 2.40 |
| 14,40,41 | 76 | 1.18 |
| 14,31,31 | 72 | 1.07 |

Take the corresponding J components H of rank two and Q with pair 40 or 31, in that order of preference. Fix the remaining internal coordinate if necessary. Unless H has weight 64, the three scalar weights already add at least 16 to j. Otherwise H is supported on a six-flat. Call its two-dimensional equation space E. In addition to the basic j floor one must pay for B where H=Q=0.

Here is a useful bound on that payment. Let D be the support of (1+Q)B. Its cardinality and its vector sum are even and zero by degree. Its second moment matrix Σ_{x in D} xxᵀ over the binary field is the complementary dual of the leading six-form C∧Q⁽²⁾. Under the symplectic identification it is q for pair 40 and Q⁽²⁾+q for pair 31, by the coefficient calculation in [the constant case](const960.md). Choose the two equations vanishing on the flat of H. The sums of x over D weighted by either equation are the corresponding matrix columns, and only points outside that flat contribute. Thus a nonzero column gives at least two outside points by evenness. Two independent columns give at least three, since on at most two points two even binary vectors would be dependent.

For pair 40 the two columns are independent. For pair 31 the dual is supported on the nondegenerate plane of Q⁽²⁾+q. That plane meets E in a line, since its sum with the decomposable form of H is also of rank two. A shared line gives at least one nonzero column by nondegeneracy, and if E is nondegenerate as well the two columns are independent. Indeed the matrix of pairings between these planes has two nonzero off-diagonal entries in bases starting with the shared vector. This gives respectively 3,3,3,2 additional units in the four rows, settling all but the first.

For the first row the active and inactive counts in the check force the F projections to be P,T+P,T, with P of weight 64 supported on a symplectic pair, and with T+P of weight 112. Both have positive bias and split on complementary coordinates, so write P as one paired product and T+P as the sum of three more. On P=0 the three six-bit sections each have at least one inactive A error, since the degree-six part of (1+T)A there is the volume monomial. Thus the margin forces exactly one per section.

For each such six-bit word the unnormalized transform of its sign supported on the active 28 positions has absolute values 2 and 14 with multiplicities 56 and 8. The [six-bit check](check_sixsign8.py) reduces cubics and lower terms on the 36 inactive positions. The restriction has rank 35, so its kernel has dimension seven, accounted for by the products of the six-bit quadratic with the affine functions. On the active positions these merely modulate the sign by a character. The check takes one extension for every singleton. Combining the three sections, each six-bit frequency with three magnitudes 2 contributes 12 to the absolute sum over the two other frequencies' bits. Each increase from 2 to 14 adds at most 48 by the triangle inequality. Hence the absolute sum is at most 64·12+24·48=1920. On the common active group of size 84 this gives a cost at least (18·84−960)/28. Together with j≥77 and the inactive count at least 14+3 this exceeds the ceiling.

For h=3 the four additional patterns in the check have f≥32 and both projections zero on the inactive part of E=0, where E now denotes the extra affine component. The polynomial (1+T)A on that seven-flat has the nonzero divided cube of a rank-six form as its leading part, so add at least two inactive errors. This suffices with j≥74. The only smaller j floor is 72, for 14,31,31, where the two-column argument already adds at least two.

## Three independent polar components

Sum the seven scalar counts, now counting each nonzero vector four times. For each pair (i,k) put D(i,k)=128−128/2^i−128/2^k. Then

    j+f ≥ 67 + Σ D(i,k)/8

before nonzero-frequency costs. Every k>0 gives at least 48, so some k=0. Its scalar M component must equal T, since an affine nonzero difference has nonpositive bias. The other six projections pair off by adding T, giving three unordered pairs of half-ranks i≤k. The bound becomes 66+ΣD(i,k)/4 over the three pairs. Here D(1,3)=48, D(1,4)=56, D(2,2)=64 and all others give at least 80. Three (1,3) or one (1,3) with two (1,4) violate trace additivity on the quotient by T. Thus the triples must have two (1,3) and one of (1,4),(2,2). The corresponding totals are 104 and 106.

Choose the two rank-two projections P,Q with complements of rank six. Their sum has rank at most four, so it is the smaller member of the third pair, or one of the equal members. All three P,Q,P+Q attain minimum weight. Otherwise the loss from the complementary term's Walsh bound is at least 32/8, too much. Since their complementary weights are bounded below by the minimum quadratic weights, their active counts are at most 36,36 and respectively 40 or 60. Thus at least 64 or 54 active indices share the one nonzero label specified by P=Q=0 and T=1. Their shared-frequency charge exceeds the respective margins 80/28 or 24/28. This completes the proof.
