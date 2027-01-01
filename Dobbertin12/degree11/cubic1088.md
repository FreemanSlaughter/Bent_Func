# A single radical cubic at weight 1088

Use [the common triple setup](cubic8.md) at t=136. In particular j=wt(J)/8 and J*=4(j−32). We exclude this cubic with an additional comparison of the signed internal means.

## Lower bounds for J*

Write μ=[L≠0], l=wt(μ), d=wt(B+μ), b=wt_{L=0}(B) as before. Since J*=l+d+2b=wt(B)+2d, we have J*=2 mod 4. Indeed d is even by degree at most six. Also wt(B) is 2 modulo four by expanding its integer polynomial mod four. The only surviving contributions to the weight come from the three ways of partitioning the four pairs into two complementary quartics. Recall that J*≥wt(R)+wt(B+R) for every scalar component R of L, including all combinations.

Whenever R has nonzero polar, the degree-six part of RB is nonzero. Indeed multiplication by C is injective on degree-two exterior forms. A cross pair with one bit in each of two different pairs contributes the unique complement of its two partners. On the four whole pairs the matrix is the all-ones matrix plus identity, which is nonsingular. Thus both R(B+1) and (1+R)B weigh at least four. If R has polar that of T, they each weigh at least ten by the [Gram argument](../spectral/zero.md). In particular d≥4 when any polar occurs, improving to ten in the latter case.

We use the [low quartic weight comparison](quartic8.md) for J. Let r be the dimension of the common polar span of M,L.

* With no polar we have J*≥138. Any nonzero affine component of L gives J*≥174.
* If r=1 and L has just one nonzero component R up to change of basis, J*=wt(R)+wt(B+R)+2wt_{R=0}(B). At ranks 4,6,8 this gives 150,166,174. At rank two we have at least 150 as well. The only point to check is wt(R)=64, a six-flat. Its complement contains a seven-flat and a disjoint six-flat. Their quartic parts are divided squares of forms of rank six and at least four, giving at least 16+4 ones. For the first use two eight-point bounds on sections of six bits, for the second the ordinary degree-four minimum.
* If r=2 and L has two independent components as functions, J* equals the sum of the weights of B+R over its three nonzero components. This follows by counting at each index. The quartic comparison gives at least 170, at least 178 if any component has rank six or eight with the exception of ranks (2,4,6) where we use 174, and at least 186 if the polar of T occurs. These bounds remain valid with an additional independent affine component. In that event l≥(128+2m)/2 with m the minimum weight in the largest polar rank. Thus l≥176 at rank six and ≥184 at rank eight, and d≥4. At lower maximum rank a constant-one component gives l=256. For a nonconstant affine component, restrict to its zero seven-flat. If two independent polars remain on it, the union there weighs at least 48 by summing three quadratic minima and halving, giving l≥176. Otherwise the quartic top of B+μ on this flat is C restricted there, so d≥16. Either a restricted label is nonzero and l≥160, or b≥16 as well and l=128.
* If r=3 and at least two of the seven polars have rank six or eight, then J*≥170. Otherwise the two corresponding B+R would both have weight at most 54, contradicting the quartic comparison. With two rank-eight polars the same argument gives J*≥178. In all cases use l≥Σ(128−128/2^i)/4, summed over the seven half-ranks i. If working with only a subfamily of components, this bound with the same multiplicities always gives a lower bound on l.

Here are refinements for r=3. If two independent polar components P,Q have rank two, add at least nine to the l bound in the last bullet. Indeed if either weighs above 64 we have an additional 16 in l. Otherwise both are indicators of affine six-flats. In each of their two equation planes take all three nonzero forms, with levels avoiding the support. If the planes are disjoint as linear spaces except at zero, the nine intersections of chosen levels are six-flats with P=Q=0. On these flats the mismatch polynomial B+μ equals B plus the third label, which has the original quartic top after restriction and hence at least four ones per flat. Each outside point occurs four times, giving d≥9. If the two planes intersect, then P+Q has rank two as well. Either its weight exceeds 64 or the three indicators have a common affine factor. Indeed the first two supports meet in 32 points by their weights and hence impose the same value on the shared form. On the opposite seven-flat the same discrepancy has weight at least 16. In particular add at least 16 if there are three rank-two forms and four of rank six or eight, as the rank-two forms then sum to zero.

For r=3 with maximum rank at most four we use J*≥150. If l≥144 the result follows by d≥4 and the congruence. Otherwise at least four of the seven forms have rank two, since three weights 64 and four weights 96 already give 144 after division by four. The number of rank-two forms is four, five or seven, since each four-coordinate Pfaffian is a quadratic in the three component bits and cannot be one at just one point.

If there are four, each of those four has weight 64. If three of their polars sum to zero, add 16 to l≥136 as above. Otherwise the four polars sum to zero, since they form a coset avoiding zero of a plane in three bits. Any two of them sum to rank four, so all four defining planes belong to the same four-space, the polar image of a sum of two. If there are five, all five have weight 64. Choose rank-two polars P,Q with rank-four sum, and outside their span a polar R such that R,R+P,R+Q have rank two. This is possible since at least three of the four outside have rank two. Then the plane of R intersects both planes of P,Q, so lies in their four-space. If all seven have rank two, at most one has weight above 64 when l<144. The planes have a common line or lie on a three-space by the [intersecting plane argument](v.md). Their joint span thus has dimension at most four.

In each outstanding case, a basis of three minimum components depends on at most four forms in total. Hence so does μ. Its quartic part is zero or decomposable, so d≥38 by the [eight-variable lemma](../spectral/zero.md) and its preceding isotropic case. This suffices since l≥112.

## Scalar and vector counts

As in [the weight-960 comparison](cubic8.md), n and u count nonzero M on inactive and active cells. Let m be the dimension of its component span as functions. For each of the 2^m−1 distinct nonzero scalar components R write (i,k,n_R,u_R) for the half-ranks of R and R+T and the corresponding counts. Their weight and difference formulas are the same as there with the constant −8 replaced by +8 and the sign product negative at nonzero bias with i+k=4. Indeed here the T sign has negative bias. Sum n_R and u_R separately and divide by 2^(m−1) for positive m.

Let p count active cells with odd P parity, so p=wt(T(A+K))≥10. Recall e=wt_{T=0}(A+ν)+2wt_{T=0,M=0}(A). Then

    e≥10+n_R−n,          p+e≥f(i,k)+n_R−n.

Indeed (1+T)(A+R) weighs at least ten. Also A+(1+T)R+TK has quartic part C+qR⁽²⁾, where superscript (2) denotes the quadratic part. In each test replacing R by ν on the inactive cells can lose at most n−n_R. For f take 46 if i or k vanishes. If min(i,k)=1, take 32 or 46 according as the other half-rank is three or four. The quartic part is then the divided square of the higher-rank form, by expanding the divided square of a sum. In the remaining cases take 30. Indeed q times this quartic in the exterior algebra is qC, a six-form with no linear factor by its paired expression. Thus the quartic has no linear factor either. The [Kasami–Tokura low-weight theorem](../spectral/zero.md) gives at least 30, since all words of degree four on eight bits weighing less than 30 have a linear factor in their quartic top. When n=0, take e≥30 and p+e≥66 by the same argument with R=0 and the extra two copies on T=0.

## Signed coefficients

Write U for the internal mean of X as before and V for its normalized internal coefficient at a fixed nonzero frequency. There is an affine sign γ making 2γU equal to −1 modulo four. Indeed 2U is odd since X=2T+4F modulo eight and F is odd on each cell. In 2U=Σ_v X/4 the coefficient of an index monomial of degree a>0 is divisible by 2^a through degree seven, and at least by 2^7 at degree eight. To see this, for b internal factors use divisibility by 2^(a+b−1) of the coefficient in X, losing one factor of two at order eleven, then multiply by 2^(3−b)/4. The same sign works for V, since summing X on any affine plane of v avoiding zero gives a multiple of eight by the affine restriction of F there.

Write U',V' for the signed values. We have |E U'|,|E V'|≤1/2, E(V')²≤64. For rational λ,β and nonnegative c, choose lower bounds on

    D + (U')²/4 − λU' + βV' + c(V')².

On inactive cells take the minimum H over U',V' individually in −1/2+2ℤ with magnitude at most 18, ignoring D. On active cells suppose our bound is a for M=0, b otherwise, plus η whenever P has odd parity, with 0≤η≤28. Then by (2) in cubic8.md,

    J* + n + e + ((136−u)a + ub + 120H − 128(|λ|+|β|) − 16384c + ηp)/28 ≤ 1948/7.   (4)

First take β=c=0, and λ in {0,1/4,3/4,5/4,7/4,−1/4,−3/4,−5/4}. The [check](check_cubic1088.py) takes the minimal a,b on even cells, then the smaller of the improvements on odd cells. The cell calculation simply adjoins one gX value at each v and selects the sign γ by the residue of U. For minimization in (4) use the least e and then the least p respecting their bounds, since η≤28. In particular λ=5/4 gives a=427/16,b=171/16,η=16 and 120H−128|λ|=−5080/16. Thus J*+n+(136−u)/2≤232.

The enumeration for m=3 sorts the seven rows by 2n_R−u_R. The preceding inequality gives an upper bound on their sum, so a branch is discarded if even repeating the next least value for all remaining rows fails. Counts n_R≤n, u_R≤u and u≤136 are imposed. The sole nonzero scalar with n_R=0 is T, allowed at most once. For each triple of components summing to zero the ranks obey the triangle inequalities, including when two are replaced by their sums with T. The counts also obey triangle inequalities, and their three sums are at most 2n and 2u respectively for the two kinds of count. Three rows all having (i,k)=(1,3) cannot sum to zero. Indeed for a rank-two polar α∧β the sum of its four paired coefficients equals the pairing of α,β under the inverse symplectic form. It equals one precisely when adding the polar of T drops rank to six, seen by solving for the kernel of the updated matrix. This sum of coefficients is linear, excluding the proposed triple.

For seven components the check allows all 30 distinct assignments of the seven triples up to a linear change of basis. The polar dimension equals m when no i is zero. Otherwise in the seven-component comparison use just the general lower bounds by maximum rank and by summed weights, and the gain of ten in d when the T polar occurs. No dimension-three row survives. For m≤2 only the following remain.

| Scalar rows | J* floor | n | u | e floor | p+e floor |
|---|---:|---:|---:|---:|---:|
| (4,0,0,136) | 174 | 0 | 136 | 30 | 66 |
| (1,3,28,36), (3,1,28,100), (4,0,0,136) | 186 | 28 | 136 | 10 | 32 |

In the first row M has a single nonzero value on all active cells. In the second, take the two independent components to be T and the rank-two function. The value (1,0) then occurs on 100 active cells. Use the corresponding frequency for V. Now take separate active minima in (4) according as M equals that frequency or is another nonzero label. By a basis change these are the cases M=1 or 2 in bit-mask notation with frequency 1. Use (λ,β,c,η) equal to (0,77/120,11/120,104/15) and (1/4,7/12,1/12,20/3) respectively. The check yields left sides at least 300 and 854/3, both too large. This finishes the single cubic at weight 1088.
