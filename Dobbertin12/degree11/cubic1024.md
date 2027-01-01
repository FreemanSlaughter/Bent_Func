# Weight 1024, a reduction for a single radical cubic

**Update.** The 40 profiles below are now excluded by the [scalar argument](scalar8.md), [two-label tests](span8.md) and [three-polar bounds](three.md).

Use the [single cubic normalization](cubic8.md). Here v=(w,z) with two bits w, T=q(x)+z, and q has nonsingular polar. Write

    F=[v=0]+M·w+Hz+A,       J=[v=0]+L·v+B.

The quadratic parts of (M,H) and L coincide componentwise. Let t be the weight of q on eight bits. Write ν=[M≠0], n=wt(qν), u=wt((1+q)ν), m=dimension of the span of the two M components as functions.

**The common polar span of the three labels has dimension at least two.** The calculation below reduces the case to 40 profiles of M, counting both choices of t. A profile retains only half-ranks and counts on the two sides of q. Many polynomials can share one profile.

## Signed internal coefficients

Use D for the mean over v of 324−X² on active points and 256−X² on inactive points, including the origin. Let Y₀,Y₁ be the means over w on the two z sections. Put U=(Y₀+Y₁)/2, V=(Y₀−Y₁)/2. Then

    J* + Σ_x (D+V²/4)/28 ≤ 320,      E U² ≤ 64.

In fact the [basic estimate](allranks.md) gives 112 wt(J)/2048 + E D + 2(8−ρ) ≤ 49. The disjoint-spectrum argument of [the nonbalanced case](cubic8.md) applies to V since the T sign occupies its frequencies, giving 2(8−ρ)≥E V²/4. The U bound follows by summing 256 squared coefficients at most 1/4.

Choose an affine bit ℓ with γ=(−1)^ℓ so that a=γY₀, b=γY₁ satisfy a+b=−1 modulo four, as in [the signed calculation](cubic1088.md). The sum is odd since T has weight four in v and F has odd weight. Here b is even since on z=1 the restriction of F is affine in w. Also Q=[a=−1 mod 4]+q is a quadratic bit or lower. Indeed the bracket is 1+Y₁/2 modulo two. In Y₁/2=Σ_w X/8 the coefficient of an index monomial of degree i≥3 is even. An X term with j w factors contributes a multiple of 2^(i+j−1) times 2^(2−j)/8 by integer coefficient divisibility on the section.

Let p be the parity over the four active positions of (X−2g)/8 where g=(−1)^F. Then

    p=Q+ν              on q=0,
    p=Q+1+ν+A+ℓ        on q=1.

On q=0 reduce Y₁/2 modulo two using that the active sign mean is zero for a nonzero label and ±1 otherwise. On q=1 the active g mean is (−1)^(A+ν)/2, so a=(−1)^(ℓ+A+ν)+2p modulo four. Define the five counts

    p₀=wt_{q=0}(p), p₁=wt_{q=1}(p), e=wt_{q=1}(Q+ν),
    d₀=wt_{q=0}(A+ν), n₀=wt_{q=1,M=0}(A+H).

Thus e+p₀=wt(Q+ν). By the [degree-six Gram bound](../spectral/zero.md), p₁+e and d₀+p₀ are at least ten. When m≤1 each of p₁,d₀ is at least ten. Also d₀≥10 if u=256−t and n₀≥10 if n=0.

For m=1 with M of half-rank three, M+q of half-rank one and n≤36, take n₀≥3. The quadratic weight formulas force M+q of weight 192, the complement of a six-flat indicator. Its two defining forms span a symplectic pair by rank additivity. On each of the three other parallel six-flats the restriction of q has rank six. There q(A+H) has top the full six-fold product, giving at least one point with q=1 and M=0. The same applies if m=2 with one component of polar q and another of half-ranks (1,3) and n≤36. Indeed the first must equal 1+q on account of its small q=1 count, and the second must weigh 64 by the quadratic weight formulas.

## Quartic comparison

Let C be the divided square of q and write P,R for the quadratic parts of the components of M. Then

    p₁+d₀ = wt(A+ν+q(Q+1+ℓ))

has quartic part C+PR+qQ, where only quadratic parts enter this exterior product. Adding Q+ν gives p₁+d₀+e+p₀≥f(i,k) for the half-ranks of Q and Q+q, with f as in [the weight-1088 argument](cubic1088.md). Use the [pencil calculation](pencil8.md) for the quartic itself, with the following refinements.

* If qPR=0 the weight is at least 30 by the no-linear-factor argument for qC. This covers m≤1, a polar combination equal to zero or q, and two of the three polars differing from q by rank-two forms whose sum has rank two. In the last case the two rank-two forms have intersecting planes.
* If any of P,R,P+R or its sum with q has rank two then the quartic cannot vanish, since qPR has a linear factor whereas qC does not. If the quartic vanishes we also have p₀≥10, since (1+q)(Q+ν) has top qC.
* When Q agrees in polar with a combination of M up to addition of q, absorb that combination by shifting two of the three polars by q. For example P(R+q)=PR+qP shifts R and P+R. If one of the three resulting polars has rank two, use it as a factor of the product and fix one of its two linear factors. On both seven-flats only C remains as quartic top, giving at least 16 per flat by splitting into six-dimensional rank-six sections.

## Lower bounds for J*

Use [the low weight table](quartic8.md) and the bounds and notation l,d,b of [the weight-1088 calculation](cubic1088.md), so J*=l+d+2b. The b in this subsection is a count. There are three possibilities for the dimension of the **full** polar span of (M,H).

* With no polar use 138. With one nonzero polar use 158,166,174 for maximum rank at most four, six, eight respectively, and 186 if the polar equals that of q. For a single label S as a function, J*=2 wt(B+S)+wt(B). By the table a pair containing a 46 has the other weight at least 66, and without a 46 both weights are at least 54. The other bounds follow from wt(S)+46 plus twice the discrepancy on S=0 as before. An additional independent affine component gives J*≥174 by its own weight plus 46, and in the q case l≥184 and d≥10.
* For full dimension two use 170, improved to 174 except in the rank pattern (2,2,4). Use 178 if any rank is at least six except in (2,4,6), and 186 if a polar equals that of q. For two independent functions this follows from the table since a sum 170 requires 54+58+58. With an additional affine component the bounds in the preceding proof apply. To see the low-rank detail, a constant-one component gives l=256. Otherwise the affine component contributes a half-space. For two labels of distinct polars and a nonconstant affine component, their restrictions on the opposite seven-flat have union at least half the sum of the three restricted minimum weights. A rank-four combination restricts to rank at least two. If both independent polars restrict nontrivially and remain distinct then l≥128+48=176. Otherwise some nonzero polar must have the affine direction as a linear factor. On that seven-flat the quartic part of B+μ is then just C, giving d≥16. If any restricted component is nonzero then l≥160 by the seven-variable quadratic minimum. Otherwise l=128 and b≥16 as well.
* In full dimension three use the seven half-ranks and the bounds for this dimension in the weight-1088 calculation. If q occurs and there are at least two ranks at least six use 174. Indeed below 174 the corresponding B+S weights are at most 50 and 58, impossible by the table. Likewise at ranks eight and at least six with sum of rank at least six use 178, since at most 54 and 62 force difference of rank at most four.

Here is a joint refinement in full dimension three. Sum the seven minimum weights and divide by four to bound l. Try every subset of rank-two components that weigh more than 64, charging 16 extra in l for each. For a pair of remaining rank-two components their simultaneous zero set has at least nine mismatches in d if their sum has rank four, as in the preceding proof. If their sum has rank two and minimum weight, the lower bound is 16 there. If the sum has rank two and larger weight, the two defining planes share a line with opposite prescribed levels, and the simultaneous zero set contains two disjoint six-flats, giving at least eight.

This simultaneous zero set consists of L=0 and one nonzero label. Store the bound against that label. Adding the three largest such bounds gives a lower bound on d+2b since L=0 is counted at most three times. One may also add four to the largest alone since on one of that pair’s components equal to one the mismatch with B weighs at least four and is disjoint from the corresponding simultaneous zeros. Take at least four for d and ten if q occurs. Minimize over the choices and round J* up to 2 modulo four.

## Cell inequalities

The [price generator](check_cubic1024.py) uses integer arithmetic with unit 1600 per unit of D. Given q and the flag ν, enumerate the four active gX values independently from 18,10,2,−6,−14. Odd parity counts the values 10,−6 modulo two. On each inactive position enumerate X in {−12,−4,4,12} for F=1 and {−16,−8,0,8,16} otherwise. Use M=0 or the first coordinate. For q=0 the inactive constant bit A equals ν plus the flag counted by d₀. For q=1 the inactive constant bit A+H is counted by n₀ when M vanishes and is free otherwise. In forming the two signed means we may omit the active overall sign, because changing both signs preserves the inactive choices and the orientation then determines γ.

Put U'=γU and V'=γV. Each quantity in the following list has nonnegative mean by the Fourier bounds and the U estimate.

    64−(U')²,  1/2−U', 1/2−V', 1/2+U', 1/2+V'.

Start with D+(V')²/4, reserving the second column for the fixed price 1/4. Subtract the prices in columns one and three through six on the listed quantities, then subtract prices for the five count flags in order p₁,n₀,d₀,p₀,e. On q=1 the e flag is one exactly when [a=−1 mod 4] equals ν. The unused tenth column is zero. Taking the four minima by q,ν gives the generated bounds after adding back the counts. The prices are trial constants in hundredths. Each bound follows by enumeration independent of how the constants were chosen.

### Additional test for a scalar M

Suppose m=1, e+p₀=0 and H belongs to the polar span of M modulo affine terms. We may take M in the first coordinate and H affine by adding z to that coordinate if necessary. Let δ=H+ℓ be affine. On q=1 the active signed constant bit A+ℓ equals p+1 and the inactive constant bit is p+1+δ. On q=0 the active signed constant bit is ν+d₀(x)+δ and the inactive constant bit is ν+d₀(x), where d₀(x) denotes the discrepancy flag there.

For each of the four w frequencies let Yⱼ now denote the corresponding normalized coefficient at z=j. For any affine sign η,

    |Σ_x ηY₀| + |Σ_x ηY₁| ≤ 256.

Indeed at a given x frequency the two section coefficients are the sum and difference of two Fourier coefficients of X of magnitude at most 1/2. In addition, if i,k are the half-ranks of M,M+q,

    |Σ_{q=0} η(−1)^ν Y₁| + |Σ_{q=1} η(−1)^ν Y₀| ≤ 128(2^i+2^k).

In Fourier space the two signed masks on the left are half the sum and difference of the transforms of η times the signs of M and M+q. The sum over frequencies of their pointwise maximum magnitude is at most half the sum of the two Fourier absolute sums, as claimed.

The first generated row uses both tests with η=γ and γ times the sign of δ. It enumerates the same cells retaining all four w coefficients. For each of the four tests in the displayed order, first the two full tests then the two restricted tests, add the two section coefficients times the corresponding prices for each frequency, in the order z=1,0. Subtract the larger absolute price times the test bound for each pair. The first three prices instead multiply n₀,p₁,d₀ with their stated signs, so we add back the corresponding charges. This gives another lower bound after minimizing with δ unrestricted at each point.

## Enumeration and output

Run the [profile check](check_cubic1024.cpp) with the [pencil header](pencil.hpp) as follows.

    c++ -std=c++17 -O3 check_cubic1024.cpp -o screen
    python3 check_cubic1024.py | ./screen

A scalar row for R records the half-ranks i,k of R,R+q and the counts u_R,n_R on q=0,1. Enumerate the quadratic weights of both R and R+q, using u_R+n_R and u_R+t−n_R respectively. Full rank forbids zero bias. If the half-ranks sum to four, the two polar images split the space. When both biases are nonzero their sign product is that of q. The same reasoning applies to any three forms summing to q with total half-rank four.

For m=2 sort the three nonzero scalar components as functions. Impose count triangles and perimeter at most twice the side size. On ranks the triangle tests use either the three i values or one i and two k values, since these are the combinations summing to zero in polar. For any such triple, if the ranks of two sum to the rank of their sum, their polar images meet trivially. If both signs have nonzero mean, each depends only on the coordinates from its polar image, so their product mean is the product of their means. Use linearity of the symplectic trace when determined, taking i modulo two at i+k=4 by symplectic splitting, and zero at (1,4),(4,1) by the rank-two update as in the weight-1088 comparison. For full polar dimension three try all four further nonzero half-ranks outside this span subject to the rank triangles.

Enumerate also the rows Q+R for all R in the M span, including zero, with the same triple tests. The count of Q=1 at each individual M value follows by character inversion. For a side of q and value v it is

    2^(−m) Σ_c (−1)^(c·v) (wt_side(Q+c·M)−wt_side(c·M)).

Require it to lie between zero and the count of M=v. Thus e and p₀ on their respective sides equal twice the mean of the weights of Q+R minus the weight of Q. For partial rows lower-bound each by the difference in weights of Q+R and ν+R in absolute value. Apply the cell inequalities with the count bounds above. If a joint lower bound for p₁+d₀ exceeds the sum of their separate lower bounds, charge the excess at the smaller price.

The output columns are t,m,n,u and the sorted rows printed as ik.u_R.n_R. The number of profiles drops as follows.

| t | m | Before cell tests | After preliminary tests | Remaining |
|---:|---:|---:|---:|---:|
| 120 | 0 | 1 | 0 | 0 |
| 120 | 1 | 95 | 9 | 2 |
| 120 | 2 | 68075 | 2191 | 11 |
| 136 | 0 | 1 | 0 | 0 |
| 136 | 1 | 95 | 11 | 5 |
| 136 | 2 | 68075 | 1692 | 22 |

Every surviving two-component profile has two independent polars. For one component the check also verifies e=p₀=0 and a nonzero polar. The additional scalar test rules out H in its span and the remaining rows use the two-polar bounds for J*. The remaining profiles are necessary conditions only.
