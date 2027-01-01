# Rank six, balanced case, cubic on the four free bits

Let T be balanced of polar rank six, so T=Q(x)+z with Q a sum of three pairs in six bits. Take v a triple and u a single bit in the remaining four coordinates. Assume the common cubic of F and J on these four coordinates is nonzero. We prove a contradiction.

Write y=(x,z,u) and use a size measure |S|=64 Pr[S], over all eleven bits or just y. Put I=[T=0], j=|J|, h=|IF|, ρ=E[rZ]. In the [normalizations](allranks.md), set D(y) equal to the mean of 324−X² over v at an active y (T=1), and zero elsewhere. Then

    7(j+h)/4 + 1/8 + E D + 2(4−ρ) ≤ 41.                         (1)

This retains the origin contribution. In particular j+h<23.36.

## Reduction to scalar corrections

Choose v giving a nonzero cubic coefficient. Translate v separately in the two polynomials by affine maps of y, differing by a constant, to absorb the three quadratic terms on v. With δ the indicator of v=0 this gives

    J=δ(v)+L(y)·v+B(y),     F=δ(v)+M(y)·v+A(y).

Both A and B have the same quartic part C, the divided square of Q. The vector maps L and M are quadratic or lower, with common degree-two part. Put l=|L≠0|, n=|I=1,M≠0|, d=|B+[L≠0]|, b=|L=0,B=1|, e=|I(A+[M≠0])|. The two weights give

    j=8+(l+d+2b)/4,    h≥4+(n+e)/4,    l+d+2b+n+e<45.44.         (2)

Indeed when L=0 the two weights are 1/8,7/8. Otherwise they are 5/8,3/8 in order of the constant. The same applies to M.

Here are weight facts we use repeatedly.

* If [L≠0] has degree at most three then d≥8 by the six-bit support calculation of [radical6.md](radical6.md) on every section of fixed z,u. That calculation also gives b≥2 if L is supported in a hyperplane, and b≥3 for an affine six-flat. For the last assertion section that flat according to the dimension of its projection to z,u. If the projection is not full, at least half the sections are empty. If the two equations of the flat involve z or u then b≥4, by choosing a linear complement to the radical on which one equation is constant, so half of the parallel sections miss it. Such complements retain C. If [M≠0] has degree at most three, e≥1 since I(A+[M≠0]) has full x coefficient one on every section.
* If [L≠0] has quartic part decomposable or zero, d≥6. On every x section, the six-coordinate moment matrix of B+[L≠0] has rank at least 6−2=4, as a decomposable quartic contributes rank at most two. The constant evaluation vector is in the radical of the Gram matrix and the coordinate span together with that constant consequently needs at least six support points. If its quartic part has a linear factor then d≥4, since C has no linear factor and the degree-four minimum applies on y.
* For a scalar component R of M of polar rank 2i write n_R=|IR| and q_R=|TR|. If T+R has rank 2k then

      n_R+q_R ∈ {32,32±32/2^i},     q_R−n_R ∈ {0,±32/2^k}.

  Here i+k≥3, |i−k|≤3, and equality i+k=3 forces one of these two signs to have zero bias, since the two polar images then lie inside that of T, and T is balanced. Thus a nonzero affine R has n_R≥14. For i=1,2,3,4 the lower bounds are 6,8,6,7 except for R=T. When i=1 and n_R<8 the polar plane must involve z. Indeed a weight-16 component supported on forms independent of z has n_R=8, and a component of weight at least 32 already has n_R≥12.
* A quadratic vanishing wherever a quadratic of rank at least six vanishes is zero or that quadratic. Use the Walsh identity: if R vanishes on S=0 then W_R+W_{R+S}=1+W_S for normalized biases. Unless one of R or R+S is zero, the sum on the left is at most 3/4 by rank subadditivity, while the right side is at least 7/8.

Let r be the dimension of the common quadratic part, i.e. the span of its component polars. For r independent components, summing the sizes of all nonzero scalar combinations and dividing by 2^(r−1) gives the size of their joint nonzero set. This applies also with the factor I. Thus for lower bounds on l+n we can sum over the 2^r−1 polar classes, using respective costs at least 22,32,34,37 for ranks 2,4,6,8, except for R=T where we use 28.

If r≥1 and a nonzero affine component of L occurs, then l≥32. An affine constant one or two independent affine components already exceed the budget. If any other component is nonzero on the affine zero half then l≥40 by degree on that half. For r≥2 we have n≥6, and for r=1 we also have n≥6 unless M has a component T, in which case l≥44 by summing the weights 32,28,28 and halving. Otherwise L is supported on the one half and [L≠0] is its indicator, so l+d+2b≥44. This excludes affine components of L for r≥1. Here and below a component means any linear combination.

### Three independent polars

If T occurs as a component of M, the other six classes pair by it, giving l+n≥(28+3·54)/4. Otherwise at least five classes have rank two by the cost sum. If any rank exceeds two, at least two do, since the divided square of the matrix is quadratic in the class bits, vanishes exactly in ranks at most two, and cannot be supported at a single point. Thus five have rank two and two have higher rank. The five minimum rank-two classes span, and every one has L weight 16 or else the cost sum exceeds (2). Choose rank-two α,β with sum of higher rank. Such a pair exists by taking a basis of three low classes and using the quadratic identity. Of the four remaining classes outside their span, choose γ so γ,γ+α,γ+β all have rank two. The plane of γ intersects both disjoint planes of α and β, and thus lies in their four-space. Since every minimal L component is supported by its two forms, L uses only four forms. Hence d≥6, contradicting l+n≥43.5.

If all seven have rank two, the planes have either a common line or a common three-space. This follows by taking two intersecting planes. A third avoiding their common line must lie in their sum, and any further plane meeting all three must then lie there too. By the budget at most one component has weight above 16. In the three-space case the six or more minimum components force L to depend only on that space, giving d≥8 against l+n≥38.5. In the common-line case write the polars as a times w, with w ranging over a complementary three-space. The affine correction on every minimum row lies in the span of a,w. Thus this holds for all rows, since the correction is linear in w and its projection modulo a acts as a scalar on at least six nonzero w. A nonscalar map cannot have six such eigenvectors, by counting its zero and one eigenspaces. Consequently L uses four forms, giving d≥6. One nonminimal row would give l+n≥42.5, so all attain 16. Each minimum row is supported on a fixed half of a (the scalar above is common), so b≥2 and this too fails.

### Two independent polars

If a component is T, the other two have ranks summing to at least six. Only ranks 2 and 4 or 2 and 6 can fit (2). In either case d≥4 since the quartic of [L≠0] is the product of the two component polars and has a factor. In the 2 and 4 case both are supported in the polar image of T by rank additivity, so both M counts on I are at least eight since the two components agree there. Hence l+n≥42 in both cases.

Otherwise summing the costs and imposing the rank triangle inequalities leaves the sorted triples 222, 224, 244, 246, 266. The last three have l+n≥43 and d≥4. In 224 we have l+n≥38 and d≥6. If both rank-two M counts are at least eight the lower bound increases to 40 and suffices. Otherwise one of their polar planes involves z. Choose a complement on which one of its forms vanishes. On every parallel section [L≠0] now has degree at most three and d≥8, again sufficient.

In 222 we have l+n≥33 and d≥8 since the two polars share a factor. If any L component has weight above 16 then l+n≥41. Otherwise two weight-16 affine flats meet in an eight-unit flat by the union count, so their union lies in a hyperplane and b≥2. If M has a nonzero affine component n≥14 and the bound suffices. Otherwise [M≠0] has degree at most three, e≥1 and the total is at least 46.

### At most one independent polar

If r=0 then j≥14 by the bound on B when L vanishes, and by l≥32 otherwise. Two independent affine components of M give n≥21, contradicting (1). For r=1 we already know L has just one independent component. If the common half-rank is i=1,2,3,4, respectively, the bounds on l,d,b give

    j≥15.5, 16, 17, 17.5,

respectively. Only the first bound needs b≥3 in the weight-16 case.

Suppose r=1 and M has a nonzero affine component c. Two such independent components are impossible. Now n≥14 and e≥1, since [M≠0] has degree at most three. This excludes j≥16 and also n≥15. For the remaining possibility i=1, n=14, the rank-two component of M vanishes throughout c=0,T=0. Here c involves z by the count 14. On c=0 the restriction of T still has rank six, so the component vanishes on c=0 by the quadratic vanishing fact. Therefore the polar plane involves z, giving b≥4 and j≥16 as well.

## The scalar frequency comparison

We have F=δ(v)+R(y)v₁+A(y), allowing R=0. Use the same affine coordinates for X. The normalized Walsh coefficients of X still have magnitudes zero or one half. The original r sign used for ρ is independent of v. Define

    U(y)=mean_v X,   V(y)=mean_v (−1)^{v₁} X.

The function 2U has odd integer values, since ∑_v X/4 is odd by the definition of F and the cubic. It is a signed character modulo four. Indeed in its integer polynomial each coefficient of order a≥2 is divisible by four. A term of X involving b of the three v variables contributes a multiple of 2^(a+b−1)·2^(3−b)/4=2^a by the integer Walsh expansion, with the very top degree allowing a factor of two less, still sufficient. Linear coefficients are even. Fix a signed character γ making 2γU equal to −1 modulo four and put u=γU, v'=γV. We have

    E u² ≤64−4ρ,   E (v')² ≤64,
    E[T u], E[T v'] ≤9/4,
    E[T (u−v')(−1)^R] ≤ (2^i+2^k)/2.

The first line uses Parseval over the 256 y frequencies, since r has 64 coefficients of magnitude 1/8 and a nonzero Z coefficient there precludes an X coefficient. The others follow by Fourier absolute sums for T and T(−1)^R. Here i,k are the half-ranks of R,R+T.

At active y the eight entries of X have the form

    (−1)^{A+δ(v)+R v₁} H_v,    H_v ∈ {18,10,2,−6,−14}.

Thus the triple (8u,8v',8D) can be computed by setting A=0 and multiplying the first two sums by the unique sign giving 8u≡12 modulo sixteen. The set is invariant under swapping u,v' and replacing R by 1+R. Indeed the uncorrected sums are swapped by multiplying X by (−1)^{v₁}, and both have the same residue modulo sixteen since four entries congruent to 2 modulo eight sum to a multiple of eight.

The [integer calculation](check_v.py) accumulates the possible sums by adjoining one H at a time. For each of five choices c,g,k' (shown scaled by 1000 in the script), let m_R be the minimum for fixed R of

    D + c u + g u² + k' (u−v')(−1)^R.

All multipliers are nonnegative with g≤1/2. Thus the last two terms on the left of (1) together are at least

    ((32−q_R)m₀+q_R m₁)/64 − 9c/4 − 48g − k'(2^i+2^k)/2.

The swapped estimate exchanges the two minima and replaces 48 by 64. For every possible pair of ranks and counts in the earlier weight facts, the largest of these bounds, with j as above and h≥4+(n_R+1)/4, contradicts (1). The smallest excess is 8339/32000. This proves that the common cubic on the four free bits is zero.
