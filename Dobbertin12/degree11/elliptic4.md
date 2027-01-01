# Rank four of weight 1280 reduces to four internal cubic types

Use the notation in [the all-rank bounds](allranks.md). Now T=x₁x₂+x₁+x₂+x₃x₄ has weight 1280. The sixteen indices x split into A₀,A₁ according as T is zero or one. There are six indices in A₀ and ten in A₁, each with seven free coordinates w. Write H for the homogeneous degree-three part of each restriction F(x,w), J(x,w) in w, common to all cells since F,J have only x₁x₂x₃x₄ in degree four and F+J is quadratic.

**Claim.** Up to a linear change in w, the remaining possibilities are

    0,     abc,     a(bc+de),     abc+def.

These are necessary types only. In particular the entire seven-variable support is impossible.

## Cost of the next parity bit

On the ten active cells A₁ put P=(X−2(−1)^F)/8 mod 2. Here |X|≤18, so P=1 implies |X| is six or ten, costing at least 224 in 324−X². Hence the Parseval bound, including the origin separately, gives

    wt(J) + ∑_{x∈A₀}wt(F_x) + 2∑_{x∈A₁}wt(P_x)
        ≤ (45.5·2048−256)/112 < 830.                          (2)

In each active cell P has degree at most six in w. Its coefficients of degrees five and six are determined by H and the quadratic part of F_x. Indeed all integer coefficients of X of order at least five are divisible by sixteen. In the product expansion of the sign of F_x modulo eight the terms of degree at least five therefore come from pairs of distinct monomials of F_x, with union of size at least five, each contributing once to the bit P. No affine term of F_x enters.

Here is a lower bound p on wt(P_x). Write Y for the matrix of evaluations of 1,w₁,…,w₇ on the support of P_x, one row per point. Its Gram matrix G=YᵀY over the binary field is known. The constant norm is zero by degree, and the first moments μ_i are the coefficients on the six variables complementary to i. For i≠j the second moment is μ_i+μ_j plus the coefficient on the five variables complementary to {i,j}. These identities follow by summing each monomial over the cube. Take p=rank G, adding two if all μ_i vanish and rank G>0. In that case the nonzero vector of ones belongs to the column space of Y and is orthogonal to that space. Thus dim col Y≥rank G+1 and the ambient length is at least dim col Y+1, as required.

## Finite cell data

Use the twelve seven-coordinate representatives in the trilinear orbit table. Triples are denoted by the sums of the three corresponding powers of two, starting at one. Modulo the subspace of homogeneous quadratic parts induced by translating H, choose a linear complement in the 21-dimensional space of quadratic parts in w. Write q for the class of a quadratic part. In each of F,J this gives an affine function of x, with common linear part of rank d. An internal translation depending affinely on x in each function puts its quadratic parts into the chosen complement. The coefficients of linear terms in w then have degree at most two in x and the constant term as a function of x retains the quartic x₁x₂x₃x₄. Such translations preserve cell weights. They also preserve the above Gram rank and first-moment vanishing, since the moment matrix changes by invertible congruence.

The accompanying [finite check](check_elliptic4.py) takes the orbit table as input. For each H under consideration it enumerates the quadratic classes and computes the least weight m of H plus the representative plus any affine function of w, and the bound p above. For a class of 2^(4−d) indices with n of them on A₀ this gives a J cost at least 2^(4−d)m when it occurs in J, and F cost at least nm+2(2^(4−d)−n)p when it occurs in F.

For the five representatives

    (35,74,81,100), (38,41,69,70,74), (38,41,74,81),
    (38,41,69,70,74,112), (19,38,41,74,84)

one always has m≥36 and p≥2. Thus (2) fails since 22·36+20·2=832. We exclude three more representatives separately.

For reference, the possible lists of intersection sizes n on the parallel classes are as follows. The script computes them over all independent index forms.

| d | counts on A₀ |
|---|---|
|0|6|
|1|2,4|
|2|0,2,2,2 or 1,1,1,3|
|3|0,0,0,1,1,1,1,2|
|4|ten zeros and six ones|

## H=(76,82,97)

The zero class gives (m,p)=(28,8), and all others have m≥40, p≥4. For d≥2 the J cost alone is at least 4·28+12·40=592, and F adds at least 6·28+20·4=248. For d=1 the J cost is at least 544. The two F classes give at least 128 and 176 respectively by their counts 2 and 4, again impossible.

For d=0 the F cost is at least min(6·28+20·8,6·40+20·4)=320. Unless J has zero class it costs at least 640. In the zero class H=w₇Q, with Q a sum of three pairs. A linear coefficient outside the w₇ direction is active on at least four indices if nonzero, and at each such index the weight is at least 60 by the finite check. Otherwise on every index with constant term one the weight is at least 92, since H and H+w₇ have weights 28 and 36. At least one such index exists by the quartic. In either case J costs at least 16·28+64=512, giving a total of at least 832.

## H=(35,76,81)

The pair (m,p) dominates one of (32,6), (36,4), (44,2) coordinatewise. There is only one class with m=32, precisely eight with m=36, and otherwise m≥40. For d=0,…,4 the F cost is at least 296,288,276,264,232 respectively by the index counts, minimizing separately in each class. At d=1,…,4 the J cost is at least 544,560,568,600 respectively by the multiplicities of m. In each case the sum exceeds (2). At d=0 the only J class to check is the one of minimum 32. At least one index has constant term one, which costs at least 56 on that class by the check. This gives J cost at least 536, again enough.

## H=(35,70,73)

Write L for the set of classes of minimum 32 and R for the set with p=0. The following properties are checked by the script.

* L consists of seven affinely independent classes, all with p≥4. Every other class has m≥40. On R one has m≥48, and off R one has p≥4.
* R is an affine three-flat. No difference of distinct members of L is a difference of members of R. The affine span of any four members of L meets R at most once.
* On L there is a choice of minimizing internal linear corrections depending linearly on the class (in the script the correction is w₆ times bit 14 of the class label, numbering bits from zero). With this correction the weight at constant zero is 32, and every other linear correction has weight between 48 and 80 before adding the constant. Thus a change in either linear or constant correction costs at least sixteen extra. A change in the constant alone costs 64.

Let S be the preimage of R under the F class map, either empty or an affine flat. The total F cost is at least

    272 + 16|S∩A₀|−8|S∩A₁|,

and another eight for each A₀ point outside S whose F class is outside L. The displayed bound is at least 240 by the index table, and at least 256 unless S is a plane disjoint from A₀.

For d=0,1 the bound is at least 256. If any J class is outside L then J costs at least 576. Otherwise subtract the minimizing linear corrections of L from the J coefficient vector to measure its discrepancies. A nonzero discrepancy occurs on at least four points since its degree is at most two. If there is none, the quartic constant term still changes the weight on at least one point. Either way J again costs at least 576.

For d=4 at most five J classes belong to L by affine independence, so J costs at least 600, impossible.

We use one observation about parallel images. If an affine d-flat contains d+1 members of L, no distinct parallel flat can contain two. Otherwise their difference lies in the span of differences of the first d+1 members, contrary to affine independence.

For d=3 at most four J classes can belong to L. With at most three one gets at least 592 from J, so there must be four giving at least 576. This forces S to be a plane disjoint from A₀. The five distinct F classes seen on A₀ then include at least four members of L, since two points outside L would give another sixteen. The two class images are parallel affine three-flats, each containing four members of L, so they are equal. But now S of size four gives two distinct R points in this affine span, impossible.

For d=2 at most three J classes can belong to L. If there are at most two then J costs at least 576, so S is again a plane disjoint from A₀. The other three F classes occur twice each on A₀, hence all three must be in L or there would be another sixteen. Their affine plane is the J image too, since this image must have at least two members in L to keep the J cost below 608. This contradicts there being at most two. If there are three J classes in L and the fourth is in R then J costs at least 576, so the same argument forces equality of the two images. In this case any change from the minimizing linear or constant corrections on those three J classes would cost sixteen, impossible. Hence the linear discrepancies vanish on twelve points, so are constant on the other four (each coordinate has degree at most two, and a weight-four support is the full remaining class). The constant correction has odd weight, supported in those four points. Since the internal polynomials there are identical up to that constant, the mixture of both signs costs at least 2·48+128=224 rather than the 4·48=192 credited in the bound. This is impossible.

Finally suppose there are three J classes in L and the fourth lies outside R. Then the J cost is at least 544, and in fact at least 560. Otherwise all three L classes would have the minimizing corrections, giving exactly the same constant linear correction and a mixture of signs on the fourth class by the preceding reasoning. The mixture costs at least 2·40+128=208 rather than 4·40=160. For F we claim a cost of at least 272. This is immediate if S is empty. Otherwise the F image is a different coset of the same plane, hence contains at most one member of L. It meets R only once since each nonzero direction in the plane is a difference of two members of L. If S misses A₀, four of the six A₀ points outside S must therefore also be outside L, giving 240+32. If S meets A₀ then its size-four class meets in one, two or three points, so the lower bound is already at least 264. If it meets in one point, at least two further points are outside both sets (at most three points per class on A₀), giving sixteen more. If it meets in two or three points, the bound already exceeds 272. This finishes the exclusion.
