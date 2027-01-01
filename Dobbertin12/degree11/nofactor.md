# The rank-two cubic J cannot have an affine factor

We retain the notation of [factor11.md](factor11.md) and [minimum11.md](minimum11.md). Combine the results there with [the four-cell restriction](quadraticcells.md). Write T=x+y+xy. Assume J is supported in an affine hyperplane. Its defining coordinate t must be independent of x,y since the restriction of J to every index cell is cubic. Put Vᵢ={t=i}, taking the sign so J vanishes on V₀. Thus J=tQ on ten other coordinates and both restrictions Fᵢ of F to Vᵢ are quadratic. The polar forms of F₀,F₁ sum to the polar form of Q, because F+J is quadratic. On the common eight-dimensional direction U=ker(x,y,t) this sum is nonzero, again by the four-cell result.

Write w=wt(J). By the earlier bounds 384≤w≤512, so the possibilities are

    384, 448, 480, 496, 512.

The first two require Q of positive bias and polar rank four or six, respectively. We exclude all five cases. The finite check is [check_nofactor.py](check_nofactor.py), which imports the profile and excess functions from the earlier verifier.

## Defects and profiles

Write P,R,D as in minimum11.md. Let hᵢ be the weight of D on Vᵢ, and aᵢ that of P off D there. Let b be the weight of R on V₀ and c its weight on V₁ off Q. On each ten-flat P,R have degree at most four by integer expansion, since F,J restrict to quadratics. In particular b is divisible by four and c is even, the latter by summing (1+Q)R. The divisibility of b follows by expanding the integer lift of a quartic on ten bits; a product of k monomials covers at most 4k variables and has coefficient divisible by 2^(k−1). Each aᵢ is even by summing the relevant polynomials on the eight-bit cells (there D equals either 0 or F).

Put D₀=128d₀ and D₁=128d₁. We have

    D₀ ≥ 7(h₀+h₁)+12(a₀+a₁)+16,       D₁ ≥ 7w+12(b+c).             (1)

In particular b<384, since h₀+h₁≥64 by the cubic restriction, and d₀+d₁≤72√(3/4)−2<60.625 by Cauchy and the peak bound. Also D₁ is a multiple of 64. Indeed the Fourier mask of X has size M=1028+D₁/32−8ρ. It is even since X(0)=0. The number ρ is a multiple of 1/4, by the normalized Fourier coefficients of r and Z.

Use the fourteen profiles in factor11.md. The first test there, run with w=384 and allowing all b, leaves eleven unordered pairs. The following are the only profile numbers needed, using the zero-based order of rows() in the verifier. The column B gives the polar half-rank on U. The last column gives Lᵢ, the average of the two quartic bounds W on Vᵢ for the ranks of Fᵢ and Fᵢ+T.

| profile | half-ranks on Vᵢ | intersection type | B | minimum hᵢ | Lᵢ |
|---:|---|---|---:|---:|---:|
|7|3,3|half|2|96|128|
|9|4,4|full|2|96|184|
|10|4,4|half|3|112|184|
|11|3,4|unequal ranks|3|112|156|
|12|5,5|full|3|112|232|
|13|4,5|unequal ranks|4|120|208|

Indeed the maximum absolute Walsh coefficient of the signed indicator on T=0, calculated in factor11.md, is 256/2^B since there it is a quadratic sign on eight bits. This determines B as well as the minimum hᵢ.

As in factor11.md, translating V₀ of the odd half onto either Vᵢ gives

    (1−b/512)(aᵢ+hᵢ/2) + b ≥ Lᵢ.                                 (2)

Replace hᵢ by its minimum Hᵢ and aᵢ by vᵢ=aᵢ+(hᵢ−Hᵢ)/2. This keeps (2) unchanged. The first lower bound in (1) now uses Hᵢ,vᵢ and an extra term (h₀−H₀)+(h₁−H₁), normally discarded. Each vᵢ is even.

## Quartic terms on the eight-bit cells

In the common eight-bit coordinates, let A be the degree-four part of R on any cell of V₀. On the three active cells of Vᵢ the degree-four part of P is

    A + C(Bᵢ),

where Bᵢ now denotes the polar form on U and C its divided square. These identities follow from [the cell expansion](quadraticcells.md), which applies here with eight internal variables. Specifically, order-four coefficients of X/8 and Z/8 agree modulo two and are constant on parallel cells. Lifting F contributes its divided square, while lifting J on V₀ contributes zero.

If the displayed top is nonzero we take a lower bound of 48 for vᵢ, since each active cell contributes at least 16. Otherwise take zero, but then b≥4m(Bᵢ), where m is 16,32,46 for half-ranks 2,3,4 by the quartic bounds on the four parallel cells. Both tops can vanish only if both Bᵢ have rank four. Indeed rank four, six and eight give distinct norms, and for ranks at least six the divided square is injective by [the inverse-form argument](../spectral/cubic.md). The forms B₀,B₁ differ.

In either case a strict increase over the stated lower bound 48 or 0 is at least four. For active cells use the degree-four weight gap from 16 to 24. In the inactive cell P(1+F) has degree at most six and thus positive weight at least four. Increasing hᵢ above its minimum also adds at least four to vᵢ.

## Extra zero flats of Q

For a subspace of the ten-bit coordinates let restriction mean restriction of the polar forms. Suppose an affine coset of a direction E on V₁ lies in Q=0. Let z be the fraction of this coset on which R is one. Let K be 1024 times the mean of the two lower bounds on the relative weight of the divided-square quartics for Fᵢ and Fᵢ+T restricted to E. We obtain

    (1−2z)(vᵢ+Hᵢ/2) + 1024 z ≥ K.                                 (3)

Indeed translate the chosen coset in the odd half onto each parallel coset of Vᵢ, averaging the translations within E. As in the proof of (2), restore the signs with the character r(a)r(a+shift). The two parity sums differing by the indicator of D have divided-square tops on the translated coset. The normalization toggles at most the xy quadratic, which interchanges the two bounds. Outside D the mean contribution is z or 1−z according to P, and on D it is 1/2. Sum over the parallel cosets. This proves (3). If z=0 then vᵢ+Hᵢ/2≥K.

Here are details of the directions and rank estimates used in (3). For an alternating form let its support be the image of the associated linear map into the dual space. If Q has rank 2k and positive bias, use any k-dimensional isotropic subspace L of its support for the inverse symplectic form. The direction E annihilating L has Q constant on a unique coset, and there Q=0. Indeed E contains the radical, and modulo that radical it is maximal isotropic. Translation between its cosets runs through every linear correction to the restriction once, so one coset is constant, with value determined by the positive bias.

For any polar form of rank 2j and support S, restricting to E drops its rank by at most 2 dim(L∩S). This follows by first imposing the independent conditions outside S, which leave the projection onto the nonsingular quotient surjective, and then the remaining hyperplane conditions. The relative quartic lower bounds multiplied by 1024 are 0,0,64,128,184 for restricted half-rank 0 through 4. The bounds apply in all these dimensions by taking parallel nonsingular sections.

For w=384 we have k=2. There are 15 choices of L in a symplectic four-space. Each line lies on three, so a proper subspace contains at most three such L (a hyperplane contains just the three through its radical). Every point of Q=0 belongs to six of the selected cosets. On the four-dimensional quotient, translating that point to the origin gives a hyperbolic quadratic with nine nonzero zeros, each lying in two totally singular planes, and each plane contains three nonzero points. For a direct count for a fixed nonzero zero, extend it to a hyperbolic pair, whose orthogonal complement is a hyperbolic plane with two nonzero zeros.

On each selected coset a positive count of R is at least 16 and, if larger, at least 24. The sum of these counts is 6c. Consequently whenever at least nine choices give K≥m, we have

    c<24   ⇒   vᵢ+Hᵢ/2 ≥ m,

since at least one of the nine then has z=0. With twelve choices the same holds for c<32. With no further rank information, both ranks drop by at most four, giving m=0,64,64,32,128,96 for profiles 7,9,10,11,12,13 respectively.

### Improving the ranks by comparing the two supports

Whenever the support of Q is not contained in S, at most three choices of L lie in S. Outside those choices the corresponding rank drops by at most two. For either of the forms Fᵢ,Fᵢ+T the support of Q is contained in its support precisely when the corresponding form on the other V has support contained there, by taking the sum. The ranks here refer to polars.

For profiles 9,10,11 the dimensions of the projections of the polar supports to U* are respectively 6,7,6 for both forms in each profile. To see this, split off the nonsingular quadratic part on U. If the two index bits couple to the radical by a map of rank e, the projection dimension is 2B+e and the total rank is 2B+2e plus the rank on the 2−e remaining index bits. When e=0 the two forms differing by T have different ranks. This gives the asserted dimensions. In profile 9 the two supports coincide, since their common projection has dimension six and each support has dimension eight.

* For profiles 9 and 10 together, neither side's rank-eight supports can contain the corresponding rank-eight supports of the other. Thus on each side at least nine choices of L give K≥128, and on side 9 at least twelve choices do.
* For profiles 10 and 11 together, both supports on side 11 miss part of the support of Q by the projection dimensions. On side 10 the support opposite the rank-eight form on side 11 also misses part of it. Thus on each side at least nine choices give K≥96, averaging 128 and 64.
* For two copies of profile 10 with different projected support spaces, at least nine choices on each side give K≥128.

In the first and last situations there is also the bound

    c<40   ⇒   vᵢ+Hᵢ/2 ≥ 74.                                      (4)

Indeed, when at least ten choices have the improved ranks for both forms, some such coset has R count at most 16 (otherwise 6c≥240). Then (3) with z≤1/16 gives vᵢ+Hᵢ/2≥512/7, rounded up. If there are only nine such choices the two sets of three exceptional choices are disjoint. If all nine good cosets have count at least 24, there is a remaining coset of count zero since 6c<240. There one rank is still improved, giving K≥96.

For w=448 use this comparison only for profiles 9 and 10 together when c=0. In the six-dimensional support of Q choose a vector outside the two proper subspaces for the two polar supports on the side in question. Two proper subspaces cannot cover a vector space. Extend it to a maximal isotropic three-space L. The two rank-eight forms drop by at most four, so (3) gives vᵢ+Hᵢ/2≥64 on each side.

## Matching the two spectra in profile 10

In all cases we use the threshold inequality from factor11.md,

    D₀ + D₁ + 256 ≤ (E_q + q(1020+D₁/32))/8,                       (5)

with q<128 and E_q an upper bound for the sum of excesses over q in the full unnormalized absolute spectrum of φ. The default thresholds are 0,16,32,48. Since the right side has slope less than one in D₁, use its lower bound from (1) rounded up to a multiple of 64.

For two profiles 10 we sharpen (5). On each ten-flat, the quadratic sign on each active eight-cell has its unnormalized spectrum supported on a coset of the same six-space in U*, with magnitude 32. The cosets vary affinely with the two index bits, in a one-dimensional family by e=1. Thus one coset occurs once and another twice among the three active cells. In the ten-flat spectrum, the singleton coset carries four values of magnitude 32 per internal frequency, while the double coset carries two of magnitude 64 and two zeros. The affine span of the two cosets has the projected seven-space as direction.

Write s for the number of positions where magnitudes 32 match across the two profiles. Then s=0,64,128,256 by the possible intersections of six-flats in eight-space. For q=0 a pairing of nonzero magnitudes u,v loses 2 min(u,v) relative to separate placement. At q=32 only the pairing of 32 with 32 can gain anything, namely 32. Thus

    E₀=65536−64(s+d),          E₃₂=16384+32s

are valid upper bounds, with d=0 except for the refinement below.

If s=64 the two projected seven-spaces must be different since the two six-spaces span eight dimensions. If s=128 and the projected seven-spaces coincide, their two affine translates also coincide. Within this common affine seven-space the singleton coset on one side meets the double coset on the other in 32 internal positions since the two six-space directions are different. These supply 64 further nonzero matches beyond s, and we take d=64. When s=128 with different projections use d=0 and the improved L bounds above. For s=0 or 256 use just the default rank drops in (3).

## The last comparison

The verifier considers the three possible lower-bound pairs (48,48), (0,48), (48,0) for v₀,v₁ and also (0,0) when both polar ranks on U are four. It keeps the corresponding lower bounds on b. For each b in steps of four, try the smallest c for every range of (3)–(4), which weakens (1) and (5). Where only c=0 has a special bound, the next possible value is two. For each side take the smallest even vᵢ satisfying the indicated lower bounds, the gap above 0 or 48, and (2).

Exactly one row survives, where the indices now denote profile numbers.

    profiles   w    v₉ lower bound   v₁₀ lower bound   v₉   v₁₀   b    c at least   slack
    9,10       384         48               0          48    20   128      32         16

Slack is the minimum right side of (5) minus its left side in the relaxed comparison. Thus v₁₀ must equal 20, since an increase of two costs 24. Also h₁₀≤128 because the difference from its minimum 112 uses the same slack.

On this ten-flat P vanishes on the three active eight-cells. Indeed its quartic part there is zero and a nonzero cubic would weigh at least 32. As P has degree at most four on the ten-flat, it has the form (1+x)(1+y)p on it for an eight-variable polynomial p of degree at most two. Its weight off D counts those p=1 on the zeros of a rank-six quadratic f of weight h₁₀.

If p is neither 0 nor f, the sum of the two unnormalized Walsh values at zero of p and p+f is at most 192. In ranks two and four this follows from the bounds 128 and 64 for the two signs, in either order, by the rank triangle inequality. In rank six or eight the first bound is at most 32 and the second at most 128 unless p+f is constant, when the only case left is constant one. A nonzero affine p also satisfies the bound directly. The count in question is therefore at least (256−h₁₀)/2−48. For h₁₀=112 or 128 this gives v₁₀≥24 after the adjustment. If p=0 or p=f the count is zero and v₁₀ is 0 or 8. Both alternatives contradict 20.

This rules out every affine factor of J. In particular the Kasami–Tokura classification below twice the cubic minimum distance gives w≥448, excludes 480 and 496, and leaves only the sum of two products of three independent coordinates on disjoint triples for w<512.
