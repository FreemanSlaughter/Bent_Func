# The unique quartic model at 548

In the [rank-ten normalization](allranks.md) put J(x,z)=B(x)+zL(x), with z the polar radical of T and x on ten bits. **If wt J=548, there is just one affine class for J** under transformations preserving the extended polar of T. Write σᵢ for elementary symmetric functions. A representative is

    B=1+σ₃(x)+σ₄(x),     L=1+σ₂(x₁,…,x₆).

The polar of the ten-bit part of T is that of σ₂(x). Here wt B=232, wt L=448 and wt(B+L)=316. The polar P of L has rank six and its sum with the ten-bit polar has rank four. For the latter assertion the first six rows in the sum all coincide. The last four coordinates give a nonsingular alternating block, and the cross block of ones adds no rank by the alternating Schur complement.

Consequently the [rank-pair bounds](r10pairs.md) use (i,j)=(3,2) at this weight. At biased t the auxiliary weight u=wt(q+M) must be 384, 512 or 640 by the quadratic weight formula. This classification concerns J alone. It supplies no pair of compatible Walsh halves.

## A minimum transverse slice

By the [affine case](r10pairs.md) L cannot have zero polar. Use the [product floors at 544](vary544.md). In order of even ranks d=2 through 10, the weight of B(1+L) is at least 32,42,42,40,50. Since

    548=wt L+2 wt(B(1+L)),

we have d=2,4 or 6 with wt L respectively 256,384 or 448. Take B of minimum weight b among the substitutions z=affine(x). If D is the unnormalized transform of L times the sign of B, then

    |D(a)| ≤ D(0)=548−2b,    mean D²=wt L.

The [quartic classification](quartic10.md) gives b=232,260 or 264 since the peak is at least 16. At b=264 the peak would be 20. The [congruence argument at 540](gap540.md) applies for every quadratic L here. First differences of D are divisible by eight and second differences by sixteen, so multiplying by a character leaves values in {−12,4,20}. Their mean is at most one by inversion. Thus wt L≤240+8=248, impossible.

At rank two the [checker](check_model548.py) tests all 697004 affine eight-flats against each of the [two model words](form10.md), averaging four signed Walsh coefficients to compute D(0). Neither b gives a match.

## The two possible spectral dimensions

Let F be the unnormalized transform of the indicator B. The normalized spectrum of the sign of L is supported on a linear d-space R, where it is 2^(−d/2) times a quadratic sign S with S(0)=1. As at 544,

    Σ_{a in R, a≠0} F(a) S(a) = 2^(d/2)(548−b−wt L)−b.

The right sides are as follows.

| b | d=4 | d=6 |
|---:|---:|---:|
|232|−504|−1288|
|260|−644|−1540|

For b=232 the [twelve-point argument](quartic10.md) bounds the number of entries of magnitude 48 by d(d+1)/2. Other nonzero frequencies have magnitude at most eight. Below the maximum clique the count is at most seven for d=4 and sixteen for d=6. Indeed with independent within-coset differences the best split after a single group uses d−1 differences in one group and one in another. The exceptional dependent case at d=6 has at most one group of four and four pairs. Thus both target sums require a full clique. By [permutation symmetry](split10.md) take the first d coordinates.

At d=4 the absolute sum is 520. The ten frequencies of weights one and two force their signs because even one disagreement loses 96. Together with the origin these values determine a quadratic sign, specifically the sign of σ₂. This opposes F also at the other five frequencies, so gives −520. At d=6 the absolute sum is exactly 1288. Again the sign of σ₂ is forced and achieves equality. Inversion yields precisely the displayed L.

For b=260 reuse the [projection bound at 544](vary544.md), recomputed by the checker. The entire rank-four bound is at most 636. At d=6 the maxima according to projection dimension a=2,…,6 on the first block are

    1636, 1412, 1372, 1292, 1596.

For a=2 the allowed loss is 96. The six axial points on the two final two-bit blocks have F=76 and must all have negative signs. On their nine pairwise sums the sign is then given by a bilinear pairing. At least three are positive where F=20, losing at least 120. For a=6 the last four coordinates form a linear map of the first six. On inputs of weight two or five a nonzero image costs at least 32 against the bound. A nonzero scalar component would be nonzero on at least six of these inputs. Indeed for a mask of weight k between one and six it hits k(6−k) pairs and either k or 6−k weight-five inputs, according as k is even or odd. Thus the map is zero.

The absolute sum on this six-space is exactly 1540. The only possible S opposes F on every nonzero frequency. It is the sign of σ₁+σ₂. The checker inverts it to obtain L and computes the absolute values of D. For both six-dimensional candidates the multiplicities at 4,12,28,84 are 560,336,80,48 respectively. At b=260 this violates maximality of D(0)=28. At b=232 the maximum 84 is attained at zero, as required. This proves uniqueness.
