# Weight 1088, completion for the two-dimensional affine label space

We continue [the two-dimensional comparison](plane1088.md). The two printed triples remaining there are both impossible. As before, assume that the internal matrices vanish, M spans two dimensions as a function and its two polar components are independent. This gives a complete exclusion under those hypotheses.

## Spectral requirement

Take the F labels to be P,T,0 where P is the first projection in the remaining table. Write x=(y,z) with four bits each, z along the radical of P. In both triples P has rank four and weight 96, so by affine change we may take P=p(y) with p a sum of two paired products. The index form T has rank eight and weight 136. Write sᵢ for the sizes of the two active groups P=i,T=1. Define bᵢ to be the mean absolute value of the 256 unnormalized Walsh coefficients of their indicators signed by (−1)^A. Finally put

    a = wt((1+P)(1+T)A).

The two triples give (s₁,s₀)=(52,84),(60,76). In the first j≥78 and the inactive F cost is 22+a. In the second j≥82 and the inactive cost is 18+a. Write δ for the parity of (1+P)(1+T)A summed on x. We can increase both j floors by δ. Indeed on each fixed third-bit slice of J the errors on simultaneous zero labels have the same parity δ by the degree-eight term, since corresponding label polars agree and A,B have the same quartic top C. The half-cost for nonzero labels was already bounded by summing three scalar minimum weights divided by four. By the [frequency estimate](many960.md),

    100+δ+a+(18·136−128(b₀+b₁))/28 ≤ 3264/28,

so b₀+b₁ ≥ 31/2 + 7(δ+a)/32. In particular if a is positive this is at least 255/16.

The volume coefficient of PTC is the symplectic trace of the P polar relative to T, by expanding in paired coordinates. This is δ. Each transform magnitude in group i is congruent to 2δ modulo four. Indeed the group size is divisible by four, and the signed exponent, even after adding any linear modulation, has parity δ on the group by the same degree-eight test. For magnitudes m in the residue of r modulo four, (m−r)(m−r−4)≥0. Averaging with mean square s gives a mean absolute value at most (s+r(r+4))/(2r+4). Thus at size 84 we have at most 9 in either residue, and at size 76 at most 17/2 when δ=1.

## The three possibilities for T

Put U=ker B_P, the z direction, and let 2r be the rank of the polar of T restricted to U. If r=0 the block matrix of T has zero lower right block and nonsingular off-diagonal block. Adding P preserves full rank, impossible.

* For r=2 split T as t(y)+q(z) using the orthogonal complement of U, with q a sum of two paired products after translating z and moving a possible constant to t. The four-bit t has rank four and weight ten. If T+P has rank four (the first triple), t+p is nonconstant affine. If T+P has rank six (the second triple), t+p is of rank two and weight four because T+P has weight 112. In this splitting δ=0. Indeed the P polar in the first block equals the t polar or differs from it by a decomposable form whose covector plane is isotropic for t, since the difference does not lower the rank of t. The trace of t on two pairs is zero and the trace of an isotropic plane is zero.
* For r=1 split off the nondegenerate pair of U. After affine changes T is q₂(z₁,z₂)+z₃c(y)+z₄d(y)+t(y), for q₂ one paired product and c,d independent affine coordinates by nonsingularity. On c=d=0 the remaining t in two free y coordinates has rank two, whereas t+p there has rank zero because T+P has rank six. Indeed eliminating the two cross pairs leaves exactly those restricted ranks in addition to six. Thus this occurs only for the second triple. In these coordinates δ=1. In fact the paired covectors of c,d can be adjusted by linear forms in y to absorb all quadratic terms involving c,d in t. This gives a symplectic basis with c,d each paired outside the y variables. The only trace contribution of p is its nonzero coefficient on the two free y variables.

In the r=1 case the four y with c=d=0 have T-row sizes 4 or 12, the others size 8. The four special values of p have either one or three ones by the restricted rank. Since s₁=60 and there are six y rows with p=1, the 60-point group must have three rows of size 12 and three of size 8. The [check](check_plane_end.py) below gives b₁≤9657/1312. Adding 17/2 gives less than 255/16. But δ=1 forces a positive, a contradiction.

For r=2 each row has size 6 for t=0 and 10 for t=1. In the first triple the 52-point group has two rows of size six and four of size ten. In the second triple the 60-point group is a product of six by ten. In the first case the check gives b₁≤15829/2384, so b₀+b₁<255/16. In the second case the [rectangle bound](rectangle.md) and the chord estimate give b₀+b₁≤35136/(19·256)+8.6<255/16. We therefore only need to consider r=2 with a=0.

## Common restrictions when there are no errors

Let Y₀,Y₁ be the y rows with p=0 and t=0,1 respectively. For y in Y₀ the polynomial A(y,z) vanishes wherever q(z)=0. Thus for two such rows the difference as a function of z is zero or q. In fact it has degree at most two, as the quartic top in this splitting is the sum of the two four-bit volumes and the product of the two quadratic polars. A quadratic vanishing on the ten zeros of q is proportional to q, seen by evaluating at zero, the four unit vectors, all cross-pair sums and the all-ones vector.

The quadratic part in z of A(y,z) modulo the span of q depends affinely on y by the same quartic formula. Consequently for all y in the affine span of Y₀ the rows differ by affine functions plus multiples of q. In particular for y in Y₁ in this span, all the signs on the ten active points there agree up to an overall sign, since on the six inactive points the differences vanish and those points span the four-space. The analogous assertion on Y₀ itself follows directly. The sign on each such active row has an odd number of negative entries because each full row has odd weight by its volume coefficient.

In the first triple Y₀ consists of four points in a three-flat and Y₁ consists of six in the opposite three-flat. These sizes follow from s₀=84. The four points span their three-flat. Indeed a nonsingular quadratic restricted to a hyperplane has rank two, and four zeros require a nonzero linear part on the radical, giving the graph of a rank-two quadratic on two bits. Thus Y₁ is **outside** the affine span used just above. Nevertheless its rows still agree up to sign. Their quadratic parts modulo q coincide with each other, because the affine dependence modulo q is constant on the first hyperplane. The same vanishing on the six inactive positions then applies.

On Y₀, the mean absolute transform of any signed four-point indicator is at most 3/2 by affine independence. On Y₁ any signed six-point indicator in a three-flat has mean at most two by the check. On the z side odd sign patterns on the six and ten points give respectively at most 3/2 and 5/2. Using the two product terms and the triangle inequality gives b₀≤(3/2)²+2·5/2=29/4. Together with b₁≤15829/2384 this contradicts 31/2.

In the second triple the four points of Y₁ are precisely the affine plane where t+p=1, as every p=1 row has t=1. Its complement Y₀ in the ten zeros of p has six points spanning all four dimensions. Indeed take a point of Y₁ as origin and choose paired coordinates with the direction of the plane as a maximal totally singular subspace for p. In those coordinates p=a·b on two plus two bits and the plane is a=0. For each nonzero a there are two b with a·b=0. Their three difference directions span the b space and the three nonzero a span the affine a space. This proves the assertion.

Now the two terms on Y₀ and Y₁ give b₀≤(9/4)(3/2)+2·(5/2)=67/8. For six points spanning four dimensions the 9/4 bound holds here because their xor is zero (the ten-set and the removed plane each have xor zero), so they are affinely equivalent to the six ones of p. The four-point bound two is Cauchy. For b₁ all six rows on the ten zeros of q have signs differing by characters up to global signs because Y₀ spans. They therefore have a common spectrum of magnitudes up to shifts. Each is odd in sign parity because the ten-point signs on Y₁ have odd parity and linear modulation on the ten-set preserves it. The check gives b₁≤105/16 in this situation. The sum is strictly below 31/2, completing the proof.

## Finite details

The [integer and rational check](check_plane_end.py) first transforms in z. For b₁ each column then has six entries on the support of p. Their transform absolute sum depends only on their magnitudes and sign parity, up to permutations, because the sixteen characters and their negatives realize all even sign patterns on that support.

For the 52-point and mixed 60-point estimates the code assigns a price to each possible row magnitude according to its support size. The two arrays in each call to bound are indexed by half the magnitude and divided by the common denominator. All signs in every row are tested for the maximum total price. The column inequalities are tested for every multiset within each of the two row types and both sign parities. They bound the transform mean on a column by the total of its six prices. The row shapes are unique up to affine transformation in each case. The 12-point shape is the complement of a plane and the eight-point shape is given by a paired product plus a radical coordinate.

For the common ten-point spectrum calculation, the program enumerates the odd signs on the ten-set and takes magnitude vectors modulo shifts. The first row may be fixed at one representative by shifting the frequency variable. For the other five it tries every multiset of shifts, bounding each column independently by the larger transform sum over its two sign parities.
