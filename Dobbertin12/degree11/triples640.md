# Twelve disjoint-triples models at weight 640

Suppose a lightest hyperplane section of the eleven-bit cubic T has weight 224 and equals the sum of two indicators on disjoint triples. Write x,y for the triples, δ for the indicator of zero on a triple and u for the section bit. The [checker](check_triples640.py) finds precisely twelve affine classes.

## Representatives

With four further bits z and linear forms d₁,…,dℓ on the triples, write

    T = δ(x)+δ(y)+u [Q(x,y)+Σ zᵢdᵢ(x,y)+Σ z_(ℓ+2j−1)z_(ℓ+2j)],

where the last sum runs from j=1 through k. In the table, bits in x and y correspond respectively to masks 1,2,4 and 8,16,32. Each d entry gives a linear mask, whereas each Q entry gives a monomial mask, with 0 denoting the constant one. An empty cell denotes no terms. The last column gives the number retained before the final orbit check.

| ID | k | d | Q | Retained |
|---:|---:|---|---|---:|
|0|0| |1,9,16,18,36|1|
|1|0| |0,9,18|1|
|2|0| |0,4,9,18|1|
|3|0|1| |32|
|4|0|1|0,4,10|672|
|5|0|1|0,12,18|1344|
|6|1|1|0,2,4,6|8|
|7|0|9|0,1,18|1152|
|8|0|9|0,1,20,34|768|
|9|0|1,2|0,4|8|
|10|0|1,10|0,2,4,6|8|
|11|0|9,18| |8|

## Reduction

As at [624](nine624e.md), the two sections differ by a quadratic or lower word. The sign sums are 576 and 192. Minimality is equivalent to every nonconstant absolute Walsh coefficient of T being at most 2·640−4·224=384, since section weights are 320 plus or minus a quarter of the coefficient.

Split off k nonsingular quadratic pairs on z and shift their coordinates to absorb all mixed and linear terms in the paired bits. The remaining bits couple to ℓ independent affine forms on the triples. An uncoupled linear bit would give sign sum zero. Translate x,y by multiples of u to remove the constants of the coupling forms. This modifies Q only in degrees through two. Summation over z gives residual sign sum 12·2^k on the common kernel of the ℓ linear forms, so k+ℓ≤2.

For ℓ=0 translate the triples on u=1 to clear all internal quadratic terms of Q, since contraction of each volume gives all internal pairs. Apart from its constant, Q now equals xᵗMy+α·x+β·y. Its sign sum H is zero unless α and β are in the two images of M and its transpose, and otherwise is ±2^(6−rank M). In bases diagonalizing M the sign is the parity sign of the pairing of the two masks on the paired coordinates. Restoring the indicators changes H to

    H−16[α=0]−16[β=0]+4 = ±12·2^k.

The left side is 4 modulo 8, forcing k=0. With both masks zero one needs H=16, hence rank two. With exactly one zero one needs H=0. Up to exchange, take α outside the first image and β=0. At each rank 0,1,2 one can make α the third coordinate by changing the basis extending the image. With both nonzero one needs H=8 or −16, giving rank three and pairing zero or rank two and pairing one. Paired changes of basis act transitively in either case by choosing one basis vector and a dual basis adapted to the other mask. This gives six candidates with constant determined by the sign.

For positive ℓ, classify the span of the coupling forms by its intersection dimensions with the two coordinate blocks. After choosing bases of those intersections, the remaining generators project independently modulo them to each block. Independent basis changes, exchange and changes of basis in the coupled z bits give precisely the six nonempty lists d in the enumeration, including (1,8) which leaves no words. For fixed d enumerate all polynomials through degree two on the common kernel, fixing the constant by the sign. Any two extensions differ by a sum of products of the dᵢ with affine forms, absorbed by shifting the coupled z bits. This follows by taking the dᵢ as the first coordinates of a basis.

## Orbit verification

Of the 4038 candidates having the right sign sum, retain those passing the peak bound. Their absolute Walsh histograms give twelve groups, each with just one pair (k,d). For positive ℓ the checker works on the restricted second section. It uses translations in the kernel applied only on u=1, and linear changes preserving the kernel and the first section. The latter are elementary shears within either triple, exchange of the triples and simultaneous shears in the first two positions of both triples when d=(9,18). Preserve the coupling by the inverse basis change on z where necessary. Starting from the displayed word the checker reaches every retained word in its group. Distinct histograms rule out further identifications.

Run with NumPy 2 or later and assertions enabled.

    python3 check_triples640.py
