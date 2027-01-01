# A small even residue in the cubic case

Assume the degree-nine cubic case and wt(T)=256. The Reed–Muller minimum-weight theorem puts the support of T on a single affine eight-flat. Write the variables as (z,w) of lengths 3 and 8, where T is the indicator of one z-value. The phase q has the same cubic part. Reduce its quadratic restriction to w to k hyperbolic pairs. Completing the pairs by affine changes in w depending on z removes all cross terms with these pairs. The remaining cross terms have rank l≤min(3,8−2k) and couple z to l radical variables. Up to affine terms we obtain

    q = P(w) + z₁u₁ + ... + z_l u_l + τ(z),

where P is the sum of k paired products, and τ is a three-variable cubic. We show (k,l) must be (2,3) or (3,2).

Write b=wt(H0 on T=0), c=wt(H1). We have d0≥113+3b/4 and d1≥3c/4. Summing the Boolean H1 over the eight z values gives a quadratic in w with top part P. Indeed Y1 modulo eight has degree at most four over the integers. In r modulo eight the fifth-degree terms come only from the product of the unique cubic monomial with disjoint quadratic terms. Thus c≥128(1−2^{−k}) by the quadratic weight formula.

Put L(r)=||hat(r)||₁/2048. Then d0+d1≤16L(r)−32. Moreover L(r)≤2^k times 5/2, 3, 4 or 8 for l=0,1,2,3 respectively. Indeed the k pairs contribute 2^k. Summing first over u₁,...,u_l fixes l coordinates of z for each dual assignment, so the remaining factor is the sum of normalized Fourier absolute sums of those restrictions of the three-bit cubic. A three-bit cubic has ratio 5/2, its two complementary two-bit restrictions have ratios 1 and 2, and restrictions to at most one bit are affine. Hence k=0, k=1 with l≤2, and k=2 with l≤1 are impossible.

For every translation t consider H0(a)+H1(a+t) on the seven affine ten-flats consisting of z-planes disjoint from the active z-value of T. On any one of them T vanishes and the translated q restricts to a quadratic. The degree-four part of the sum is its divided square, since the fourth-order coefficients of Y0 and translated Y1 agree modulo eight. Each point of T=0 lies in four of the flats. The sum therefore gives

    b(1−c/1024) + 7c/8 ≥ M,

where M is one fourth the sum over the seven planes of the translation-averaged lower bounds on their weights. A restriction of rank 6, 8 or 10 gives at least 128, 184 or 232 respectively by the quartic lemma and the refinement in rank2.md. For rank six use the Gram argument in degree9.md giving at least eight points per six-space.

On a z-plane the restriction has rank at least 2k plus twice the rank of projection of its direction onto the first l coordinates. This follows from the cross block with the u variables. For l=0 the translated τ adds rank two with probability one half, because the top cubic in three variables is the volume form. Consequently:

* k=1,l=3 gives M≥224, and k=2,l=2 gives M≥(4·184+3·128)/4=280. Both contradict d0+d1≤224.
* k=3,l=0 gives M≥7·(128+184)/8=273, contradicting d0+d1≤288.
* k=3,l=1 gives M≥(6·184+128)/4=308. Since c≥112, b+c≥M+c/8≥322, contradicting d0+d1≤352.
* k=4,l=0 gives M≥7·(184+232)/8=364. Here the absolute transform of r takes values 96 on 256 points and 32 elsewhere. Since v has 1024+d0/2 nonzeros, the exact correlation bound gives 7d0/8+d1≤352. Using the c/8 term as well, b+c≥379, so 7d0/8+d1≥7·113/8+(21/32)·379+(3/32)·120>352.

The two surviving types both have Walsh magnitudes 0 and 64. The argument gives necessary conditions only.
