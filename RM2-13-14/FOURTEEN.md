# A direct proof of distance 7488 in fourteen variables

Let K = GF(16), k = GF(4), and use Tr and tr for their absolute traces. On K³ × k define

    f(x,y,z,u) = Tr(xyz) + tr(u x⁵).

The maximum absolute sign sum of f + q over all binary quadratics q is 1408. Thus the distance to RM(2,14) is (16384−1408)/2 = **7488**.

## Attainment

Choose α in K with α + α⁴ = 1, and write x = a + bα with a,b in k. Then x⁵ = a(a+b) + α⁵ b². Add the binary quadratic q = tr(u α⁵ b²). The sum over u contributes 4 precisely when a(a+b) = 0, which has seven solutions including zero. The sum over y,z is 256 for x = 0 and 16 otherwise. The total is 4(256+6·16) = 1408.

## A parity fact

Write E = K² for the (y,z) space and U = k for the u space. For any binary alternating form B on E ⊕ U, at least one of its restrictions to L ⊕ U, as L runs through the 17 K-lines of E, is singular. The same holds with U omitted.

Indeed, fix a binary basis e₁,…,e₄ of K. A finite-slope line L_t has basis (e_i,t e_i) for t in K. The remaining line L_∞ has basis (0,e_i). Append a fixed basis of U if used. The Pfaffian of the matrix of B is alternating multilinear in the basis vectors. Expand in the four entries (e_i,t e_i). Every term using fewer than four vectors (0,t e_i) has degree less than four in the four binary coordinates of t, so its sum over t in K vanishes in GF(2). The remaining term is zero for t = 0 and equals the Pfaffian at infinity for all 15 nonzero t, because multiplication by t has binary determinant one. Hence the sum of all 17 Pfaffians is zero in GF(2). They cannot all be one. A zero Pfaffian implies singularity.

## Bounding the sum

Fix q, and let B be its polar form restricted to E ⊕ U. For a line L, write W = L ⊕ U, and let s be the rank of B restricted to W. Let R be its radical, d = 6−s and b = |R ∩ U|−1.

Choose a K-basis (α,β),(γ,δ) of E with first vector spanning L. Write

    (y,z) = h(α,β) + t(γ,δ).

For fixed (x,t), the function f is affine in (h,u), since h² is binary linear. The restriction of f+q to W therefore has polar form B restricted to W. Its sign sum is zero or has magnitude 2^(6−s/2), by squaring and grouping pairs by their difference. Nonvanishing requires that every direction in R have zero difference on this slice. For each (h,u) in R, the difference from (0,0) is, up to an affine function of (x,t),

    Tr((αδ+βγ)h x t) + tr(u x⁵).

For h ≠ 0 this binary quadratic has rank 8, since pairing with t first forces a radical vector to have x = 0 and then pairing with x forces t = 0. For h = 0 and u ≠ 0 the rank is 4, since the polar form of tr(u x⁵) has no radical in x. Indeed it evaluates on x,v as tr(u(x⁴v + xv⁴)), a nonzero linear function of v for x ≠ 0 by surjectivity of the relative trace K → k.

The differences on R are linear in the direction. Character orthogonality therefore bounds the number of base points (x,t) satisfying all conditions by

    [256 + (2^d−1−b)·16 + b·64] / 2^d.

Here 16 and 64 are the absolute quadratic sign sum bounds for rank 8 and rank 4 on eight bits. Multiplying by 2^(6−s/2) gives the following bounds.

| s | Upper bound on b | Absolute sum at most |
|---:|---:|---:|
| 0 | 3 | 1408 |
| 2 | 3 | 1280 |
| 4 | 1 | 1408 |

By the parity fact choose a line with s ≤ 4. Only the case s = 4 and b = 3 remains. In that case B vanishes on U × U, the linear map A from E to the binary dual of U given by A(e)(u) = B(e,u) vanishes on L, and the restriction to L is nonsingular.

* If A has rank two, sum over u first. For each x the condition on (y,z) for nonzero contribution is A(y,z) equal to a prescribed functional depending on x. This leaves four cosets of L in E. The sum over u has magnitude 4 and the remaining sum on each coset of L has magnitude 4, since the cubic term restricts to an affine function of h. Thus the total is at most 16·4·4·4 = 1024.
* If A has rank one, choose a different line on which A is nonzero. Then R ∩ U has dimension one. The restriction to W is singular and its even rank is at most four, so the table applies.
* If A is zero, apply the parity fact with U omitted to obtain a line on which the rank is at most two. The rank is unchanged on adjoining U, so the table again applies.

This proves the required bound for every quadratic q.
