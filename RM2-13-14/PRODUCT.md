# A direct check of the product examples

This argument applies the method of [Werby, Theorem 3.1](https://hexagonmath.org/pdf/2612.00972v2) to arbitrary binary subspaces of the third coordinate. The numerical formula is a case of Kolokotronis and Limniotis, Corollary 1, as quoted in Werby's Remark 4.5.

Let K = GF(Q) with Q = 2^r. Fix a binary subspace U of K with D elements. On V = K × K × U, of size N = Q²D, set f(x,y,z) = Tr(xyz) with absolute trace Tr. Let S(U) be the maximum, over binary quadratics q including affine terms, of the absolute sum of the signs (−1)^(f+q).

We show S(U) = Q(Q−1+D). The choice q = 0 gives this sum by first summing over y, since xz = 0 holds on Q+D−1 pairs. Thus the exact distance is (N−Q(Q−1+D))/2. For Q = 32 and D = 16 this equals 7440.

Fix an optimizing q. Write g = f + q, let B be the polar form of q, and put h = (a,b,c) in V. The square of the sign sum is the sum over h of the derivative sums

    A(h) = ∑_{v∈V} (−1)^(g(v+h)+g(v)).

The polar form of the derivative evaluated on v and w is Tr(det(h,v,w)). If c ≠ 0, the radical consists exactly of the vectors th with tc in U. Indeed, testing w along the first and second axes forces the first two coordinates of v to be a v₃/c and b v₃/c. This gives radical size D. If c = 0 and h ≠ 0, the same tests force v₃ = 0, and testing w along the third axis forces a v₂ + b v₁ into the trace orthogonal complement of U. The radical then has size Q²/D.

A binary quadratic sign sum vanishes unless the quadratic is constant on the radical of its polar form. Its absolute value otherwise is the square root of the domain size times the radical size, as follows by squaring the sum and grouping by the difference of its two arguments. In particular |A(h)| is 0 or QD in the first case, and 0 or Q² in the second.

Set L_c = {t in K such that tc belongs to U}. All th for t in L_c are in the radical. Thus A(h) can be nonzero only if the following binary linear function of t vanishes on L_c.

    φ_h(t) = g((1+t)h) + g(th) + g(h) + g(0)
           = Tr((t²+t)abc) + B(th,h).

Averaging its signs over L_c tests exactly this condition. For nonzero h in either case, the absolute magnitude bound divided by |L_c| equals Q. Thus |A(h)| ≤ Q∑_{t∈L_c}(−1)^φ_h(t). The latter bound gives Q² for h = 0, whereas A(0) = N. Correct this term and interchange sums, using U_t = {c in U such that tc belongs to U}. For t = 0 or 1 each inner sum is N. For other t, scaling a by t²+t shows that the inner sum is at most S(U_t), since B(th,h) is quadratic in h. Hence

    S(U)² ≤ N − Q² + Q (2N + ∑_{t∉{0,1}} S(U_t)).

Induct on D. For D = 1 the assertion is immediate. Let k be the number of t outside {0,1} with U_t = U. The other U_t are proper subspaces and satisfy the formula by induction. Counting (t,c) with c and tc both in U gives ∑_t |U_t| = Q+D(D−1). Put T = Q(Q−1+D). Substitution and expansion give

    S(U)² ≤ T² + Qk(S(U)−T).

Since k ≤ Q−2, one has S(U)+T−Qk > 0. Factoring proves S(U) ≤ T and completes the check for all U.
