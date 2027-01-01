# Finishing the ten-variable lifting obstruction

Use the notation of reduction.md. Normalize W on the frequency side so the five-flat L contains zero (modulating the input), and the quadratic sign r is (−1)^(a·b) in symplectic coordinates, by translating and complementing the input. Write δ for the indicator of the d disagreements with the dual bent sign, J for the symplectic interchange of the two blocks, and K(u,v)=(−1)^q(u+v) where q(a,b)=a·b. Reindex the input via J, so that

    r W = 32 − 2 Kδ,   G=(Kδ+2)/8=(9−rY)/4,   H=G mod 2.

Thus G has entries from 0 to 4, with G=2 on L. Also K²=1024 I, K1=32, and KG=128δ+8. In particular

    sum on δ of KH = sum over H=1 of (8G−2) ≥ 6 wt(H).    (1)

A symplectic coordinate change modifies q by at most a linear form. Multiplication of (−1)^q by the resulting character is a translate of that sign, with positive overall sign since the original and transformed signs have sum 32. Thus the multiset KH does not change under affine symplectic coordinate changes of H.

We have d divisible by four. Indeed the signed flip transform U=(32r−W)/2 satisfies U≡−2r mod 8. Its value at zero is 14. Comparing the mixed quadratic coefficients in this congruence gives sum over δ of x_i y_i ≡1 mod 2 for each matched pair i, where (x,y) are the physical coordinates. The coefficient on the left is four times a signed sum, and on the right four mod 8. Thus an odd number of the flips have negative sign under the original bent function, proving the claim since d=14+2 times this number.

By the reduction, H has top part C_5 and vanishes on L, whose polar rank is zero or two. We will use a Lagrangian direction (maximal totally isotropic 5-space) along whose parallel flats the restriction of H always has degree at most two. For rank two, rank2.md supplies this direction and d≥28. For rank zero use L itself. A pure cubic in its coordinates is absent at L and the quartic C_5 has bidegree (2,2), so the cubic vanishes on all parallel cosets.

## The isotropic case also has d≥28

In the rank-zero case write L={b=0}, and use the physical pairing a·x+b·y. Put t_b equal to the number of flips in row x=b. The restriction U(a,0)=14 gives t_0=14 and all other t_b even by Fourier inversion in a (the sign is (−1)^(x·y)). For each b summing G(a,b) over a gives 8+4t_b. Each rank-four quadratic fiber H(·,b) has weight ≥12, so there must be at least two flips in each corresponding row. The zero fiber does not have rank four.

For either case take coordinates with a along the Lagrangian direction. The ten coefficients of a_i a_j on the fibers form an alternating matrix

    A_ij(b)=b_i b_j + affine function of b     (i<j).

This uses the invariance of the leading C_5 under symplectic basis change, since its coefficients are the four-coordinate Pfaffians of the polar form. For i=1,...,5 let p_i(b) be the Pfaffian after deleting index i. Its leading term is the product of the four b_j with j different from i. In particular sum_b p(b)=0 and sum_b b p(b)^T=I over F₂. Its support is exactly the set of rank-four fibers, so there are at least six of them. In the isotropic case this proves d≥14+12=26, hence d≥28 by divisibility.

## The matrix pencil must be the canonical one

The defect inequality now gives wt(H)≤(240−14−32)·4/3<259. Let z and v be the counts of fibers of ranks zero and four. Ranks 0,2,4 give lower bounds 0,8,12 on the fiber weights. Hence

    256−8z+4v ≤ wt(H) ≤ 258,    v≤2z,    v≥6.

If z=3 then v=6. Those six points are affinely independent since they span by the moment identity for p and a translate of them must also span. Use an invertible affine map on b (and inverse transpose on a) to put these six points at the vectors of weights 4 and 5. The values of p there are uniquely determined by the two moment identities. They therefore coincide with those of the canonical matrix A⁰_ij=b_i b_j, which has rank four precisely there.

In fact p determines A. The degree-three coefficients of each Pfaffian determine the linear parts of the entries. The coefficient at b_i b_j b_k in the Pfaffian on indices i,j,k,l gives the sum of the coefficients of b_i in A_il, b_j in A_jl and b_k in A_kl. For fixed l all four triple sums on the other four indices determine these four bits. The coefficient at b_i b_j b_h with h outside the four indices i,j,k,l gives the coefficient of b_h in A_kl. After recovering the linear parts the quadratic coefficients recover the constants by multiplying them by the complementary b_i b_j. Thus A=A⁰ and z=6, contradicting z=3.

For z≥4 choose four distinct zero fibers. They are affinely independent, since the sum of their matrices on any parallelogram with independent directions u,v is u v^T+v u^T, nonzero. Normalize them to 0,e₁,e₂,e₃. Hence A=A⁰+b₄M+b₅N for two alternating matrices M,N. The check in check_pencils.cpp examines all 2²⁰ pairs, retaining exactly 192, all with z=v=6. The six zero fibers are affinely independent. More generally a minimal affine dependence with points 0,u₁,...,u_t,Σu_i after translation, the u_i independent, would give nonzero matrix sum Σ_{i<j}(u_i u_j^T+u_j u_i^T). Normalizing the zero fibers to 0 and the five unit vectors now forces A=A⁰.

## Remaining lower terms

Write H(a,b)=Σ_{i<j}a_i a_j b_i b_j+ℓ(b)·a+c(b), where ℓ has degree ≤2 and c degree ≤3. The sum of the minimum fiber weights for A⁰ is 232. Only 26 excess units are available.

If ℓ_i restricted to b_i=0 is nonzero then it has weight at least four on that hyperplane. Each of those fibers is balanced in a, of weight 16. At most one such b has weight four, so this costs at least 4+3·8=28 excess units. Therefore ℓ_i=b_i(α_i+Σ_{j≠i} M_ij b_j). Any nonzero α_i costs 16 at b=e_i, hence at most one is nonzero.

For each triple of indices take b to be its incidence vector. Unless Σ_{i in triple} α_i + Σ_{i<j in triple}(M_ij+M_ji+1)=0 over F₂ the fiber is balanced. This follows by adding b to a, which changes the quadratic part by 1. Each failing triple costs 8. If just one α_i is nonzero then the four sets of size four containing i each have an odd number of failing triples, by summing the condition over their triples. A triple belongs to two four-sets, so at least two fail, exceeding the budget. Thus α=0.

Any failing triple now forces at least three failures (each of its two containing four-sets requires another). If some triple fails, exactly three may fail. Thus Σ_{i<j}(M_ij+M_ji+1) is odd by summing over all ten triples, counting each edge three times. Hence at b=11111 the fiber is also balanced, by adding b to a. This costs another 4, too much.

Thus all triangle sums of M_ij+M_ji+1 vanish. These entries have the form t_i+t_j. Translate a by t and then add a symmetric linear function of b with zero diagonal to a. Both are affine symplectic. These operations change M_ij first by t_j, then by arbitrary symmetric off-diagonal entries, so we may take M_ij=[j<i]. With this choice and c=0 all fiber weights are minimal. This follows by counting on the active indices of b, or by check_kernel.py. A nonzero c of degree at most three has weight at least four. Complementing any four fibers costs at least 4·8=32. Thus c=0.

The remaining H has weight 232. Direct character summation (check_kernel.py) gives KH with values −100,−4,12 of multiplicities 12,220,792. In particular (1) implies 6·232≤12d. The defect inequality gives d≤68, a contradiction. This excludes the sufficient ten-variable input of the cited lifting theorem. It does not exclude all twelve-variable functions.
