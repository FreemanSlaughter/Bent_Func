# A direct proof of distance 3696 in thirteen variables

Let K = GF(16), k = GF(4), and write Tr and tr for their respective absolute traces. Put p(x) = tr(x⁵). On K³ × GF(2), define

    f(x,y,z,u) = Tr(xyz) + u p(x).

We prove that the maximum absolute sign sum of f + q over binary quadratics q is 800. This gives distance (8192−800)/2 = **3696**.

Choose α in K with α + α⁴ = 1 and write x = a + bα with a,b in k. Then x⁵ = a(a+b) + α⁵b². Add the binary quadratic u tr(α⁵b²). Summing over u leaves exactly the ten x with tr(a(a+b)) = 0, including zero. The sum over y,z is 256 for x = 0 and 16 otherwise, giving 2(256+9·16) = 800.

## Setup

A quadratic on m binary bits with polar rank r has absolute sign sum at most 2^(m−r/2), by squaring and grouping pairs by their difference. In particular p has rank four, since its polar form tr(x⁴v+xv⁴) is a nonzero functional of v for each nonzero x. Thus p plus any affine function has either 6 or 10 zeros.

Fix q. Sum first over u, obtaining a factor two and the condition

    A(y,z) = p(x) + ℓ(x),

where A is a binary linear functional on E = K² and ℓ is affine. For fixed x the remaining quadratic on E has polar form

    C_x = C + J_x,    J_x(v,w) = Tr(x det(v,w)).

Here C is fixed, J_x is nonsingular for x ≠ 0, and every J_x vanishes on each K-line. We must bound the absolute sum after imposing the condition by 400, before multiplying by two.

We use a rank observation. If an alternating form on Y ⊕ Z has rank r on Z, let R be the radical of its restriction to Z. If the pairing R → Y* has rank j, the full rank is at least r+2j. Split off a nonsingular complement to R in Z by elimination. The remaining matrix has a zero block on R and a cross block of rank j, giving the claim.

## Case A = 0

Only x in a set X of at most ten values survive. Write g_x = 2^(4−rank(C_x)/2). It suffices to prove ∑_{x∈X} g_x ≤ 25 since each sum over E has magnitude at most 16g_x.

There is a K-line L on which C has rank 0 or 2, by the parity fact in FOURTEEN.md with U omitted. Indeed the Pfaffians of the restrictions to all 17 lines sum to zero in GF(2). Choose such a line of minimum rank r. Write R for the radical of C on L and e_x for the dimension of the kernel of the pairing from R to the dual of a complementary K-line under C_x. For each nonzero v in R the condition C_x(v,−) = 0 on the complementary line determines x uniquely by nondegeneracy of the trace pairing. Consequently

    ∑_{x∈X} (2^e_x−1) ≤ 2^(4−r)−1,   g_x ≤ 2^(r/2+e_x).

The second inequality is the rank observation with j = 4−r−e_x. If r = 0 this proves the desired bound. If r = 2 it gives at most 2(10+3) = 26.

Suppose 26 occurs. Then every inequality is tight. No C_x can have rank two. Indeed a rank-two alternating form is the exterior product of two binary linear functionals. The kernel of either contains a K-line, by writing the functional as Tr(ay+bz). Such a line would give r = 0. Thus no e_x equals two. Exactly three of the ten e_x equal one and the others are zero, giving three rank-four forms and seven rank-six forms.

This is impossible. Choose two of the rank-four forms, C_a and C_b. Their radicals P and Q are complementary binary four-spaces, since C_a + C_b = J_{a+b} is nonsingular. Parameterize the pencil by x = a + λ(a+b). For v = v_P + v_Q, decomposition in P ⊕ Q, we have

    C_x(v,−) = J_{a+b}(λ v_P + (1+λ) v_Q,−).

Indeed C_a vanishes on P and agrees with J_{a+b} on Q. For λ outside {0,1} singularity therefore requires a nonzero v_P with μ v_P in Q, where μ = λ/(1+λ). The third rank-four form forces Q = μ₀ P for its corresponding μ₀. Any fourth singular form gives a distinct μ and hence two distinct nonzero vectors v_P and (μ/μ₀)v_P of P on the same K-line L'. Thus L' intersects P and Q each in dimension at least two. The intersections sum to L'. The form C_a vanishes there, because it vanishes on P and agrees with J_{a+b} on Q and J_{a+b} is zero on every K-line. This contradicts r = 2.

## Case A ≠ 0

Choose a K-basis so that A depends only on y. Rescale one basis vector to make the change of determinant one, preserving J_x. For each x the permitted pairs form a translate of Y ⊕ K where Y is a binary hyperplane in K. Write r for the rank of C on the z-axis.

If r = 0, let e_x be the kernel dimension of the pairing from Y to the dual of the z-axis. Each nonzero vector of Y belongs to exactly one such kernel as x varies. The rank of the restriction to Y ⊕ K is at least 2(3−e_x), so the total is at most 16(16+7) = 368.

If r = 2, let e_x be the kernel dimension of the pairing from the two-dimensional radical on the z-axis to Y*. Each nonzero vector of this radical belongs to exactly two kernels, because restricting a functional to the hyperplane Y gives a two-to-one map. The rank is at least 2+2(2−e_x). The total is at most 16(16+2·3) = 352.

Suppose r = 4. Elimination of the nonsingular z block leaves an alternating form D_x on Y, of rank zero or two. The contribution is at most 32 or 16 respectively. We show D_x = 0 for at most nine x.

Identify the dual of K with K using the trace pairing. Let β be the nonsingular alternating form given by the inverse of the z block. The Schur complement gives, for v,w in Y,

    D_x(v,w) = β(xv,xw) + an affine function of x.

Indeed the cross block is a fixed map plus v ↦ xv. There are seven nonzero linear combinations of the three independent entries of D_x. Each is D_x(v,w) for some binary independent v,w, since every nonzero bivector in three dimensions is decomposable. If all seven quadratics in x have nonzero polar rank, each has sign sum at most eight. Orthogonality bounds the common zero count by (16+7·8)/8 = 9.

Otherwise, for one pair v,w the quadratic β(xv,xw) has zero polar form. With λ = w/v this gives β(λa,b) = β(a,λb) for all a,b in K. The same identity holds for every scalar in GF(2)[λ]. If this is K, then β(a,b) = β(1,ab), impossible since β(a,a) = 0 and every element is a square. Thus λ lies in k outside GF(2).

It follows that β is the absolute trace of a nonzero k-bilinear alternating form B on the two-dimensional k-space K. Explicitly define B by tr(c B(a,b)) = β(ca,b) for every c in k. The scalar identity gives bilinearity and β(ca,a) = β(√c a,√c a) = 0 gives alternation. Hence

    β(xv,xw) = tr(x⁵ B(v,w)),

since multiplication by x has determinant x⁵ over k. This has rank four unless v,w lie on the same k-line. Exactly one k-line is contained in Y. Indeed each of the five k-lines contains at least one nonzero element of Y, each intersection has either one or three nonzero elements, and the total is seven. Thus at most one of the seven combinations has zero polar rank. Orthogonality bounds the count by (16+16+6·4)/8 = 7 in this case.

In all cases with r = 4 the sum is at most 9·32+7·16 = 400. This proves the claim.
