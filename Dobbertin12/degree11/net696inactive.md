# A sharp bound on the inactive weight of the four-pair model

Use the correction B and the weight b from the [degree-nine phase bounds](phase576.md). Take four disjoint coordinate pairs with products Pᵢ=xᵢyᵢ. The labels λ run through the even-weight vectors of four bits, with the first three entries independent. Put

    T(λ,x,y) = Q_λ = Σ λᵢPᵢ,      G_λ = Σ_{i<j} λᵢλⱼ PᵢPⱼ.

The zero label contributes nothing to the weight of T. Each of the six weight-two labels contributes 96 and the all-ones label Ω contributes 120, giving 696. Let b_λ be the weight of B on Q_λ=0 at label λ, so b=Σ b_λ. Write a=b₀, and K for the fourth part of B at label zero.

**Claim.** We have b≥a+18. If K is nonzero then b≥a+20. The first bound is sharp subject to the polynomial constraint on B alone.

As in the [two-triples argument](inactive664.md), the integer polynomial Y₀=2T+4B modulo eight has degree at most four. Expanding twice the binary sum of the four λᵢPᵢ modulo eight leaves the singleton terms minus four times the pair terms. In the singleton with λ₄, twice its binary sum of three bits has degree at most two modulo eight. Consequently

    B_λ = G_λ + H_λ,

where H has total binary degree at most four in the three independent labels and the eight pair coordinates. Indeed the difference after removing the pair terms has coefficients divisible by four and degree at most four modulo eight. Conversely any such H meets this polynomial condition. In particular the fourth part of H_λ in the pair coordinates is K for every λ.

## Gram bounds for nonzero K

Work in the exterior algebra when multiplying highest parts. Put J_λ equal to the alternating matrix dual to the degree-six part

    Q_λ ∧ (K+G_λ)

of the eight-variable indicator (1+Q_λ)B_λ. This means that its off-diagonal entries are the coefficients on the complementary six coordinates. As in the [Gram bound](upper968.md), J_λ is the Gram matrix of the eight coordinate evaluations on the support. The constant evaluation is orthogonal to itself and all coordinates. Therefore whenever J_λ is nonzero,

    b_λ ≥ rank J_λ + 2.

In fact the span of the nine evaluations has dimension at least rank J_λ+1, and it is orthogonal to the nonzero constant vector.

Write ij for the label supported on i,j. Then Q_ij ∧ G_ij=0. At Ω the corresponding product is the sum of all four triple products of the Pᵢ. Its dual J is block diagonal of rank eight. Hence each of the three complementary partitions ij,kl satisfies

    J_ij + J_kl + J_Ω = J.

If at least one J_ij is nonzero, at least three are nonzero. Indeed the map λ ↦ dual(Q_λ ∧ K) is linear on three bits and is nonzero on at least four labels, at most one of which is Ω. Set r=rank J_Ω. Summing the three rank inequalities gives total rank at least 24−2r over the seven nonzero labels. For r=0 this suffices. For r=2,4,6 add at least eight from the four or more nonzero matrices, obtaining at least 20. For r=8 the all-ones label costs at least ten and the three nonzero pair matrices cost at least four each.

If all J_ij vanish, every monomial of K must meet each block. Indeed if a monomial misses i, choose another block j incomplete in the monomial, possible since at most two blocks are complete. Its product with Pᵢ cannot cancel in (Pᵢ+Pⱼ)∧K, since it still lacks a coordinate of block j. Thus if K is nonzero take one of its monomials with one coordinate per block. At label ij vary the four chosen coordinates, fixing their partners in blocks i,j to zero and the other partners arbitrarily. Each of the four disjoint inactive four-flats so obtained has odd weight, since the chosen coefficient in K+G_ij is one. Thus the six pair labels cost at least 24. The all-ones matrix is J and costs at least ten more.

## The case K=0

Now J_Ω=J already gives b_Ω≥10. At a pair label ij the inactive domain is the product of the ten zeros of Pᵢ+Pⱼ on four coordinates and the other four free bits. On that product G_ij=Pᵢ, so the error agrees there with a word of degree at most three.

Every nonzero such restriction has weight at least eight. Expand in monomials on the free bits and let t be the largest degree with a coefficient not vanishing on the ten-point set. For t=0,1,2,3 this coefficient is nonzero at at least 1,1,4,10 points respectively. At t=2 use that any nonconstant affine function has at least four ones on the ten points, by the nonsingular quadratic sign sum of magnitude four. Each nonzero coefficient value costs at least 2^(4−t) on the free bits. Thus one nonzero pair restriction proves the claim.

Suppose all six pair restrictions vanish. The cubic part of H_ij is then divisible by Pᵢ+Pⱼ in the exterior algebra. To check this, expand H_ij+Pᵢ in the free bits. Its coefficients of degree at least two in the free bits are affine or constant on the active blocks and vanish identically, since the ten zeros contain zero and the units. Coefficients of free degree one are quadratic or lower and vanish on the ten points. These are multiples of Pᵢ+Pⱼ, by also evaluating at all sums of two units from different blocks and at the all-ones vector. A cubic top involving only the active coordinates is always a multiple of Pᵢ+Pⱼ, as is seen by multiplying by the four coordinate forms.

Write C(λ) for the cubic part of H_λ in the pair coordinates. Its coefficients are affine in λ by the total degree bound. No triple with one coordinate in each of three distinct blocks can occur at Ω, since it vanishes at all six pair labels and these affinely span the even-label space. For a coordinate v of a block h distinct from i, the coefficient of Pᵢv in C(λ) is zero at the three pair labels omitting i. These three points affinely span the plane λᵢ=0. Hence that coefficient is λᵢ times a scalar cᵢ(v). At label ij with i,j distinct from h, divisibility gives cᵢ(v)=cⱼ(v). It follows that C(Ω)=Q_Ω ∧ ℓ for some linear ℓ.

Subtract Q_Ωℓ from H_Ω, preserving the inactive values and leaving an ordinary quadratic or lower word R. Write Q=Q_Ω. On Q=0 the sign of G_Ω agrees with the real part of the complex phase i^(Σ Pⱼ), where the exponent uses the ordinary integer sum. On Q=1 this real part is zero. Therefore

    136 − 2b_Ω = Re S,     S = Σ_x i^(Σ Pⱼ(x)) (−1)^R(x),

where x now ranges over all eight pair coordinates. Expand |S|² by the difference of the two arguments. For any fixed difference the derivative of R is affine, so the inner sum factors into four two-bit sums up to sign. For one block of difference (s,t) the relevant sum is a Fourier coefficient of

    i^(ab) · conjugate(i^((a+s)(b+t))),

using binary additions inside the second product. For zero difference its magnitude is at most four. For a nonzero difference its four entries consist of two ones, i and −i. Each Fourier coefficient has magnitude two, since any nonconstant character splits the positions two against two. Consequently

    |S|² ≤ (4+3·2)^4 = 10,000.

This proves b_Ω≥18.

## Equality in the polynomial relaxation

Take H₀=0 and H_Ω=P₁+P₂. At the six labels 12,13,14,23,24,34 take H_ij equal respectively to P₁,P₁,P₁,P₂,P₄,P₄. Each Pᵢ coefficient has even weight on the eight labels, hence degree at most two, giving total degree at most four. The pair restrictions vanish. On Q=0 the all-ones section has errors precisely when the set of indices with Pᵢ=1 is {1,2} or {3,4}. Each pattern occurs nine times, giving b=a+18=18. This construction imposes only the polynomial condition and does not provide compatible Walsh data.
