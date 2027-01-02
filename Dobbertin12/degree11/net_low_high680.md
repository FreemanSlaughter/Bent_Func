# Cubic compatibility on the four-pair model at 696

Use the [model with minimum section 288](high680.md) and the [inactive bound](net696inactive.md). This note handles the last two projections when the common fourth part K is zero. The incoming bounds are as follows. A projection records the quadratic part of the phase in the eight pair coordinates at label zero.

| Projection | Extra cross term H | Upper bound on e | Resulting upper bound on c |
|---:|---|---:|---:|
|134217728|0|431|143|
|134217730|x₁x₂|491|163|

Write Pᵢ = xᵢyᵢ, with the pairs ordered x₁,y₁,…,x₄,y₄ after the three label bits. In the notation of the inactive bound let τ = λ + (0,0,0,1), so τ ranges over the four singleton and four triple subsets of {1,2,3,4}. In these coordinates the odd phase has the form

    q_τ = Q_τ + ℓ_τ + constant,     Q_τ = H + Σ_{i in τ} Pᵢ.

Here ℓ_τ is linear in the pair coordinates, with coefficients affine in the independent label bits. In particular the coefficient of a fixed coordinate v is a function L(τ) affine on the odd-weight labels. Constants in q_τ may depend quadratically on the labels.

## Small weights force periods

On label τ the fourth part of the odd correction C is the divided square of Q_τ because K = 0. The following facts concern words in eight variables.

* At polar rank two this fourth part vanishes, so a positive weight costs at least 32.
* At rank four it is a volume, so the weight is at least 16. At weight 16 the support is a four-flat, and the word ignores the polar radical. Indeed the four independent equations of the flat span the factor space of the volume.
* At rank six it is the sum of the three pairwise products of three disjoint pairs, in suitable coordinates. It has support dimension six and no linear factor. This follows by contraction and exterior multiplication with each basis vector. The [low-weight types](finish656.md) below 32 have a linear factor or, at weight 30, use eight coordinates. Thus the weight is at least 32. At weight below 40 the word ignores the polar radical. In fact a nonzero derivative along a radical direction would be at most quadratic on seven bits, of weight at most that of the word. It must then have weight 32 and support an affine five-flat. Its preimage costs at least 32. A point of support outside the preimage would lie on a disjoint seven-flat costing at least eight more. If the entire support lies inside the preimage, the section has two affine factors, impossible for the fourth part.

For H = 0 the four singleton sections have rank two and the triples have rank six. The latter cost at least 128, so c ≤ 143 forces all four singletons to vanish. At least three triples have weight below 40, since two exceptions would require c ≥ 144.

For H = x₁x₂, the singletons 1 and 2 have rank two, the singletons 3 and 4 have rank four, and all four triples have rank six. This follows by completing one pair when only one of 1,2 is present, and by nonsingularity on the first two pairs when both are present. Now c ≤ 163 forces the first two singleton sections to vanish, the next two to have weight 16, and all four triples to have weight below 40. Here the [weight gap](cubicfactor.md) excludes weights strictly between 16 and 24.

## A cubic constraint on each omitted pair

In the case H = 0 take any h whose complementary triple has weight below 40. For H = x₁x₂ take h = 3 or 4. All four sections on τₕ = 0 ignore both coordinates of pair h by the preceding argument. Fix one of these coordinates v. For i ≠ h consider the coefficient of Pᵢv in the section C_τ.

Expand the phase in monomials. As in the [integer lift](b21_672.md), the correction C differs from the sum of products of distinct pairs of phase monomials by a word of total degree at most four. Hence the coefficient under consideration from that word is affine in τ. For the pair-product sum, one can first specialize the phase to the section and combine repeated monomials. Indeed removing two identical monomials affects this sum only by their product, of section degree at most two. No quadratic in Q_τ uses v on this face. Thus the only contribution to Pᵢv from the pair-product sum is τᵢ L(τ).

The four coefficients of C_τ are zero. Summing over the face cancels the affine part. The two labels with τᵢ = 1 there are singleton i and the triple omitting h. It follows that L takes the same value on these two labels. Varying i shows L constant on the face. Equivalently its linear part in the labels is zero or the linear part of τₕ.

Consequently at least three pairs obey this slope constraint in the first projection. In the second projection both pairs 3 and 4 obey it.

## Short spectral check

For each pair separately, translating xᵢ or yᵢ in the odd half changes the other coordinate's slope by the linear part of τᵢ. This only adds affine terms elsewhere, including from H. Such translations and adding affine words preserve the absolute Walsh multiset. Thus each constrained slope can be set to zero and each unconstrained slope has four representatives. The three label-label coefficients allow eight choices.

For H = 0 there are 1+4·15 = 61 reduced slope lists. For H = x₁x₂ there are 4⁴ = 256. The [checker](check_net_low_high680.py) transforms all 488 and 2048 resulting signs. The [inactive bound](net696inactive.md) gives b ≥ 18 and hence the even defect d₀ ≥ 320. With S the sum of the largest 1184 absolute coefficients, the [phase inequality](phase576.md) and its monotonicity give

    e ≤ floor(S/32) − 1408.

The respective maxima are 333 and 433. But the three rank bounds above require e ≥ 3c ≥ 384 and 480 respectively. This excludes both projections. Run `python3 check_net_low_high680.py` to repeat the small spectral check.
