# A uniform exclusion for disjoint triples in degree nine

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** In the [degree-nine reduction](../spectral/cubic.md) for a balanced Boolean function on twelve variables of nonlinearity at least 2012, suppose the eleven-bit residue T has weight at least 704. No ten-dimensional affine section of T is affinely equivalent to δ(x)+δ(y), where x,y are disjoint triples and δ indicates the zero triple.

In particular **all 65 [classes at weight 704](triples704.md) fail**. The section need not be minimum. The theorem also removes the same section type from higher weights, including 736 where the opposite section is balanced. It does not remove the other [weight-224 type](nine648.md) with a linear factor.

## Reducing every weight to 55 profiles

Take coordinates x,y,u,z as in the classification, with T=A=δ(x)+δ(y) on u=0. The opposite section differs from A by a quadratic or lower word. Separate the k pairs on the four z bits, reduce the remaining mixed terms to independent slopes d₁,…,dℓ, and retain **all** linear terms. This gives

    T = A + u[Q₂(x,y) + Σ zᵢ dᵢ(x,y) + Σ z_(ℓ+2j−1) z_(ℓ+2j) + L(x,y,z)]

with Q₂ homogeneous quadratic and L affine. No sign-sum hypothesis is needed. In particular L may involve a z coordinate absent from every cubic monomial.

By the [cross-matrix reduction](phase_tri688.md), the cubic terms for given k and d need only be considered up to the rank r of the x,y cross matrix on the separate annihilators of the projections of the slope space. For clarity, a shear of x or y by u clears any internal pair in Q₂. Shifting zᵢ by a linear form adds its product with dᵢ. Using a y form gives the product of the x projection with this form plus internal y terms which can again be cleared. The reverse operation works for the y projection. These moves remove precisely the unwanted rows and columns, and independent basis changes on the complements reduce the remaining matrix to its rank. They preserve the section at u=0 up to a change of coordinates. The lower terms introduced are allowed in L.

If the projection dimensions are a,b and a≤b, the ranks run from 0 through 3−b. The [checker](check_triples704.py) exhausts the slope lists and matches every triple (k,d,r) with a reference.

| k | By number of slopes ℓ, starting at zero | Profiles | New comparisons |
|---:|:---|---:|---:|
| 0 | 4, 6, 9, 8, 5 | 32 | 29 |
| 1 | 4, 6, 9 | 19 | 9 |
| 2 | 4 | 4 | 0 |

The 65 representatives give 41 profiles. Six have direct comparisons at 688. The remaining 35 give one new comparison each. Three additional reference words suffice for all other profiles requiring new work. Reference 65 takes T=A+ux₁. Reference 66 adds ux₃y₃ to model 55. Reference 67 is model 17 at 688. Their weights are 832, 720 and 688 respectively. The [transcript](triples704_checks.txt) identifies the reference for every profile.

## Why the extra linear terms are harmless

Fix a reference T₀ with the required cubic part and first section. By the [common cubic part](../spectral/cubic.md), the odd phase q runs through T₀+g, modulo affine terms, with g any homogeneous quadratic. All changes of the reference coordinates below preserve u and the section A. They can change L arbitrarily. The other reductions of the phase, namely translations of the odd half and changes on coordinates absent from T₀, likewise preserve the common cubic part and leave the actual even section unchanged or in this same family.

Only the following 49 inactive eight-flats are used, together with their translates for the odd costs.

    u=0,   a·x=1,   b·y=1,   a,b nonzero.

In the [section identities](phase576.md) the even polar on the inactive flat is zero. The odd polars are determined by q. No even value on another translate enters these comparisons. The [coupled-direction bound](high640.md) follows from the terms of degrees five and six of the odd correction C, determined by q. For a free direction of T₀ with phase slope v, the projected derivative has fourth part vT₃, independent of L. The same independence holds for the [support moment bound](moment688.md). None of these tests requires a common period of q and the actual T. In particular we use **no quotient-bent pair moment**. If a phase has at most eight effective coordinates modulo affine terms, its absolute Walsh sum is at most 2048·16 by Cauchy–Schwarz, already insufficient for the budget below.

This justifies using the thirteen **direct** [comparisons at 688](phase_tri688.md), numbered 0–2, 5–14, with arbitrary L. Each uses these same 49 cuts and only the indicated bounds. The four [two-pair comparisons at 680](nine680.md) have no unused coordinates. Their weight lower bounds also hold here. These earlier calculations are inputs to this proof.

## New phase covers

Use the [two-block enumeration](high_t672.md) and the [translation shortcut](phase_tri688.md). With coordinates outside the reference core, separate the nonsingular quadratic pairs of g there. Choose a basis on the remaining outside coordinates so that their couplings to the core are independent, discarding unused directions. Translating an outside coordinate by a linear form eliminates products of its slope with that form. Translating the odd half eliminates contractions of the common cubic. All these operations work on the phase modulo affine terms. The [ordinary generator](gen_tri688.cpp) uses linear parts of affine automorphisms of T₀ fixing u. The affine lift cannot exchange the two sections because they differ in weight. It acts linearly on the quadratic correction g modulo affine terms.

For models 40, 46, 54–57 and 66 use a larger group. The [preparation](prepare_tri704.py) lifts triple basis changes to the z variables by the dual action on the slopes, solving for compensating shears to preserve the cubic part. Each resulting substitution h is checked by evaluating on all 2048 inputs. It must be invertible, fix u, and satisfy T₀∘h+T₀=uLₕ with Lₕ affine. Hence its action on g modulo affine terms is

    g ↦ g∘h + uLₕ.

The [extended generator](gen_tri704.cpp) stores the linear part of Lₕ as a twelfth mask and composes the offsets by substitution. The coefficient of u in Lₕ may be dropped since u²=u. In 40 replace x₂ by x₂+y₁, and in 46 replace x₁,x₂ by x₁+y₁,x₂+y₂. Apply the same basis change to the 49 cut normals.

In both generators the first projection has invariant kernel modulo the eliminated terms, checked on basis vectors for the chosen generators. For the extended action its offset projects to zero. Two paths to one projected mask yield a stabilizer by composing one with the inverse of the other. On a fibre these stabilizers act affinely. Pure translations and their conjugates by the selected stabilizers give a subspace of available translations. Quotienting by it and traversing the remaining orbits covers the fibre. The particular subgroup chosen affects the number of records. The counts below do not claim inequivalence.

## Budget and verification

Use the [defect notation and inequalities](high_t672.md). For w≥704 and each even D the allowances are

    D ≥ 1 + 7w/16 + 3b/4 ≥ 309 + 3b/4,
    e ≤ floor(S(1024+D/2)/32) − 128 − 4D,

where b counts the inactive even correction, e=3c+4z₁ is the odd charge, and S sums the largest absolute Walsh coefficients of the phase sign. The upper bound decreases and is insufficient by D=1000. For k=0 begin at D=310 with e≥144. For k=1 the polar dual to the third divided power has rank two, verified from the monomials. The [Gram](upper968.md) and [nine-flat](../spectral/cubic.md) bounds give b≥4 and c≥80, so begin at D=312 with e≥240.

The [first pass](screen_tri688.cpp) uses weight 704, the spectral bound, the maximum and total inactive incidence bounds, and the [pair comparisons](high640.md). Each inactive point lies in at most sixteen cuts. The [second pass](check_phase_tri704.py) imposes the odd support moment floor and restores every admissible defect step. It tests the strengthened incidence bounds, the common derivative and finally the [two-volume comparison](high_t672.md) when the remaining charge cap is below 552.

Of 119,132,362 new records, 105,936,798 pass the spectrum and 98,295 survive the first pass. The second pass excludes all of them.

| Moments | Incidence | Derivative | Two volumes | Left |
|---:|---:|---:|---:|---:|
| 70,969 | 27,281 | 36 | 9 | 0 |

The [counts](phase_tri704_checks.txt) give the model number, masks, masks after the spectrum, masks after pairs, then exclusions by moments, incidence, derivative and two volumes. The last four counts partition the masks after pairs.

Run `bash verify_tri704.sh` with NumPy 2, GNU C++17 and assertions enabled. The [driver](verify_tri704.sh) checks the classification, all profile assignments, and all 38 new comparisons. Use `bash verify_tri704.sh classes` for just the classification and profile assignments, or supply selected model numbers. The earlier input comparisons have separate drivers [at 688](verify_tri688.sh) and [at 680](verify_680.sh).
