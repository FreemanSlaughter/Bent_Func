# The common two-dimensional radical at weight 384

All 30 remaining [weight-384 rows](cosets.md) in which both quadratic sections have the same radical are impossible. This step uses that the common radical has dimension two, so that the Walsh support of the entire odd phase is an affine hyperplane.

Retain the [factored notation](cubicfactor.md). The two polar forms U,V have rank eight on the ten-bit space of a section, and their sum has rank four. Write T=zR with R=u₁u₂+u₃u₄. Write A=B₀, where Bᵢ and Cᵢ are the z sections of B and C. Denote the weight of A by a, and the two C weights in increasing order by d,e with c=d+e. Put b′=wt(B₁ on R=0). By removing an affine phase as before, one of the common radical coordinates h can be taken absent from q. The other occurs as a partner of z. Thus r is a bent sign on the ten coordinates other than h and R ignores h.

Put Dᵢ=ΔₕBᵢ, Eᵢ=ΔₕCᵢ on nine bits. Write D,E for the corresponding words including z. As in the factored argument they are cubic or lower and D+E is quadratic or lower. In particular D₀+D₁ and E₀+E₁ are quadratic or lower, while D₀+D₁+E₀+E₁ is affine. These facts also follow directly from the fourth-order residues on all four sections. Their fourth parts are a common term plus the respective corrections 0, Γ(pol R), Γ(U), Γ(V), none of the latter involving h.

## Two minimum corrections

Seven rows have d=e=64. They would express J=Γ(U)+Γ(V) as the sum of two decomposable four-forms, since each C is a minimum quartic. The [common-radical argument](cubicfactor.md) gives J exactly eight supporting coordinates. Thus the two four-forms would be volume forms on disjoint four-dimensional covector spaces, both in the annihilator of the common radical. Pass to the eight-dimensional quotient, in which U,V are nonsingular.

Write P=U+V, W=im P and K=rad P, so W is the annihilator of K and both have dimension four. For x in K, contraction gives

    ιₓJ = (ιₓU) ∧ P,

using J=U∧P+Γ(P). If ιₓU lay outside W this three-form would have exactly five supporting coordinates. Indeed in paired coordinates for P it is an independent factor times the sum of two pair products. Yet a contraction of the sum of two disjoint volumes has support dimension zero, three or six. Consequently ιₓJ belongs to the third exterior power of W for every x in K, and all double contractions by two vectors of K vanish. For a sum of disjoint volumes this implies each of the projections of K onto the two dual four-spaces has dimension at most one, since two independent vectors contract a volume to a nonzero two-form. This contradicts dim K=4.

## Cost on the active pairs

Let z₀ count zeros of Y₀, z₁ count Y₁=r, and j count |Y₀|=2 on T=1. Let Z denote the previous lower bound on z₁ obtained from d,e alone in the [section comparison](cubicfactor.md). Define

    K₀=17368−35·384/2−30a−27c−36Z.

The [moment on the phase support](cubicflat.md) yields

    K₀ ≥ 30b′ + c−wt E + wt D₀ + wt(D₁ on R=0)
         + 9(192−wt(D₁ on R=1)) + 12j + 40(z₀−1) + 36(z₁−Z).    (1)

Indeed in that argument d₀=168+3(a+b′)/4+j/2+z₀ and d₁=3c/4+z₁. The key lower bound for 16m counts the off-active D positions and charges nine per active h-pair with D₁=0, less 8j. Such a pair has equal entries of magnitude six unless one is exceptional, since its entries agree modulo eight. There are 192 active pairs. Substitution in 18η−16m≥4d₀−128+c−wt E with η=2(480−d₀−d₁) gives (1), retaining the coefficient nine. All terms on the right are nonnegative.

The [checker](check_common384.py) makes the following small numerical comparisons on the other 23 rows. A light comparison has the meaning in the [rank-eight test](cubicflat.md). When it applies, A and the corresponding C section ignore h.

* We have K₀≤712. In the absence of any light comparison, K₀≤328.
* Set K₁=K₀−c if both comparisons are light, otherwise K₁=K₀. Then K₁≤556. This bound can be used for all terms of (1) other than c−wt E, since both light comparisons force E=0.
* Every C section of weight at least 128 whose comparison is not light has weight below 160, and its row has K₁≤232.
* We have a≤184.

First D₁ vanishes where R=0. Indeed wt((1+R)D₁)≤b′. If there is a light comparison then D₀=0 and D₁ is quadratic or lower, so a nonzero product costs at least 32, contradicting 30b′≤712. Otherwise the product is of degree at most five and hence would cost at least 16, contradicting 30b′≤328.

Split the nine coordinates into u and the remaining five. The cubic D₁ vanishes for R=0. All coefficients of monomials in the remaining bits, viewed as functions of u, vanish there too. Thus terms involving at least two remaining bits are absent, since an affine word supported on six of sixteen positions is zero. The coefficient of each remaining linear monomial is zero or R. Indeed a quadratic vanishing at all u with R=0 has no constant or linear terms by the zero and unit inputs, no mixed pair terms by evaluating at the corresponding weight-two inputs, and equal pair coefficients by the all-ones input.

Consequently D₁=P₀(u)+Rℓ with ℓ linear on five bits. A nonzero ℓ would miss 96 active pairs. Otherwise the number missed is a multiple of 64, since P₀ is cubic or lower on four bits, of even weight. As 9·64>556, (1) proves D₁=R. Hence D₀ and both E sections are quadratic or lower.

## The final cost

Suppose some Eᵢ is nonzero. Its weight is at least 128 and at most wt Cᵢ, so this is a non-light comparison and wt Cᵢ<160. The quadratic weight formula forces Eᵢ to indicate an affine seven-flat. In fact Cᵢ is supported on its preimage, an affine eight-flat. At least 128 points are needed above the seven-flat. A point outside its preimage would lie on an affine hyperplane disjoint from the preimage, costing at least 32 additional points by the quartic minimum there.

On each of the three hyperplanes defined by a nontrivial combination of the two normals with the opposite value, Cᵢ therefore vanishes. The polar of that phase restricts to rank at least six, so each such hyperplane contains at least eight points with Y₁=r, by the [zero indicator argument](../spectral/zero.md) on eight parallel nonsingular six-flats. Each point is counted at most twice. Since the previous lower bound Z charged zero for this section of weight at least 128, we now have z₁−Z≥12. This contradicts 36·12>232.

Thus E₀=E₁=0. It follows that D₀ differs from D₁=R by an affine term. Its weight on nine bits is at least 192 by the rank-four quadratic formula, contradicting wt D₀≤a≤184. This excludes all 30 rows.
