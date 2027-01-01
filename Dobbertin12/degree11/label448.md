# Ten labels at u=448 with a pure cubic

In the [label model](label544.md) at w=544, take u=448 and wt M=384. We show H has no pure y cubic. Translate independently as before to take M=L and q=Q+L. Thus n=496. Use the [switched definitions](switch544.md) with α=ℓ=0. The ten labels on L=0 contribute to k and d, the six labels on L=1 to p, as in the label model. We require

    192(W+d−i)+224(k+p)+Δ ≤ 28544.

At each y frequency the partial transform of U is 2 mod 4 on L=0 and zero on L=1. Indeed there are 28 points in Q=1 with an odd number of sign changes by the degree-six coefficient of AQ. Thus the [transform bound](pure512.md) gives Δ≥1536. On each label kₑ or pₑ is odd by the same argument on Q=0.

Suppose D and H have a nonzero common y cubic. Then d≥80 and W≥40 by the cubic minimum and the half-weight estimate outside A. Subtracting these charges and Δ≥1536 leaves, in units of 32,

    6(W−40) + 7p + Σ (6(dₑ−8)+7kₑ−6iₑ) ≤ 124,             (1)

where the sum uses the ten labels. Every summand is at least kₑ, so p≥6 leaves at most 72 units after the ten minima. At most three dₑ can exceed eight by the gap to twelve. Thus the common cubic is a product of three independent linear forms. Each minimum Dₑ indicates a three-flat of that direction.

In fact every D section on all sixteen labels is one of these eight parallel flats plus an affine word. Relative to a fixed flat the quadratic parts are affine in e. Modulo the span of the three pair products of its normals this family vanishes at seven or more of the ten labels. Every nonzero affine bit occurs at least four times among them. All eight changes in that span arise from the eight translates.

Write F₀=A+LQ+g plus terms affine in y, with g homogeneous quadratic in y. If W≥50 then (1) forces the minimum of kₑ to be one, hence g has polar zero or that of Q by the [section minima](switch512.md). Otherwise some Hₑ on L=0 has weight at most four outside A, thus total weight eight by the half-weight estimate. Its flat meets A in four points and is their affine span. There are two types under permutations of the seven nonzero circuit points, according as this span contains the origin or not. Take normals with binary masks (3,5,9) or (1,2,4), respectively.

For each type the [checker](check_label448.py) tries all 32768 g. Bound pₑ by the minimum on Q=0 of A+g plus one of the eight parallel flats and an affine term, using K=F₀+M+D+LQ. For kₑ try each affine correction to A+g on Q=0, with o the greatest overlap of its support there with a parallel flat. The summand in (1) is at least

    min(7kₑ−6o,24+kₑ),

using separately dₑ=8 or dₑ≥12. For each flat type sixteen polars pass the test ignoring overlaps, and only zero and the polar of Q pass with overlaps.

Absorb a possible Q into an overall sign on the transform support. On Q=0 a deviation from the optimum A now costs kₑ≥15 and thus at least 39 in the summand, since o≤8. Two deviations would cost at least 76 extra. The y slope is affine in e and so cannot deviate just once. A complement costs kₑ=35 and the summand is at least 7·35−48 by iₑ≤dₑ. Thus U agrees up to sign with (1−L)Q times the sign of A. Its penalty is 7296, more than 1536+32·72. This proves the assertion.
