# Switched u=448 and n=528 at 544, restriction on pure cubics

For v≠0, **a nonzero pure y cubic C in H must be decomposable**, meaning its highest part is the product of three independent linear forms. Also wt V and wt H are each 128 or 192. This leaves the decomposable case open. Use [the notation at 512](pure512.md) and [the second budget](pure448.md). In units of 32 let

    E=6(d−i)+7(k+B).

We have E+6 wt V≤6·284 and 32E+192W+Δ≤31360. In particular Δ≥1536. As usual H is the z difference of V.

The bound wt V<224 follows immediately. In Case 1, d≥64. In Case 2 the polar Tₑ of D on s=m is nonzero on at least six labels. These cost at least 49 units each and the others at least seven, by the parity argument at 496. Hence E≥364. The Reed–Muller low weight theorem of Kasami–Tokura now gives wt V in {128,192}, and the same for H since wt H≤wt V. If wt V=128 then its support is an affine 7-flat, so C is decomposable by the projection argument at 496. Suppose henceforth C is not decomposable. Then wt H=wt V=192 and E≤552. Each section Hₑ has weight at least 12 by the cubic weight gap and the equality characterization at eight. Equality must hold on all labels.

## Nonzero restriction to ker v

If C restricts nontrivially to ker v, we have B≥6. Indeed on s=1+m the parity of the weight of K on Q=0 equals m plus a constant. The contribution from A is m, quadratic corrections contribute nothing by degree on the five bits b, and the contribution from the cubic depends only on its product with the common b polar of Q. Thus d≤(552−7·6)/6=85.

Some D section on s=m has weight four, so its support is a plane. Use the plane argument at 512. Six sections of weight at least eight would give d≥88. Therefore the b polar of the coefficient of s in the cubic lies in the span of the three pair products of its restricted defining forms. Thus C uses at most four linear forms. Every nonzero exterior 3-form in four dimensions is decomposable by duality, a contradiction.

## Zero restriction to ker v

Now C=sP with P of rank four on b. The two restrictions of Hₑ to s levels have polars differing by P. Only one can be nonzero since two nonzero polars would cost at least 16. Thus the b polars of H on each s level belong to the span of P. Since D+H+δ is quadratic, Tₑ must either belong to this span everywhere or be nonzero everywhere. The latter costs d≥128. Hence Tₑ=λP, with λ=L plus an affine bit. Its weight is six, since weight ten would give d≥120. Deducting 6·12·6 leaves **120 units**.

Use the [checker](check_volume448.py). Run `python3 check_volume448.py` with NumPy 2 or later. This is the Case 2 calculation at 496 with the following changes.

* Enumerate the 868 rank-four polars P. For λ=0 the charge outside B is bounded below by 7kₑ. For λ=1, let o be the largest overlap with one of the sixteen weight-12 words having polar P. Deducting the base charge, the lower bound outside B is min(7kₑ−6o, max(24+kₑ,7kₑ−72)), since any larger weight is at least 16.
* The minimum totals are 88, 88 and 76 for v meeting A in 6, 2 and 4 points respectively. In each row 32 choices pass the local test. The checker verifies that the common b polar g in F₀ is then zero or the b polar of Q. Adding Q in the representation of F₀ on Q=0 interchanges these without changing the slope or parity requirements, so retain the sixteen choices at g=0.
* On the ten labels where λ=0 the optimum slope is uniquely zero, and four times the smallest excess for changing this slope exceeds the remaining allowance. On those labels the slope is affine in e because m+λ is affine, so the slope vanishes everywhere there. It is therefore constant on λ=1. For each of its 32 possibilities, keep the two minimum costs for even and odd partial sums of the constants while adjoining one label at a time. Every final odd sum exceeds 120.

This excludes rank four and completes the reduction.
