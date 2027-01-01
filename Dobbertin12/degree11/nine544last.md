# Weight 544 is impossible

Only [one phase](nine544mixed.md) remains, g=244977920 with couplings (1,2,8). Here h translating the last coordinate has slope u. By the [inactive bounds](nine544five.md),

    208≤c≤214,    b₀≤321−208−8=105,    mₙ≥56.

As b₀ is even, Σ mₙ=4b₀≤416<7·60. Fix a cut with mₙ=56. For its fourth form K the contraction by h is nonzero by the earlier derivative test. On this cut no C weight is 0 or 32 by the individual comparison and invariance test. The four polar images Wᵢ agree within each pair at fixed u. For every pair at opposite u levels the sum of the two divided squares has no linear factor. The [checker](check_nine544last.py) verifies these statements about the polars on all seven cuts.

Write Gᵢ=Γ(Pᵢ). At least two C weights are 48 since 48+3·56>214. They must lie at the same u level by the common-contraction argument of the previous section, which only needs absence of a linear factor in the opposite sum. Thus their indices are i=2u and i+1. The two opposite weights are 56 and either 56 or 60. Fix an opposite index j of weight 56.

## Three covectors

Each of K, K+Gᵢ, K+Gᵢ₊₁, K+Gⱼ has a linear factor by Kasami–Tokura. As in [the exclusion of 48](nine544five.md), the factors of K and K+Gₖ all belong to Wₖ whenever both have factors, and their factor spaces meet trivially. Thus each factor of K belongs to all four images, since three indices suffice. These factors and all factors of the three indicated C forms annihilate h, hence divide the common nonzero cubic contraction.

Take a,b spanning the factor plane of K+Gᵢ and l any factor of K. The contraction is necessarily abl in exterior notation. Every other indicated factor belongs to R=⟨a,b,l⟩. The opposite form K+Gⱼ has only one independent factor, since two would span a plane meeting ⟨a,b⟩, contrary to the opposite-sum property. The Kasami–Tokura weight-56 case with just one factor is a sum of two volumes. Its exterior multiplication rank in degree two is at most 20, since a single volume on nine bits has rank ten.

## Recovering K

Choose v with a(v)=b(v)=0 and l(v)=1. Project covectors to the annihilator of v along l. As K vanishes under this projection, the projected Gᵢ is divisible by ab. Hence

    K* = l · contraction_v(Gᵢ)

satisfies ab dividing K*+Gᵢ. The difference K+K* is divisible both by ab and by l, so

    K = K* + abl w,    w(h)=1.

The last condition follows since K* ignores h. In particular every linear factor in R of a translated fourth form K+Gₖ remains a factor of K*+Gₖ.

For every mask n and side u the checker takes each plane ⟨a,b⟩ in Wᵢ and each l outside it in the intersection of the polar images. It chooses v among vectors of weight at most three by solving the three equations with pivot columns. It checks divisibility by ab, then looks for three nonzero factors other than l in R for the second weight-48 form, and one such factor for a possible opposite j. For each remaining choice it tries w modulo R with w(h)=1. In the bit encoding h is the last bit (1024). The last test requires degree-two multiplication rank at most 20 for K+Gⱼ.

For each side the counts are as follows.

| Masks | After ab | After second plane | With opposite candidate | Rank tests | Passing |
|---|---:|---:|---:|---:|---:|
| 1,2,3 individually | 4340 | 604 | 3 | 192 | 0 |
| 4,5,6,7 individually | 2100 | 504 | 0 | 0 | 0 |

This contradiction excludes weight 544. Subject to the earlier degree-nine reductions the remaining weights are 576 and 592 through 1016 in steps of eight. Run with assertions enabled and Python 3.10 or newer with NumPy.

    python3 check_nine544last.py
