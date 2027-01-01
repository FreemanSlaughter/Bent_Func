# Switched u=448 at 544 with n=496 and a pure y cubic

In the [biased switched model](switch544.md) with v≠0, u=448 and n=496, **H has no pure y cubic**. Use s,m,b and Cases 1 and 2 of [the proof at 512](pure512.md). Here α=0, R=Q, and the budget is 26496. As before k,i count F₀ and F₀D on Q=M=0, and B counts K on Q=0,M=1, using totals unless a label is specified.

## A second budget

For any of the switched parameters one also has

    192(wt V+d−i)+224(k+B) ≤ 192n+6912−56(512+u).                 (1)

Indeed Z* has fourteen normalized Walsh coefficients of magnitude one half and no others. The y term 2⌈wt y/2⌉−3 equals (1−Σχᵢ−Πχᵢ)/2 for the six coordinate signs χᵢ. The z term has six half coefficients by the four-bit transform of S. Multiplication by χ preserves these magnitudes. Since each normalized coefficient of Z has magnitude at most one half,

    2⟨Z,Z*⟩−‖Z*‖² ≤ 7168.

The pointwise inequality (Z−Z*)²≤256−192V follows because Z−Z* is a multiple of eight with magnitude below 24. Thus ‖Z‖²≤2048·256+7168−192 wt V. Meanwhile ‖X‖² is bounded by 2048·256+136n, less the origin charge 256, the 112 per inactive M=1 pair and the [paired costs](switch532.md) 224(k+B)+192(d−i). Indeed for an active M=0 pair with D=1, one entry has magnitude at most 10, costing at least 224 even without the sign test. There are (512+u−n)/2 inactive M=1 pairs. Parseval gives (1).

Here (1) says wt V+d−i+7(k+B)/6≤252. Suppose H has a pure y cubic C. Then V is nonzero of degree at most four in eleven variables. By the Reed–Muller minimum and weight gap it has weight 128 or at least 192.

* In Case 1 we have d≥64, so wt V≤188.
* In Case 2 let Tₑ be the polar of D on s=m and r the number of labels where it is nonzero. Then r≥6. On each of these labels 6dₑ+7(kₑ+Bₑ)−6iₑ≥49. Indeed dₑ≥8, and kₑ+Bₑ≥1 since the two sections are A plus quadratics on Q=0 at opposite s values. The sections at s=0 have odd weight by the single A point on Q=0 and the five-bit degree rule. On all other labels the same expression is at least seven by the odd cₑ or a nonzero dₑ. Thus (1) would require 6·192+6·49+10·7≤6·252, which fails.

## An affine flat forces W≥48

Consequently V indicates an affine 7-flat. Its projection forgetting z is injective since otherwise H=0, so H itself indicates an affine 7-flat, with z on V given by an affine word. Each y section of H is nonempty by the common cubic. The fibers are parallel 3-flats translated affinely with e. In particular C is a product of three independent forms in its highest part. In Case 2 this forces rank two for P.

The eight points of A form an affine circuit spanning the six-space. Thus a 3-flat meets A in at most four points. If a translate meets four, every other translate meets at most one. Indeed two points on another translate would give a pair sum in the direction of the first four, hence a dependence on at most six points of A. On L=0 each label costs eight minus the intersection size. If no translate meets four, W≥50. If the translates vary, a nonconstant affine coordinate of their coset parameter differs from that of the favored translate on at least four of these ten labels, so W≥52. For a constant 3-flat the ten labels cost at least 40. On L=1, for each of its eight points y the six J values on V sum to one modulo two, since the six labels form an affine circuit and δ occurs once. At least one is zero. This adds eight as claimed.

## Finishing both cases

In Case 1 the base charge is 192(48+64)+1536, leaving **108 units of 32**. The proof at 512 now applies to the b polar modulo the three-dimensional span of pair products, since six nonminimum sections would already add 144 units. In Case 2 ten nonzero polars would cost at least 192(48+80)+1536+6·224>26496. As at 512, Tₑ=λP with λ of weight six. The base charge is 192(48+48)+1536, leaving **204 units of 32**.

Apply the same label tests as at 512, with one refinement. Since iₑ≤dₑ, the local cost after removing the base charge for dₑ is at least 7(kₑ+Bₑ) minus that base charge in units of 32. Take the maximum with this lower bound. Translation of e normalizes m to L or 1+L as determined by n. This preserves the slope and odd constant conditions. In the sign for Δ it replaces L only by an affine modification, preserving absolute spectral sums.

For every choice passing the local bound the [checker](check_pure448.py) verifies that on the ten labels outside L the common best slope is unique. Four times the loss at the next slope exceeds the spare allowance. The actual slope is affine in e plus a fixed vector times m. On those ten labels it must equal the optimum everywhere, since otherwise at least four discrepancies occur. Hence it is also constant on the remaining six labels. Test all 32 slopes there and all affordable choices of constants of odd sum. On s=m the sign exponent for U on Q=1 is A+g+aₑ+L. Evaluate Δ exactly with p=216 and charge Δ−1536 above the base.

| Case | v hits A | Minimum local total | Passed locally | Exact Δ tests | Survivors |
|---|---:|---:|---:|---:|---:|
| 1 | 6 | 48 | 70 | 0 | 0 |
| 1 | 2 | 48 | 70 | 0 | 0 |
| 1 | 4 | 52 | 88 | 0 | 0 |
| 2 | 6 | 76 | 30 | 720 | 0 |
| 2 | 2 | 76 | 30 | 720 | 0 |
| 2 | 4 | 136 | 4 | 96 | 0 |

Run `python3 check_pure448.py` with NumPy 2 or later.
