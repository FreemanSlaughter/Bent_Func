# Weight 1024 with two independent components of M

All 33 profiles with m=2 in [the single cubic screen](cubic1024.md) are impossible. This includes both dimensions of the full polar span, two and three.

Use the notation of that screen. The M polars are independent in all these profiles. Let h be the minimum half-rank among H+c·M for two-bit c. Replace w by w+cz to attain that minimum on H. This preserves [v=0], q, M, the section means and Q. Thus h=0 is the full polar dimension two case. Write δ=H+ℓ and

    E = Σ_x (D+V²/4)/28.

We need J*+E≤320. The [three-polar estimates](three.md) and the earlier two-polar estimates give J*≥170 in all the profiles since at least one M polar has rank at least four. They give 174 if any M polar has rank at least six. We retain higher bounds from the earlier screen. For types 22,22,22 take 174 for h≤1 and 178 otherwise. For types 13,22,31 with h≥2 take 182.

## Signed tests

For each w frequency i use Y₀(i),Y₁(i) for the normalized w coefficients of X at z=0,1. Put Zⱼ(i)=γYⱼ(i), using the same affine γ at all four frequencies. Two tests are used.

* For a=0,1 the pair of sums of Z₁(i), Z₀(i) against the sign of aδ has absolute values summing to at most 256·2^(ah). Indeed an affine sign gives 256 by the scalar calculation. Expand the extra sign in characters, using its normalized Fourier absolute sum 2^(ah) by quadratic rank.
* For a two-bit b use the sums of Z₁(i) on q=0 and Z₀(i) on q=1 against the sign of b·M. Their absolute values sum to at most 128(2^r+2^s), where r,s are the half-ranks of b·M and b·M+q. This is the restricted test of the scalar calculation with the mask b·M.

Group x by q, the two-bit value m' of M and Q. Their counts follow by the character inversion in the screen. Use the same active and inactive lists as there, now retaining all four w coefficients. For each group allow δ freely and use a flag e' equal to A+ν on q=0 and A+H on q=1. The active constant bit below includes ℓ. The inactive constant bit does not, as both signs of each allowed inactive value occur.

| q | Required identity | Active constant | Inactive constant |
|---|---|---|---|
| 0 | p=Q+ν | e'+ν+δ | e'+ν |
| 1 | e'=p+1+ν+Q+δ | p+1+ν+Q | e' |

In both sections include m'·w and include [w=0] precisely on z=0. Retain only pairs with Z₀(0)+Z₁(0) equal to −1 modulo four.

Each row of [the verifier](check_span8.py) supplies a scale and signed multipliers. Begin with D+V²/4 times the scale. Subtract the first two multipliers times the flags of p₁+d₀ and d₀, and add the third times U². For each full or restricted test subtract its two weighted terms in the order z=1,0. Minimize in each group and add the minima with their counts. Add back the two count charges using the earlier lower bounds and subtract the third multiplier times 64·256. For each test subtract its bound times the larger absolute multiplier. Dividing by the scale and 28 gives a lower bound on E. All arithmetic in the check is integral, using an additional factor four to clear denominators.

## Reproduction

    c++ -O3 -std=c++17 -DDETAIL_M2 check_cubic1024.cpp -o detail
    python3 check_cubic1024.py | ./detail | python3 check_span8.py

The flag prints every surviving assignment of the four Q+c·M rows instead of retaining one per profile. After t and the M rows the columns are the old J* floor, n,u, the lower bounds for p₁+d₀ and d₀, the four rows for Q+c·M and the old excess over 320 in units of 1/44800. The 33 profiles give 41 assignments. Updating the general J* floors removes 35 using the old tests. The table gives the remaining six with E rounded down. The two entries in a split column are for h≤1 and h≥2 respectively, using 1 and 4 as upper bounds on h.

| t | M types | Q type | J* at least | E at least |
|---|---|---|---|---|
| 120 | 14,40,41 | 40 | 182 | 139.57 |
| 136 | 13,13,22 | 22 | 170 | 150.18 |
| 136 | 13,22,23 | 22 | 170 | 152.28 |
| 136 | 13,22,31 | 31 | 174 / 182 | 152.30 / 138.38 |
| 136 | 22,22,22 | 14 | 174 / 178 | 152.73 |
| 136 | 22,22,22 | 31 | 174 / 178 | 147.18 / 142.33 |

Every sum exceeds 320.
