# The biased fixed-radical cases at 568

At t=992 or 1056 let w=568 and assume J ignores the radical bit. Use the notation and deductions of [the biased proof at 552](biased552.md), with the [weight-284 classification](form284.md). The two allowances at n=496,528 are now 67072 and 71424. The [constant-one exclusion](genone.md) applies. For constant-zero difference L of F, the discrete estimate bounds h by 117 and 125 respectively.

For nonconstant L the four residual bounds R in the same order are 19200, 16128, 24064 and 20992. With nonzero D′ the cubic minimum and ten-bit quartic bound give

    2a = wt D′ + wt(B+D′) − 284 ≥ 128+232−284 = 76.

If d>0 and D′ is zero, the charge is at least 29056. If d>0 and D′ is nonzero, then d≥96 or d=64. The first requires at least 192·134+224·20, and the second at least 19136+192·38. All three exceed 24064. Thus d=0. Now 224h+192a+Δ≤R with h≥66 forces a≤48. For nonzero D′ this gives wt(B+D′)≤252, so only the weight-232 model is needed with a≥38. For zero D′ use the five weight-284 models with a=0.

The [checker](check_biased568.cpp) repeats the [weight-560 procedure](biased560.md), including the hyperplane sign test where necessary. At n′=496 and 528 the affine-case limits on h are 107 and 93 for weight 284, or 74 and 61 for weight 232. Compile with GNU C++17, optimization and assertions enabled.

The table combines the two constant-zero tests and the nonconstant test. The two cost minima use n=496 and n=528 respectively. The affine tests use n′=496, since no eligible correction has n′=528. The last column is the smallest excess over R after charging Δ and the indicated lower bound on a.

| Model | Minimum at 496 | Minimum at 528 | Affine corrections | Hyperplanes | Least excess |
|---|---:|---:|---:|---:|---:|
|1|75648|77776|6|6138|3008|
|2|74656|78576|4|4092|3008|
|3|75024|80848|4|4092|2560|
|4|76064|80800|6|6138|4576|
|5|75872|79792|2|2046|4032|
|232|—|—|2|2046|4736|

The first two columns exceed their respective allowances, and all affine excesses are positive. The odd-channel refinement is therefore unnecessary. This excludes both biased fixed-radical cases. Together with [the varying exclusion](vary568.md) and [the earlier balanced fixed-radical argument](progress560.md), it eliminates weight 568 for all t.
