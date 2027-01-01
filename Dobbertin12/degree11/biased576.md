# Fixed radical at weight 576

The [balanced fixed-radical argument](progress560.md) already rules out t=1024. For t=992 or 1056 and J constant on the radical, take the [notation and inequalities at 552](biased552.md) and the [sixteen core models](form288.md). The two allowances b(n)=136n+63488−112·576−256 are 66176 and 70528. The [constant-one proof](genone.md) covers this weight. With constant-zero difference L of F the discrete estimate caps h at 113 and 121 respectively.

For nonconstant L the residual bounds R for (n,n′) in lexicographic order are 18304,15232,23168,20096. A nonzero D′ gives

    2a = wt D′ + wt(B+D′) − 288 ≥ 128+232−288 = 72.

If d>0 and D′=0 the price is at least 29056 by the quadratic minimum. Otherwise d>0 implies d≥96 or d=64, requiring respectively at least 192·132+224·20 or 19136+192·36 by the six-flat estimate at 552. All exceed 23168. Hence d=0, so 224h+192a+Δ≤R with h≥66. Thus a≤43. For nonzero D′ the formula gives wt(B+D′)≤246, hence only the [weight-232 model](quartic10.md) is needed, using a≥36. For zero D′ use a=0 and all sixteen models at 288.

The [checker](check_biased576.cpp) uses the [six plus four split and affine hyperplane test](aff528.md), transporting the model by the translation argument at 552. At n′=496,528 the nonconstant limits on h are 103,89 for weight 288 and 72,58 for weight 232. The constant-zero scan finds 78 corrections at n=496 and 474 at n=528. The least costs are 73488 and 75840 respectively, both excessive. All nonconstant tests reaching the transform comparison have n′=496, distributed as follows.

| Model | Corrections | Hyperplanes | Least excess |
|---:|---:|---:|---:|
|1|2|2046|3904|
|2|2|2046|3904|
|4|2|2046|3136|
|14|6|6138|832|
|16|2|2046|4224|
|232|2|2046|5248|

Every excess is positive. Thus the fixed-radical cases at w=576 are impossible. Compile with GNU C++17 and optimization beside check_aff528.cpp and model288.hpp. Keep assertions enabled.
