# Biased parity, fixed radical at weight 560

Take t=992 or 1056 and w=560 with J independent of the radical coordinate. Use the notation and argument [at 552](biased552.md). The new allowances b(n)=136n+63488−112·560−256 are 67968 and 72320 respectively. The same constant-one exclusion applies. For zero difference L the [checker](check_biased560.cpp) gives the following minima through the discrete caps on h. All exceed the allowances.

| Model | n | Limit | Corrections | Least middle expression |
|---:|---:|---:|---:|---:|
|1|496|121|14|74944|
|1|528|129|116|80128|
|2|496|121|20|73152|
|2|528|129|200|81088|
|3|496|121|6|73120|
|3|528|129|2562|76576|

For nonconstant L the four residual bounds R in the same order are now 20096,17024,24960,21888. A nonzero D′ has a≥(128+232−280)/2=40. If d>0 and D′=0 the cost is at least 29056 as before. If d>0 and D′≠0 then d≥96 costs at least 192·136+224·20 and d=64 costs at least 19136+192·40. These bounds exceed 24960. Thus d=0, h=k+e≥66 and 224h+192a+Δ≤R.

For nonzero D′ we need a≤53, implying wt(B+D′)≤258. Only weight 232 remains. Use a=40 there as a lower bound. For D′=0 use the [three models](form280.md) directly and a=0. The same ten-bit comparison gives the table below. The last column counts the cases left after charging Δ.

| B′ | n′ | Limit | Corrections | Hyperplane tests | Least excess | Remaining |
|---|---:|---:|---:|---:|---:|---:|
|1|496|111|6|6138|2656|0|
|1|528|97|0|0|—|0|
|2|496|111|4|4092|1664|0|
|2|528|97|0|0|—|0|
|3|496|111|6|6138|−192|20|
|3|528|97|2|2046|3232|0|
|232|496|77|2|2046|4224|0|
|232|528|63|0|0|—|0|

In all twenty remaining comparisons D′=0 and D vanishes on L=0. Hence D is the product of L and an affine word. Apply the [odd-channel bound](aff528.md) on L=1 with K=A+L+D. Translation into the model coordinates leaves K on T′=0 unchanged after absorbing the quadratic or lower terms, so it preserves the sign pattern used on this hyperplane. All twenty comparisons fail. Thus neither biased parity is possible.
