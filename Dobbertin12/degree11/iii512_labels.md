# Class III at 584 with u=512 and M depending only on labels

Use the [class III argument](iii576.md), with R=Q+α(e) for a **nonconstant** affine bit α. This is the translation normal form for u=512. Assume M independent of y and translate labels to get M=L or 1+L. We exclude both for both biases. The case with a y slope in M is separate.

In the [paired estimate](switch532.md) use C=152n+63232−112·584−16m−96·512, giving

| M | n=496 | n=528 |
|---|---:|---:|
| L | 17920 | 22784 |
| 1+L | 13824 | 18688 |

Use U=(1−M)R(−1)^F₀. We still have Δ≥1536 by the same partial transform argument since A meets **both** levels of Q oddly, and both levels have size divisible by four.

A pure y cubic of D is impossible. It would give W≥30 as before, and each label of M=0 contributes d at least eight. Each label of M=1 contributes b at least one since K there has fourth part that of A, and lower terms times a quadratic level indicator have even weight. The bounds are therefore

    192(30+80)+224·6+1536 > 22784,
    192(30+48)+224·10+1536 > 18688.

The [checker](check_iii512_labels.py) minimizes the weights of A plus a quadratic on Q=0 and Q=1 for every polar separately, allowing arbitrary affine terms on each level. Individually these minima are at least one and three. Their sum is at least ten. The only pairs with sum at most eleven are

| Minima | (1,9) | (3,7) | (5,5) | (7,3) |
|---|---:|---:|---:|---:|
| Count | 2 | 54 | 54 | 6 |

If the y polar of D varies, the polar of H is nonzero on at least four labels of L=0 and W≥36. Indeed each nonzero quadratic restriction costs at least nine points outside A by the [four-flat intersection check](end584.md). For M=L the polar of D is nonzero on at least four labels with M=0, giving d≥64. The other twelve labels each cost at least 224 since k or b counts on Q=α. This requires

    192(36+64)+12·224+1536 > 22784.

For M=1+L the polar of D is nonzero on at least two labels with M=0. Of the fourteen other labels at least six have α=1, so this requires

    192(36+32)+(14+2·6)224+1536 > 18688.

A constant nonzero polar would already cost 192·16 per label of M=0 plus Δ, also impossible. Thus D is affine on each y section.

Consequently k+b uses a single polar correction to A on all sixteen sections. Indeed use F₀+LR for M=0 and K=F₀+M+D+LR for M=1. Adding LR has no effect on R=0 and on R=1 it adds the constant L for that label. In either word the LQ term in B cancels. The table gives k+b≥80, so 224·80+1536 leaves only M=L, n=528. There k+b≤94, so only the four displayed pairs are possible.

We have d=0. Otherwise some label in M=0 has d at least 32. Its cost is at least 192·32 in place of its minimum at most 224·7. Even 224·80+1536+192·32−224·7>22784. Thus the measured word on all labels is K. The y slopes of K+A are affine in e plus a multiple of L since the y slopes of D are quadratic or lower and vanish on L=0, as in the [previous comparison](iii576.md).

The total slack above the minima is fourteen points. On either α level, L restricts to a quadratic of polar rank two. Hence if the slope vector has a nonzero L coefficient, it must differ from any fixed slope on at least two labels of **each** level. If the vector is affine and varies within a level then it varies on both, differing from a fixed slope at least four times per level.

For (1,9) or (7,3) the smaller minimum has a unique slope and every other slope costs at least ten more by the checker. For the other two pairs both minima have unique slopes and a change costs at least four. The preceding counts exclude any variation within a level. On each level the common slope must minimize, since even a two-point increase repeated eight times is too much. A change of constant above a minimum costs at least fourteen, so at most one occurs and only for (7,3) on Q=0.

Finally n=528 forces wt(α+L)=6 by the two weights of Q. For each allowed polar, each minimizing slope pair, and all such α, the checker forms U from the minimizing words, using K=F₀ on M=0. Without a flip Δ≥8496, above 22784−224·80. With one flip Δ>1728=22784−224·94. This proves the exclusion.

Run `python3 check_iii512_labels.py` with NumPy 2 and assertions enabled. The array named R in this checker stores Q alone and the level selection is applied in forming U.
