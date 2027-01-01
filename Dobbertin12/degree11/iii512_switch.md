# Class III at 584 with u=512 and a y slope in M

**The case n=496 is excluded.** This leaves only n=528 when combined with [the label-only exclusion](iii512_labels.md).

Use its notation and six-bit table with M=s+m₀, where s is linear nonzero in y and m₀ differs from L by an affine word. By the [switched estimates](iii576.md), with Q now replaced by Q+α on each label, we have

    224(k+b)+192(d−i)+192W+Δ ≤ 15872,    Δ≥1536.

Indeed for the partial transforms the sign parity at s=m₀ is the weight modulo two of A on that hyperplane intersected with Q=1+α. As both levels of Q meet A oddly, this parity is m₀ plus an affine function of α. The hyperplane section sizes are 12, 16 or 20. The same nonsingular partial transform argument therefore applies.

If D has a pure cubic then W≥30 and d≥48 as in the switched estimates, impossible. If the y polar of D is constant, K+A also has common polar, so the table gives c≥80. Now 192c+1536>15872.

Otherwise W≥36 by the variation argument of the label-only proof. Restricting D to s=m₀ gives degree at most four on nine bits. If nonzero, d≥32. If its polar on the five remaining bits is nonzero anywhere then d≥64 by affinity. Otherwise every occupied label has restricted weight at least sixteen. With at most two occupied labels we need at least

    192(36+32)+14·224+1536 > 15872

since c costs at least one on each unoccupied label. With three or more, 192(36+48)+1536 already suffices. Thus the restriction vanishes, giving D=M P with the quadratic part of P involving only e, as in the switched estimates. This forces a constant y polar of D, a contradiction.
