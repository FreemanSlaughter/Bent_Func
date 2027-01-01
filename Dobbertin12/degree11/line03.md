# Nine line profiles with affine radical and two independent label polars

We exclude 33 detailed rows in nine profiles of [the line comparison](detline1088.md). The matrix line of J meets zero. The residual radical projection of F has type 03, the polar span has dimension two and one projection has type 12 or 21.

## Precise input and units

Use the notation and ceiling 3264 from that comparison. Let P,R be the residual polars of the v,u labels V,U of F, and use the type triple of P,R,P+R. Write n for the active size of the t=0 class, m=136−n for that of t=1. Write Q=A+B+C where A,B,C are the three disjoint pairs on six variables, with z the seventh residual bit. Normalize

    T₀=1+Q+[n=64]z,     T₁=1+Q+[n=72]z.

Indeed translate the six coordinates to remove their pure linear terms and shift z by an affine function of them and a constant to absorb the remaining mixed and class terms. The weight-72 class fixes the constant there. Use the separate class origins of F,J. Translate internal u,v by common affine functions of the residual variables to make V,U independent of the class bit, allowing arbitrary constant differences if preferred. The analogous labels of J are also independent of the class up to constants, since the changes of slope agree. The common quartic of the index constants in F,J remains Γ(Q)+tzQ where Γ is divided square. Their residual cubics agree on corresponding physical classes, since F+J has degree at most two. The translations preserve the sign estimates since on a fixed internal frequency they modulate its sign by a character.

Run [the checker](check_line03.py) with the [product table](check_detproducts.cpp) on standard input. It replays the earlier comparison and prints every affordable mixed choice for the v,u plane. Only radical zero in both classes of F survives. A nonconstant parity target costs too much on the two active sets together, and constant nonzero parity in either class costs at least 384. Consequently there is no odd parity over the whole internal cube on active sets.

In the notation of the [paired transfer](detline1088.md), let S be the residual polar of the mixed correction, and H=S+P+R. On t=1 write

    E=D+T₁H′,   D=F₁+VU,   pol(H′)=H,

where F₁ here means the index constant in F. Then E is the inactive discrepancy or the active mixed parity, respectively, and its fourth part is Γ(Q)+PR+QH. Each w slice gives the same word since active parity vanishes and the radical bit is zero. For e=wt E and p its active weight, charge 14e−2p. This is in addition to the frequency terms. The checker gives the following data, with pairs recording the active zero-label count s at t=0 and a remaining allowance L.

| Types | n | H type | (s,L) |
| --- | --- | --- | --- |
| 12,12,21 | 64 | 21 | (0,24), (12,56) |
| 12,12,21 | 72 | 21 | (2,24), (2,40), (10,120), (14,72), (18,8) |
| 12,12,22 | 72 | 21 | (10,24) |
| 12,21,30 | 64 | 30 | (0,104), (0,216), (0,328) |
| 12,21,30 | 72 | 30 | (0,144), (0,256), (0,368) |
| 12,21,31 | 72 | 30 | (0,160) |
| 21,21,21 | 64 | 30 | (4,88) |
| 21,21,21 | 72 | 30 | (2,152), (6,104) |
| 21,21,22 | 72 | 30 | (2,104) |

In computing L, retain the original F baseline including 14s and 5m, the active mixed cost on t=0, and the mixed lower bound for J on its zero class. Discard the old nonzero-frequency gain and all additional paired F estimates. The J terms are

    14u₀ + 896 + 14d₀ + Y,

where u₀ is half the sum of the three scalar minimum weights for P,R,P+R. Here d₀ is the earlier product table floor on the paired discrepancy of top Γ(Q)+PR. In triple order 12,12,21 through 21,21,22, its values are 12,12,8,8,0,8. The extra Y is respectively 0,96,0,96,24,72. When Y is positive, the zero-class comparison guarantees the combined cost 14u₀+Y even when earlier bounds on the simple weight are exceeded. In every row the paired J radical must vanish. A nonzero affine radical costs 448 instead of 14d₀, which exceeds L after retaining at least 96 for E when the triple is 12,21,30. The J radical on its zero class is constant by the common changes of slope, and constant one costs 1792 on that class alone. Thus J also ignores w.

## A discrete frequency correction

Use the true signed tests at internal frequency zero. On t=0 take the sign of F on active zero labels and zero elsewhere. On t=1 take the sign of D on the active set and zero elsewhere. Write W₀,W₁ for the two unnormalized seven-variable transforms. The zero-frequency component of the active sign is the indicated test on t=0 and half the test on t=1. As in the [varying comparison](mv8.md), the gain from X after the correlation correction is bounded above per index frequency by max(0,|w|/2−4), where w=W₀±W₁. The upper bound w²/64 sums to 4(s+m). Hence, in addition to the baseline, we can charge

    Σ min(w²,(|w|−16)²)/64.

For each residual frequency the two terms together are at least max(0,|W₁|−16)²/32 by convexity of the squared distance to the interval [−16,16]. This correction leaves nonzero-frequency tests on t=0 available on their disjoint groups.

When H=Q the sign of H′ on active indices is affine. The signed test on t=1 disagrees with it on p positions. Thus the extra paired price including E is at least

    14e−2p + max(0,m−2p−16)²/32.                          (1)

If e=0 and s≤6 there is a stronger estimate. W₁ has one absolute value m, and all others 0 or 8. At the exceptional frequency the sum of the two upper bounds max(0,|w|/2−4) equals m−8. On the at most 64 frequencies of magnitude eight this sum equals |W₀|/2. All remaining contributions vanish since |W₀|≤s. By Cauchy an extra charge is therefore

    4(s+m)−(m−8)−sqrt(64·128s)/2.                         (2)

If H has type 21 and E=0, the transform W₁ is, up to signs, half the difference of two quadratic transforms whose nonzero magnitudes are 32 and 64. There are four contributions of size 32 after halving the second transform. When m=64, the two supports are disjoint since the z slopes differ and both polars ignore z. When m=72, at most one intersection occurs since the two images split the core. Thus at least 32 or 24 extra units respectively follow from the paired frequency bound.

One more estimate will be useful at m=64, s=0 and H=Q when E has weight eight and its top is a nonzero four-form ignoring z. Its z derivative is quadratic on the six core bits, hence zero, since a nonzero derivative would cost at least 16 in weight. On the active graph there are four errors. Remove the affine character of H′. At z frequency zero the transform has one coefficient 56 and others of magnitude at most eight, contributing 48 to the sum of the upper bounds over both signs. At z frequency one it is 8σ−2D′, where 8σ is the transform of the graph sign on six bits and D′ the transform of its restriction to the four errors. Since |D′|≤4, the contribution is the sum of |D′|−σD′. This is at most 128−32=96 by Cauchy and Parseval. The extra frequency cost is at least 256−48−96=112, or **216 including E**.

## Triples resolved by these bounds

For 12,12,22 any nonzero E costs 96. Otherwise the type-21 frequency gain is 32, greater than 24. For 21,21,22 the fourth part of E equals Γ(Q)+PR and has weight floor eight. Formula (1) gives at least 128 against 104. For 12,21,31 the fourth part likewise has floor eight, and all forms ignore z by rank additivity. At e≥12, (1) gives at least 162 against 160. Below twelve, the Reed–Muller second weight bound leaves just eight, where the preceding 216 estimate applies.

For 21,21,21 the pairs Q+P,Q+R,Q+P+R split Q by rank additivity. Thus PR=Γ(Q) and E has degree at most three. If nonzero it costs at least 192. Otherwise (2) suffices except at (s,L)=(2,152), where it gives 144. In that case improve the J bound as follows. If any label is above minimum the scalar union increases by at least eight, costing 112 instead of the extra 24. If the paired J discrepancy is nonzero it costs at least 224 by its vanishing fourth part. We may therefore assume it vanishes and the labels are minimum.

Name the three splitting pairs A,B,C. After translations the labels of J are A+B and B+C. Indeed a minimum word with polar A+B depends only on the first two blocks, and similarly for the other two projections. Their common B slopes must agree. Translating each block removes the slopes, and the constants are forced by minimum weight. The paired constant of J has zero z derivative by the vanishing discrepancy and the shared label slopes between classes. Consequently the z derivative of the zero-class constant has polar Q. On the common zeros A=B=C this word cannot vanish. On A=B=C=0 one would need its affine correction to vanish on a spanning set, which then leaves the point A=B=C=1. Thus at least one wrong constant costs 28. The four scalar minima for the mixed plane in J sum to 152, so each w slice has at least (152−2·72)/4=2 mixed ones on zero labels. Each wrong constant removes at most one such point per slice. The combined cost above 14·72 is at least 28+12=40, improving the budgeted 24 by sixteen. This suffices.

## The derivative shared by F and J

It remains to address 12,12,21 and 12,21,30. We can take P=A and R=B or B+C respectively. In the first case P+R and Q+P+R split Q, and P,R split P+R. In the second P and R split Q.

Let F₀,F₁ and J₀,J₁ denote the class constants after aligning the label slopes by the simultaneous translation. The z derivatives of all four constants have the same quadratic part modulo the span of Q. Indeed the change of halves has cubic part zQ, while corresponding physical constants differ by a quadratic. Write v,u for the z slopes of V,U. If E ignores z this common polar modulo Q is

    vR + uP + [n=72]·(P+R),                               (3)

since F₁=E+VU+T₁H′ and H=P+R modulo Q in these cases. In general add the polar of the z derivative of E. If all J labels ignore z and the resulting polar is nonzero modulo Q, the paired J discrepancy has weight at least sixteen by its z derivative on the six core bits. Any z-dependent J labels require at least two balanced projections. In 12,12,21 these cost at least 7(32+16)=336 extra. In 12,21,30 they cost at least 7(16+8)=168 extra.

For n=72 and z-independent F labels one can gain more. For each possible z derivative L of F₀, charge 28 times half the number of its ones on the inactive zero labels, since on each z pair of this kind one constant is wrong. On a nonzero active label group of size b, let a count its L ones. The signed indicator has normalized Fourier absolute sum at most

    sqrt(a/2)+sqrt((b−a)/2).

This follows by projecting to the two z frequencies, since the group is a union of z pairs. Charge the positive part of 18b minus 128 times this sum, independently across the groups. The checker tries all affine corrections of the two label polars with the prescribed three pairs of counts. For L it tries the two polars allowed by (3) and every affine correction on the six core coordinates. The checker rounds each subtracted square-root term up to an integer, weakening the bound.

## Triple 12,12,21

Here S=0 and H=P+R. Thus Γ(Q)+PR+QH=0. As E costs at least 192 if nonzero, it vanishes. The checker verifies that at n=64 exactly one of the two labels has nonzero z slope in any realization, and at n=72 both ignore z. Formula (3) is always nonzero modulo Q. The resulting paired J weight of at least sixteen in place of twelve gains 56, or a larger charge already applies on J zero labels. At n=64 add the preceding type-21 frequency gain. At n=72 the only allowances above 56 are 72 and 120. The derivative calculation gives at least 112 and 84 extra units respectively. Both are impossible.

## Triple 12,21,30

The sum of the two F labels on t=0 equals T₀, as read directly from its counts. Here S=0 and H=Q. The fourth part of E is BC. In particular e≥8 and at least two ones are inactive by the nonzero sixth part of (1+T₁)E. For m=72, (1) gives at least 160.5, increasing to 220.5 for e≥16, by taking p≤e−2. For m=64 the bound is at least 196 when E ignores z. Indeed p=e/2. At e≥12 substitute into (1). At eight use the 216 estimate. Again the second weight leaves no weight strictly between eight and twelve.

### n=64

Only L=216 or 328 requires consideration. If J labels involve z, the 168 improvement combined with 160.5 suffices. Take them independent of z. For L=216 we have e<16, hence E ignores z. Since the z slopes of V,U differ, (3) gives the J improvement 14(16−8)=112. For L=328 use the following dichotomy.

If the common polar is nonzero modulo Q and E involves z, then e≥16 and the cost is at least 112+220.5. Otherwise the polar of the z derivative of F₀ belongs to the span of Q or differs from A by a multiple of Q, by (3). The type-12 label is minimum. On its zero set A equals an affine function. The group V=0, T₀=1 has size 48, and there the sign of the z derivative of F₀ is an affine character because Q also restricts to an affine function. This is the true sign of F₀ apart from the opposite inactive graph errors. Its normalized Fourier absolute sum extended by zero is at most

    (1.5+6)/2 = 3.75.

Indeed the six-variable indicator of V=0 has absolute sum at most (1+2)/2. After multiplication by the sign of Q it has absolute sum at most (8+4)/2. The graph selector averages these two contributions. Each wrong opposite constant costs 28 and loses at most 36 in the signed test. Using 7/9 of that test therefore gains at least 7(18·48−128·3.75)/9, exceeding 298. Even the minimum E charge suffices with this.

### n=72

At L=144, e≥12 already costs at least 148, and the weight-eight gain handles the rest. At L=256 and 368 the two F labels ignore z. If E ignores z, add the derivative gains of 112 and 187 respectively to the preceding 196. If E involves z its weight is at least sixteen. With z-dependent J labels the 168 improvement gives 192+168>256, and at L=368 we retain the old gain of 94 to get 192+168+94>368. Otherwise, unless the z derivative of E has polar in the span of Q, improve J by 112. The old nonzero-frequency gain of 94 is available at L=368 when only the direct E cost of at least 192 is used. Thus 192+112 suffices against 256, and 192+112+94 against 368. A nonzero derivative with polar in the span of Q weighs at least 28 on six bits, giving e≥28. Its direct charge plus the same old gain when needed also suffices.

These disjoint cases exclude all nine profiles.
