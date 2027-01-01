# Exclusion of the rank-six weight 896

Continue with [the radical reduction](radical6.md). This proves that neither remaining value d=0,1 is possible. Throughout s=64(p+a)<21. If the support of the w-transform of φ=T(−1)^F uses at most n distinct **nonzero** w frequencies, the disjoint-support calculation there gives

    7s/4 + 1/8 ≤ 21/4 + e/8 + 2√(n(28−e)) ≤ 21/4 + 2√(28n),        (4)

where the last inequality is for n≥1 (the expression decreases with e). For n=0 the bound is 8.75. In particular n≤7 gives s≤18.9286 and n≤3 gives s<13.5. We always count a frequency as one w frequency regardless of the x frequency.

In each w section a matrix of rank 0, 2, 4 costs at least 0, 1/4, 3/8, respectively. An active linear coefficient on its radical raises the cost to 1/2. The cost counts J on every x and F only on T=0. A coefficient along a fixed radical direction is of degree at most two in x, and the corresponding coefficients in J and F differ by an affine function if the direction belongs to both radicals.

Here are useful bounds on the six index coordinates. A quadratic R not zero on T=0 has at least six ones there. Indeed its count is 18−(W_R(0)+W_{R+T}(0))/4 in unnormalized Boolean Walsh notation. For rank two or four the two Walsh values sum to at most 48. For rank six the sum is at most 40 unless R=T, and a nonzero affine form has at least 16 ones there. Thus only 0 and T vanish on T=0. If R has rank two and its two independent linear factors in top degree pair to zero under the inverse symplectic form of T, then R+T has rank six (for T=x₁x₂+x₃x₄+x₅x₆ add x₁x₃). This improves six to eight.

## Constant matrices, d=0

Rank four for J costs 24. Rank two for J and positive rank for F cost at least 16+9. Rank four for F costs 13.5 and J always costs at least eight by the six-bit support bound for each fixed w. Thus at most one matrix has positive rank and then that rank is two.

**Only J has rank two.** Write M(x) for the vector of w coefficients of F and h for the dimension of the span of its values. The space of scalar components restricted to T=0 has dimension at least h−1, by the preceding index bounds. If h≥4, at least 6·(2³−1)/4=10.5 positions of T=0 have M nonzero, by summing seven component weights. Hence s≥16+10.5/2. If 2≤h≤3 we have s≥16+6/2=19 but n≤7. For h≤1 already (4) with n≤1 contradicts s≥16.

**Only F has rank two.** Write L for the vector of w coefficients of J and k for the dimension of its value span. For k≥2 its nonzero positions number at least 24, by summing three quadratic weights, so s≥12+9. For k=1 the nonzero set of L must be an affine four-flat since weight 24 again costs too much. Outside the flat each J section at fixed w has at least three ones by the support argument, so s≥8+3+9=20. For k=0 we have s≥8+9=17. In both cases take the span of the image of the matrix of F and the values of L. Outside this span any w coefficient of F (in adapted coordinates) is affine and if nonzero adds at least 16/4=4, impossible. Thus at most 2+k effective w bits remain, giving n≤3 for k=0 and n≤7 for k=1. Both contradict (4).

**Both ranks zero.** Let L,M be the w coefficient vectors of J,F. Their common quadratic parts span a space of dimension r. Write h for the dimension of the value span of M. If h>r then h−r independent scalar components of M are affine, so the number of nonzero M positions on T=0 is at least 32(1−2^(r−h)) by summing over all nonzero combinations. Likewise the number of nonzero L positions is at least 32(1−2^(−r)). In particular

    s ≥ max(8,16(1−2^(−r))) + 16(1−2^(r−h)).

For r=0, h≥3 or r=1, h≥4 or r≥2, h≥r+2 this is at least 22. The other cases with h>r have h≤3 or r≥3. For r≥3 already s≥22. For h≤2 we have s≥16 against n≤3, and for h=3 we have s≥20 against n≤7.

Let h=r. If r=0 use s≥8 and n=0. Otherwise select r independent quadratic parts. For each of the 2^r−1 nonzero combinations, the weight of the L component plus the weight of the corresponding M component on T=0 is at least 16+6=22 in rank two. In ranks four and six it is at least 28. Sum and divide by 2^r (each nonzero vector is counted 2^(r−1) times and costs 1/2). We get s≥22(1−2^(−r)). This excludes r≥5 and contradicts (4) for r=1,2,3 with n≤2^r−1.

For r=4 even one combination of rank above two takes the numerator to at least 22·15+6=336, impossible. If all have rank two, at least seven of the fifteen have zero contraction with the inverse symplectic form of T, by linearity on this four-space. For a decomposable pair of forms this contraction is the pairing of the two factors. The bound of eight in place of six raises the numerator to at least 22·15+14, again impossible.

## One varying index bit, d=1

The two index classes are parallel five-flats. T=0 has counts 20 and 16 by the quadratic Walsh formula. Its restrictions have rank four. On these two classes a nonzero affine form has at least eight or four ones, respectively, on T=0 by the Walsh bounds. On the class of count 20, a quadratic restriction can vanish on T=0 only if it is 0 or T, and otherwise has at least two ones there. This follows from the five-bit count 10−(W_R(0)+W_{R+T}(0))/4. The rank-two case gives Walsh magnitudes at most 16 for both, and rank four gives at most eight for the first.

On any class with zero J matrix, J costs at least two units. Its quartic in x is the divided square of the rank-four restriction, so for each fixed w the degree-four minimum on five variables applies. Thus J costs at least 10 for ranks (0,2), 14 for (0,4), and 16 when both are positive. F costs at least four for ranks (0,2), six for (0,4), and nine when both are positive. The difference of the two matrices of J equals that of F. Combining these facts with s<21 leaves just four possibilities, with rank pairs unordered.

**J and F both have ranks (0,2).** Project their w linear coefficients to the quotient by the common two-dimensional image of the nonzero matrices. The resulting quadratic vector maps L,M differ by an affine map. If h is the dimension of the value span of M then n≤2^(h+2)−1. The baseline s₀ is 10 plus 1/4 of the T=0 count on the rank-two F class, i.e. 14 or 15. Thus h=0 contradicts (4).

Consider a nonzero scalar component of M and the matching component of L. Count ones in these two components at cost 1/2 on their respective zero-matrix classes, 1/4 elsewhere, counting M only on T=0. Call the total c. This lower bounds the extra cost before including the two units for the zero-matrix J class.

* If L is nonzero on the zero-matrix J class, c≥7.5. Indeed an affine restriction there costs eight or more. Otherwise L has at least eight ones on either class and costs at least six. For global L rank two or four M adds at least 6/4. For rank six L alone has at least 28 ones including at least eight on the zero-matrix class, costing at least nine.
* If L vanishes there and is nonzero elsewhere its other restriction is affine. If constant one it costs eight, otherwise at least four with M of rank two adding at least 6/4.
* If L vanishes everywhere then M is affine and costs at least four. When s₀=14 a cost below five requires M to vanish on the zero-matrix F class, as otherwise at least eight of its sixteen or more ones on T=0 incur the higher cost. Only the indicator of the rank-two F class can achieve this low cost.

For h≥2 take two independent M components and their sum. Half the sum of their three c values lower bounds the extra cost before the two units. If some L component is active on the zero-matrix J class then at least two are, so s≥s₀−2+(7.5+7.5+4)/2≥21. Otherwise the two units are retained. For s₀=15 all three contribute at least four, and for s₀=14 at most one contributes less than five. Again s≥21.

For h=1 we have s≤18.9286 by (4). Thus s₀=14, M takes just one nonzero value on the rank-two F class and vanishes on the other, and the matching L component vanishes. In fact every J coefficient on the zero-matrix J class vanishes. Otherwise that class would cost at least four instead of two, exceeding the limit in addition to M's four. Therefore every w coefficient is affine on each class for J and F, since their quadratic parts on the common five-dimensional direction agree. On the zero-matrix F class any nonzero coefficient adds at least eight half units, impossible. Hence that class contributes only the zero w frequency to φ. The other class contributes at most four, so (4) for n≤4 contradicts s≥18.

**J has ranks (0,2), F has ranks (2,2).** The baseline is 19. The two distinct rank-two forms of F sum to the nonzero rank-two form of J. Their factors span three dimensions, by the shared-factor argument in radical6.md. No J coefficient in the other w directions can be active. On the zero-matrix J class a nonzero quadratic would add at least two units over the baseline. If it vanishes there, on the other class it is affine, adding at least four if nonzero. Any corresponding F coefficient is then affine on all six bits, adding at least four if nonzero. Hence n≤7, contradicting (4).

**J has ranks (2,2), F has ranks (0,2).** The baseline forces F to have zero matrix on the class of count 20, giving s≥20. On that class the w coefficients of F vanish throughout T=0, as otherwise at least two positions cost 1/2 extra each. Hence each coefficient is 0 or T there. On the other class a radical coefficient differs from a multiple of T by an affine form, since the top quadratic coefficients are common on the two five-flats. On T=0 it must vanish or it costs at least four extra quarters. That affine form must be zero, so on T=1 the radical coefficients are constant. Thus at most one w frequency occurs on the first class within T=1 and four on the second. This contradicts (4) with n≤5.

**Both have ranks (0,4).** The baseline forces the rank-four F class to be the one with 16 positions on T=0, giving s≥20. J is independent of w on its zero-matrix class, since a nonzero coefficient there would add two extra units. On that class J is supported at exactly two x positions because it costs less than three units.

Translate Z and renormalize as in weight768.md so the zero-matrix J class aligns with the rank-four F class. At least fourteen of the sixteen x positions there with T=1 have translated J identically zero. Fix such an x. On the five w bits denote the normalized spectra by X',Z' and the new F by F'. The multiplier is constant on w, so F' has rank four there. The two bits

    P=(X'−2(−1)^F')/8 mod 2,      R=(Z'+1)/8 mod 2

have sum (C'−1+4F')/8 mod 2, with C'=X'+Z' a half Walsh spectrum. Its order-four and higher coefficients are divisible by 16. The sum therefore has nonzero degree-four part, the divided square of the rank-four form. Consequently P or R is active on at least two w points. P=1 implies |X'|=6 or 10 and R=1 implies |Z'+1|=8. Each such point costs at least 192 in the original Parseval identity beyond the baseline. These positions are disjoint from the origin. Translation only permutes the Z costs since the normalization restores r. We obtain the contradiction

    36.75 ≥ 20·7/4 + 1/8 + 14·2·192/2048 = 37.75.

This closes d=1 and proves that rank six and weight 896 are impossible.
