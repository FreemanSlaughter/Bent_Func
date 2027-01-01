# Rank eight, weight 1024, constant matrices

Use [the active cost convention](const960.md) with T=q+z, where q is the sum of four pairs on the eight x bits. Write the remaining bits as w₁,w₂. The ceiling is 3128/28. On the inactive graph z=q put A₀=A+q M_z, and on the active graph put A₁=A₀+M_z. Let Pᵢ denote the two-form of Mᵢ, or equivalently of Lᵢ. Write C for the divided square of q.

A useful fact is that any word with top C+q∧P has weight at least 30, or at least 32 if P has rank six. Indeed multiplying this top by q gives the divided cube of q, dual to a rank-eight alternating form. It has no linear factor, so neither does the top. By [Kasami–Tokura](../spectral/zero.md) a weight below 32 could only be 30, where the top is a sum of two volume monomials on complementary four-spaces. In this case the dual of the product with q is block diagonal, hence q itself splits on these four-spaces since this dual is the inverse symplectic matrix. In paired coordinates adapted to the split q=q₁+q₂, comparison gives q∧P=q₁∧q₂. The kernel of multiplication by q on two-forms is just the span of q, by inspecting terms on whole pairs and on one whole and two partial pairs. Thus P=q₁ or q₂, both of rank four.

## Both matrices zero, polar span at most one

We use [the balanced frequency estimates](manybal8.md) in their form before dropping e. With the notation there, f includes the inactive weight, frequency cost and correlation loss. Further P and R parity charges are still available at 3/14 per occurrence. Then

    f ≥ 64−s/4+e/2 + max(0,16s−128√s,16s−128b−36e)/56.

Let i be the half-rank of the unique nonzero polar if any, or zero. For j the [single-component floors](const960.md) give 46,56,54,60,66 respectively for i=0 through 4. If any w label has nonzero polar then b=(1+2^i)/2. Taking the convex combination with weights 7/9 for the last estimate in the maximum and 2/9 for the first two (their maximum) eliminates e. This excludes every s by [integer arithmetic](check_constbal8.py).

Otherwise the w labels are affine, b=2^i and s=0,64,128 or 256. At s=256 use e≥30, improved to 32 when i=3 and 46 when i=0 by the quartic bound. At s=128 use e≥8 since the top of A₀ has no linear factor. At i=0 we may replace √s in the estimate by

    (d + √((s−1)(s²−d²)))/s,     d=|s−2e|,    s>0.

Indeed on the s-point affine flat the signed indicator restricts to the sign of A₀ times an affine sign. Isolate the corresponding coefficient and use Cauchy on the remaining s−1 intrinsic frequencies. Extension by zero to the whole space preserves the normalized Fourier absolute sum. The same integer check gives these maximum margins after subtracting the lower bounds for j+f.

| i | s=0 | s=64 | s=128 |
|---|---:|---:|---:|
| 0 | 1.715 | 5.143 | 4.143 |
| 2 | — | 2.572 | 2 |
| 3 | — | 3.715 | 3.003 |

All require j<64, so L_w=0 by the affine-component bound. At i=0 this gives J=B independent of all three bits. In the following comparisons the actual cost j may exceed its floor. An extra J charge of the form (3/14)(a−j) or (3/14)(a−2j) can be evaluated at that floor when combined with j.

At s=64 the two affine labels are independent. The active w₁w₂ coefficient of P equals U(x,q+1)+M₁M₂ with U quadratic or lower in x,z. Unless zero it has at least 32 occurrences by degree three. If zero, the coefficient of z in U must be constant since q times a nonzero linear form has nonzero cubic part. Thus U has x polar of rank two or at least six. The analogous Y for Z has the same polar, so on each fixed z slice it weighs at least 64. Outside J this gives a total of at least 64+46−j occurrences, by adding Y to J on those slices and using the quartic floor 46. Either alternative is too expensive.

At s=128 choose w₁ with M₁ nonconstant, and at s=0 take M₁=1, possible because the affine image avoids zero. Fix w₂. The w₁ coefficient of X is 4M₁+8U modulo sixteen, with U of degree at most three in x,z. Indeed the integer lift of the affine M₁ contributes degree at most two to U. Where M₁=1 the w₁ coefficient of P equals U(x,q+1)+1+A₁+w₂ M₂. Its quartic top is C+q∧(P_z+Q), with Q the quadratic part of the z coefficient of U. This remains nonzero on the M₁=1 hyperplane. Thus there are at least eight charges per setting of w₂, sufficient except at i=0,s=128. There, if Q=0, use sixteen per setting by two rank-six sections of the hyperplane and [the six-variable bound](radical6.md). Otherwise on even one such setting the corresponding cubic for Z/8 has the same nonzero top in x,z, by order-four divisibility for X+Z. Its weight is at least 64. Off J the weight is at least (64+92−2j)/2, using the two z slices and the floor 46 again. This supplies the extra cost needed in the last case.

## Both matrices paired, F nondegenerate on w

By an internal shear take the quadratic part of F to be w₁w₂. Its inactive cost is 32+wt(A₀+M₁M₂)/4. Thus j<80, forcing the exterior label of J to vanish in coordinates adapted to its own pair. In particular the three polar forms Pᵢ span at most two dimensions. The w₁w₂ coefficient of P on the active graph is

    U(x,q+1)+1+A₁+M₁+M₂+M₁M₂

for U quadratic or lower, by subtracting 4w₁w₂ from X before division by eight and expanding the sign. Both words used here have top C+q∧P_z+P₁∧P₂. The correction to C is a product of two forms since P_z,P₁,P₂ span at most two dimensions. When P₁,P₂ are independent one can absorb the q term by adding suitable multiples of q to the two factors. Thus the top is nonzero by [the paired-J argument](const960.md). Both weights are at least sixteen, and we may charge the full 1/4 for each active P error since no frequency estimate is used. Together with j≥72 this gives 112, above the ceiling.

## Paired J, zero matrix of F

By the zero-frequency bound f≥64−s/4+(16s−128√s)₊/56. This expression is decreasing to 256/7, requiring j<76 and s>176 since j≥72. In the paired-J classification for j<76 every nonzero polar has rank at least four, and there are two independent such forms. At least one w component has positive rank, so s≤160, impossible.

## Zero matrix of J, F nondegenerate on w

As above take F paired on w, and put E=A₀+M₁M₂, e=wt(E). Let i,k be the half-ranks of M_z and M_z+q. With at most one independent polar in M the two quartic words E and the active coefficient of P both have top C+q∧P_z, giving the common weight floor t=30, improved to 32 when i=3 and 46 when i=0. For higher polar dimension take t=16 provided the top is nonzero. We handle a zero top separately.

The frequency estimate in this case uses an approximation to the zero-frequency sign. On an active cell the w mean of 18g is 9(−1)^(E+M_z). Thus the mean of 18−gX is at least its signed projection on (−1)^(M_z), namely 9(−1)^E minus the mean of X times (−1)^(M_z). The z frequency zero contributes at most 128·2^i in the sum over x. At z frequency one, the transform uses the sign of q+M_z, with absolute coefficients 256/2^k at 4^k frequencies in unnormalized units. Each frequency used costs eight in the numerator by the correlation loss. Hence the contribution is at most 128·2^k−8·4^k. With v the sum of these two upper bounds, we need

    j+32+e/4+max(t/4, 3t/14+(2304−18e−v)₊/56) ≤ 3128/28.

The [integer check](check_constbal8.py) excludes all e≥t using these j floors. For polar dimension at most one take j≥46,56,58,60,66 as i goes from zero to four, increasing 60 to 62 for k≠1. For the 58 bound, any additional independent affine component costs enough. If just one rank-four scalar occurs, twice j is the sum of two quartic weights whose difference has rank four. The [quartic table](quartic8.md) rules out a sum ≤112, including the possible 46+66 by the rank-two difference in [the verifier](check_quartic8.cpp). For i=3,k≠1 the degree-six Gram bound in [the scalar argument](const960.md) gives 56+6 as the dual has rank at least four. For polar dimension at least two take j≥60, increased to 68 or 74 at i=3 or 4 respectively, by [the two-component bounds](many960.md).

Finally suppose C+q∧P_z+P₁∧P₂ vanishes. Wedging by q gives q∧P₁∧P₂ equal to the divided cube of q. Then P₁,P₂ and their sum all have rank at least four, as the divided cube has no linear factor. In particular j≥72. There must be three independent polar forms by the nonvanishing argument for two forms. If all seven nonzero forms have rank at least four then j≥7·96/8=84, impossible. Hence some P'=P_z+aP₁+bP₂ has rank two and

    C+q∧P'=(P₁+bq)∧(P₂+aq).

The two factors of P' must pair to one under inverse symplectic pairing. Otherwise P' can be put in the form x₁x₃ and multiplication by C+q∧P' on two-forms is invertible, as checked by the binary elimination in [the exterior verifier](check_const960.py), contradicting the displayed factorization. Thus P'+q has rank six. Use the same signed projection estimate but on w frequency (b,a), with target sign (−1)^(M_z+aM₁+bM₂+ab). Even dropping the correlation loss the upper bound is v=128(2+8). With t=0 the sum e/4+(2304−18e−1280)₊/56 is at least 1024/72. Combined with 72+32 this is impossible.

## The product z w₁, with J paired

Suppose F has nonzero matrix but zero w₁w₂ coefficient. We can take its product to be z w₁. Set N=(q+M₁,M₂), the inactive labels, and let s count the common zeros. The active labels are N+(1,0). Write e for the weight of A₀ on N=0. The inactive charge is 64−s/4+e/2. On the active group N=0 the sign is the sign of M_z times the w₁ character except for the e errors. Let b be the sum of the normalized Fourier absolute sums of the two functions

    1_{N=0} (−1)^(M_z),     1_{N=0} (−1)^(M_z+q).

Then a further charge is

    max(0,18s−256√s,18s−128b−36e)/56.

Indeed each z frequency can use Cauchy on s cells. Alternatively use the displayed signs and pay at most 36 per error. Each of the two absolute sums is at most √s, and may also be bounded by expanding the indicator into four quadratic signs as in [the affine-cell estimate](manybal8.md). These estimates hold after arbitrary constant shears of w by z, which add any combination of P₁,P₂ to P_z.

Write r for the polar span dimension of the three labels. We show that a paired J requires r=2 and the two w polars must then be dependent.

### Polar dimension zero or one

Here j≥87. In fact in the paired coordinates of J, if the exterior label vanishes then D retains top C. If nonzero its weight is at least 96 or it is a six-flat indicator. In the latter case D has at least 24 ones avoiding that flat as before. Hence s≥158, so each N component weighs at most 98. This forces M₂=0. Otherwise both M₂ and M₁ would have the same nonzero polar and N₁+N₂ would weigh at least 120. Thus N₁ has weight 0,64 or 96 and M₁ has positive rank. By a shear take M_z affine. On N₁=0 the word A₀ now has top C before restriction. If N₁ is zero this gives e≥46, and the charge (18·256−256·16)/56 completes the exclusion. At weight 64 we have e≥24, which suffices. At weight 96 the degree-six product (1+N₁)A₀ gives e≥6 by the [dual-rank estimate](const960.md), again impossible.

### Polar dimension two with two independent w polars

Shear to make M_z affine. Let (i,k),(j',t),(l,w) be the half-rank pairs of P₁,P₂,P₁+P₂ with their respective sums with q. The [check](check_constbal8.py) applies rank triangles to all three forms and to any two translated by q. Use the paired-J floor 76, lowered to 72 for the two exceptional triples in [the exterior calculation](const960.md). Raise the floor to at least 80 if any of the three forms has rank two by restricting D on the two halves of a linear factor, as in rows three through five there. If one form equals q use the stronger bound 64 plus half the [twisted weight floor](twisted8.md) for either other form. These bounds remain valid when the exterior label does not vanish. Its weight is at least 96 or, at weight 64, a shear using that label reduces the two paired polar parts to a dependent pair, so the earlier 24 outside its support applies.

There is a further alternative. The active w₁w₂ coefficient of P has quartic part (P₁+q)∧P₂. If nonzero charge at least 16·3/14. Otherwise the top of D when the exterior label vanishes is C+q∧P₂, so the stronger twisted estimate also applies to P₂.

For weights a,b',c of N₁,N₂,N₁+N₂ put h'=(a+b'+c)/2. Then s=256−h', and the remaining active groups have sizes h'−b' at zero frequency and h'−a,h'−c at nonzero frequencies. Charge (16u−128√u)₊/56 and (18u−256√u)₊/56 respectively for a group of size u, as before. In the estimate for s use

    b ≤ min(√s,(1+2^k+2^j'+2^w)/4)+min(√s,(16+2^i+2^t+2^l)/4).

Combine e/2 with the last term of the maximum using multiplier 7/9 to eliminate e. The check finds the resulting inequalities impossible.

### Polar dimension three

Let E be the polar of the exterior label in coordinates adapted to the J pair. It is nonzero. Thus j≥80, so s>128. Every N component and their sum therefore has weight below 128. In particular an affine member is zero. M₂ is nonzero and the two w polars are independent.

First suppose N has two independent components. The three weights sum to less than 256, forcing two 64's and a third weight 64 or 96. Hence s=160 or 144. We must have j<88, so E has rank two with weight-64 exterior label. If E is outside the span of P₁,P₂, shear to make P_z=E. The first absolute sum in b is then at most (2+4+4+8)/4 by rank subadditivity on combining E with the three N polars. Thus b≤4.5+√s. The estimate

    f ≥ 64−s/4+(18s−128b)₊/72

already exceeds the allowance 3128/28−80 at both sizes.

Suppose E is in the span. It must equal P₂, since P₁ and P₁+P₂ are q plus forms of rank at most four and hence have rank at least four. Thus N₂ has weight 64, and by replacing N₁ by N₁+N₂ if necessary we can take N₁ of weight 64 too. Write p for the polar of N₁. Use P₁=q+p as one paired form in D since it is independent of E.

* At s=160 the two minimum supports meet in 32 points and have union in a hyperplane. Thus e≥8 from the opposite half, by the no-linear-factor property of C+q∧P_z. The planes of factors of p and E share a factor. On an avoiding hyperplane of the exterior support defined by that factor, the top of D restricts to the divided square for rank six plus q restricted there times a two-form. This is nonzero. In six paired coordinates the sum of the three coefficients on two whole pairs stays odd. Thus at least eight extra ones of D cost four more, giving 80+24+4+4=112.
* At s=144 the planes of p and E have independent union. The active paired coefficient has nonzero top p∧E, supplying 24/7. If some covectors in the two planes pair to one under inverse symplectic pairing, an affine six-flat avoiding both minimum supports is obtained by fixing these two covectors. There q has rank six so the preceding odd-sum argument gives e≥4. Otherwise the two planes are mutually orthogonal. We give the remaining argument next.

The margin in this last case is just 2/7. Thus D must vanish off the exterior support. In particular, with R a two-form,

    C=(q+p)∧P_z+E∧R.

This uses coordinates adapted to the exterior form E, choosing the other two forms as P₁,P_z. A word supported on a six-flat factors by its indicator, as seen in coordinates defining that flat. If p is isotropic, multiplying by q+p shows E divides C∧(q+p). The latter six-form has nonsingular dual q+p up to symplectic interchange by the trace calculation in [the scalar bound](const960.md), impossible.

If p is symplectic split q=p+Q, Q on the remaining six dimensions, where E lives by mutual orthogonality. The degree-two part of P_z on the p block must be p by comparing its coefficient in the display modulo E, since Q is not proportional to E. There can be no cross term. Each such coefficient a on the six-space would give Q∧a divisible by E. For a nonzero a this three-form has only a as a nonzero linear factor, by injectivity of wedging two independent linear forms with a rank-six symplectic form. Thus P_z=p+P' in separate blocks.

The signed indicators defining b now split. The three-point complement of the p support contributes normalized Fourier absolute sum 3/2, unchanged by affine corrections or adding the quadratic with polar p since it is affine on that complement. On the six-bit block, a quadratic sign restricted to the 48 zeros of N₂ has normalized absolute sum at most six. Expand it as half the sum of two quadratic signs. Unless both have rank six, this gives (4+8)/2. Otherwise every nonzero normalized coefficient has magnitude 1/8 and Parseval gives (48/64)·8=6. Hence b≤18, sufficient in the preceding frequency bound.

It remains to handle dependent N. By adding N₂ to N₁ if needed take N₁=0, so P₁=q and s is 192 or 160, or no larger than 144 for positive weights ≥112. If the exterior label has weight at least 96 then j≥88. Otherwise E has rank two and the top of D may be written C+q∧P' for a two-form P', since q is not E. Its restriction to each of the three avoiding hyperplanes is nonzero. Thus at least twelve D ones outside the exterior support give j≥86. It follows s≥154, leaving 160 and 192.

If E is outside the span of P₁,P₂, take P_z=E by shear. At s=160 only rank two for E is possible and the first absolute sum in b is at most (2+8)/2. At s=192 one has e≥12 by the three hyperplanes avoiding the minimum support of N₂, since A₀ has no linear factor in its top. Thus rank at least six for E is impossible, and the first absolute sum is at most (4+8)/2. Using √s for the other term suffices in both cases.

If E is in the span, the only remaining case is s=192 and E=P₂ of rank two. The other choices have rank at least six or would require s=160 and rank at least four. If either P_z or P_z+q has rank at most four, one term in b is again at most (4+8)/2, sufficient. Otherwise e and the number of D ones off the exterior support are both at least eighteen. Indeed their tops coincide with C+q∧P_z, and each avoiding hyperplane contributes at least twelve. To see this, write the restriction of q as Q of rank six on six variables y plus a radical coordinate u. A weight below twelve would force decomposable top by Kasami–Tokura. Writing the restriction of P_z as R(y)+uℓ(y), this would force ℓ=0, since contraction with the radical gives Q∧ℓ, not decomposable for ℓ≠0. The remaining top is the divided square of Q plus Q∧R. Its dual alternating matrix on the six bits, up to symplectic interchange, is R+(1+tr R)Q by taking complementary pairs. For a decomposable top its rank is two. Thus either R or R+Q has rank two, forcing one of P_z,P_z+q on the original eight bits to have rank at most four since only the deleted coordinate can increase rank. This contradiction proves the claim. Finally j+h≥80+16+18 exceeds the ceiling.

This proves the stated reductions for paired J. It leaves a possible two-dimensional polar space with dependent w polars, and the case of a zero J matrix when F has the product z w₁.
