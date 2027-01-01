# Periods and couplings in the ten-coordinate cases at weight 704

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

For every ten-coordinate representative in the [high list](high704_models.txt) and the [boundary list](boundary704_models.txt), the phase must couple to the free bit. This removes the entire zero-coupling branch for 24 high and 109 boundary models. For the 24 high models, this argument leaves only even spectra with second-digit weight **0 or 512**. The [next step](even704.md) removes 0. The odd-spectrum exclusion extends to every cubic top with a nonzero radical at residue weights at least 704. The comparisons require no enumeration of quadratic phase corrections. Run `bash verify_common704.sh` here with Python 3.10 or later and GNU C++17 to reproduce the [counts](common704_checks.txt).

Write t for the last bit and T for the ten-variable residue on the quotient, of weight 352. Up to affine terms the phase has the form q=p+tλ with p+T quadratic or lower and λ linear. Suppose λ=0. Use the [phase notation](phase576.md), with D the even defect and e=3c+4z₁. Put U=ΔₜB and V=ΔₜC on the quotient. Both have degree at most three, and U+V has degree at most two by equality of the fourth-order coefficients of the lifts modulo eight. We have b≥wt(U on T=0) and c≥wt V.

## The moment without any bentness assumption

The [support moment](typeii512.md) holds with the quotient phase arbitrary. To see this, use the two disjoint ternary words on the time side as in [the original derivation](cubicflat.md). Let m count the nonzero entries of the even word on the dual slice t*=0. The odd word then has weight 1024−m on that slice. With r the phase sign, put G=(9−rY₁)/4, and let L be the sum of G over each t pair. Since Σ rY₁=32(D+e/4+32) and r agrees on the pair, Parseval on the slice gives

    Σ L = 4352−8D−2e,
    Σ L² = 34816−72D−18e−16m.

Indeed the sum of Y₁ over t is half the ten-bit Walsh transform of the odd word on that dual slice. Also Σ G²=4Σ L−e, and Σ L²−Σ G²≥c−wt V by counting pairs where both G entries are odd. Consequently

    17408−40D−9e−16m ≥ c−wt V.

The sum of Y₀ on a pair divided by four has squared norm 16m on the quotient. Each inactive pair with U=1 costs at least one. Each active pair with U=0 costs nine except for a loss at most eight per occurrence of |Y₀|=2, counted by j. With D=308+3b/4+j/2+z₀, z₀≥1, this yields

    5048 ≥ 30b+9e+c−wt V+wt(U on T=0)+9 wt(1+U on T=1)
         ≥ 22b+28c−wt V+9 wt(U+T).                                (1)

In particular wt V≤c≤186. Thus V has weight zero or 128 by Kasami–Tokura.

## Two bounds determined by the cubic part

Let μ be a lower bound for the weight of T plus any quadratic or lower word. Sum the autocorrelations over all 1024 directions h. This gives the squared bias of the sign, with each autocorrelation bounded in absolute value by 1024/2^k for derivative polar rank 2k. These ranks depend only on the cubic top A. The bias is divisible by 16 by cubic divisibility, so if the sum of the bounds is R we may use μ=512−8⌊√R/16⌋. The [checker](check_common704.py) gives μ≥312 throughout. If V has weight 128, then wt(U+T)≥μ−128 and (1) would imply 5048≥27·128+9·184=5112.

Thus V=0 and U is quadratic or lower. In this case C descends to the ten-variable quotient, with sixth part J the divided square of A. Write rᵢ for the rank of exterior multiplication by J on forms of degree i. Then

    c ≥ 4(r₀+r₁)+2r₂.

Indeed on the quotient support of C, the matrix of products of monomial evaluations in degrees zero through four has rank at least 2(r₀+r₁)+r₂. Its blocks are zero below total degree four, and on that antidiagonal they are the complementary coefficient pairings of J. Double this quotient bound. The smallest resulting floor for c is 56.

If U were nonzero, then wt U≥256. Thus b≥(wt U+wt(U+T)−352)/2≥108. Inequality (1) excludes this already at c=56. Now U=0 and (1) in its first form gives

    30b+28c+9·352 ≤ 5048.

This excludes c≥68.

## The three smaller floors

The only exceptions to the floor of 68 are boundary models 37, 73 and 260, indexed from zero. In each, B descends to the quotient. On the 672 inactive points its restriction differs from the second binary digit of the integer sum of the ANF monomials of T by the restriction of a quartic or lower polynomial, by [integer sign expansion](upper968.md). Compute the syndrome of that digit by elimination against all such restricted monomials. Enumerate all syndromes of errors of weight at most two, including zero. No two of them sum to the target syndrome, so at least five inactive points on the quotient carry B. The quotient word (1+T)B has degree at most nine and hence even weight. Thus b≥12. But 30·12+28·56+9·352>5048, completing the exclusion.

## A uniform odd-spectrum exclusion

This step only requires a nonzero radical direction t of the **cubic top** A and wt T≥704. The residue may vary in t. Write q=p+tλ after removing affine terms. If λ=0, the phase Walsh transform is twice a ten-variable cubic transform or zero, hence divisible by 32. For λ≠0 the two levels of λ are nine-dimensional. Summing first over t gives twice the signed transform of the appropriate restriction of p, each frequency occurring twice in magnitude. On the nine coordinates let A' be the common cubic top of these two restrictions.

Suppose the phase Walsh coefficients are 16 modulo 32. By cubic sign expansion this is equivalent to the third divided power of A' being nonzero. Indeed on nine bits only partitions into three cubic monomials contribute to the sign sum modulo 16. The dual two-form Ξ of the third divided power of A has rank two since A uses at most ten bits and this power is nonzero. Hence b≥4 by the [Gram bound](upper968.md).

Use the [odd spectral certificate](nineup.md) at rank two. The [checker](check_coupled704.py) retains the integer multipliers from row odd-80-1 in [the certificate file](nineup.json), now using c≥172 as a trial bound. In the local inequalities every even position with |Y₀|=4 has slack at least 336, and there are b such positions. Thus

    196 wt T + 336 b ≤ 138816,

contrary to 196·704+336·4=139328. Consequently c≤170 by evenness.

Consider V=ΔₜC on ten variables. The sign difference in t gives

    V=λp+R,     deg R≤3,

since the integer difference of Y₁ in t vanishes modulo eight in orders above three on the quotient. The two restrictions of V are cubic or lower, and their cubic tops sum to A'. If both have positive weight and their total is at most 170, the cubic weight gap on nine bits permits only (64,64) and (64,96) up to exchange. Their cubic tops use at most three and five coordinates respectively. But A' requires nine.

If one restriction vanishes the other has weight at least 132. Its weight is 4 modulo 8 by the same sign expansion, and every cubic below 128 has a factored top or uses at most six coordinates by Kasami–Tokura. On the vanishing level, C agrees across t. Its common nine-variable restriction has sixth part the divided square of A' and weight at least 20 by the [nine-flat argument](../spectral/cubic.md). Therefore c≥132+2·20=172. This completes the odd exclusion.

## The even spectra in the 24 high models

Return to T independent of t, with λ≠0. Let P be the number of odd entries among the **integer** magnitudes x of the phase transform divided by 32. Suppose P≥1024. For s indicating one of the 1024+D/2 largest entries,

    4sx ≤ x²+4s−(x mod 2).

On any chosen frequency, whether selected or not, the slack is at least

    g(x)=max(0,x−2)²−(x mod 2).

Hence by [the spectral comparison](../spectral/cubic.md), for any set J of frequencies,

    e ≤ 1664−7D/2−Σ_{J} g(x)/4.                                   (2)

In particular c≤193. Here and below the repeated frequencies from the two λ restrictions count separately.

For each of the 1023 nonzero slopes the [rank program](coupled704.cpp) gives a lower bound μ' for the weight of the restricted cubic top A' plus any quadratic correction. It uses the autocorrelation bound above on the nine-bit hyperplane. Restricting a derivative drops its polar rank by two exactly when the hyperplane normal belongs to its polar image, and otherwise leaves the rank unchanged. Round the weight up in its class modulo eight, determined by the third divided power. Also compute r, the rank of exterior multiplication by the divided square of A' on linear forms. For all even slopes,

    μ'≥136,     r≥3,     μ'+4(1+r)≥160.

The C weight on a λ level where V vanishes is at least 4(1+r), by doubling the nine-variable quotient bound. Indeed constants and linears have at least 1+r independent evaluations on the quotient support by the complementary pairings with degree three and two, and are mutually orthogonal there.

It follows that c≥160. If one V restriction vanishes this is immediate. Otherwise a weight below 160 requires two weights 64, whose sum has weight at most 128 despite having cubic top A'. Inequality (2) gives D≤338, so b≤38.

The two derivative identities give

    U=ΔₜB,    deg U≤3,    V=U+λp+Q,    deg Q≤2,

as in the [weight-688 calculation](h10_688.md). One of U and U+T has weight at most 176+b≤214. A nonzero choice is either a seven-flat indicator or has weight 192 supported on a hyperplane with a quadratic restriction. The latter costs at least (192+136−208)/2=60 inactive ones, since T weighs at most 208 on any core hyperplane and the sum has weight at least μ' there, with the same bound for odd slopes verified separately. This is impossible.

### The seven-flat possibility

Every seven-flat costs at least 28 inactive ones. Indeed by the hyperplane range each nonconstant Walsh coefficient of the indicator of T has magnitude at most 64. Thus at most (352+7·64)/8=100 of the 128 points are active. So D≥330 and (2) gives e≤509, c≤169.

Replacing U by U+T toggles the constant in λ in the formula for V and only changes Q by a quadratic. Pair points on the two levels by a transverse translation. The sum of the two V restrictions equals the corresponding p restriction plus an affine word and the difference of the seven-flat indicator in this direction. That difference is quadratic or lower with polar rank at most two, since it uses only the three defining linear forms. The resulting sum has weight at most c. A quadratic twist of rank two has sign transform supported on four frequencies with equal normalized magnitudes 1/2. Therefore four magnitudes x on that level sum to at least (512−2c)/8, by correlation with the twist. For an affine twist one magnitude alone is at least (512−2c)/16, and that single entry occurs twice in the full transform.

For the rank-two twist use convexity on the four magnitudes, each repeated twice. The penalty in (2) is at least

    2((224−c)/16)²−2.

For an affine twist the penalty is at least (((256−c)/8−2)²−1)/2, which is larger. The checker verifies that 3c plus the first penalty exceeds 509 for 160≤c≤169, a contradiction.

### The zero possibility

We are left with U equal to zero or T. In either case B agrees across t on the inactive set. Use the radius-four syndrome check above on the section t=0, giving b≥12 and D≥318 in every high model except 109, where we use only D≥310.

Now V=(λ+ε)p+Q for an affine choice of level and quadratic or lower Q. The level λ=ε must vanish since a positive quadratic weight would add at least 128 to the opposite weight of at least 136. Consequently Q is affine on the other level. There the weight v of V satisfies μ'≤v≤193, in steps of eight. It supplies two magnitudes x=(256−v)/8 in the full transform. For every remaining slope and v the [integer comparison](check_coupled704.py) verifies

    3(v+4(1+r)) > 1664−7D/2−g(x)/2

at the appropriate lower bound on D. The left side is a lower bound for e and the right side an upper bound by (2). This proves P<1024. Since Ξ has rank zero or two for these ten-coordinate models, the [second digit](nineup.md) leaves only P=0 or 512.
