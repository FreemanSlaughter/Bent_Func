# Degree nine through the new upper bound 968

In the [cubic case](../spectral/cubic.md) the residue T of degree nine now satisfies **wt T≤968**. This removes 1008, 1000, 992, 984 and 976 from the [previous bounds](nineup.md). The argument uses those bounds as input and needs no new enumeration.

Use eleven frequency coordinates. Put w=wt T, write A for the common cubic part of T and q, and let D=A^[2] and Ξ be the alternating two-form dual to A^[3]. With the [two correction words](phase576.md) define

    B=(Y₀−2T)/4 mod 2,     C=(Y₁−r)/4 mod 2,     r=(−1)^q,
    b=wt((1+T)B),          c=wt C.

Here B and C have degree at most six and sixth part D, by expanding T and r over the integers modulo eight. Consequently (1+T)B has degree at most nine with ninth part A∧D=A^[3]. The Gram matrix of the eleven linear coordinates on the support of (1+T)B is Ξ by extracting complementary coefficients. The all-one evaluation vector is orthogonal to the whole span of the linear and constant evaluations. Hence if Ξ has positive rank,

    b ≥ rank Ξ + 2.

Indeed the span of affine evaluations has rank of its pairing at least rank Ξ and contains a nonzero radical vector, so it has dimension at least rank Ξ+1 and positive codimension. The even integer d₀ satisfies d₀≥1+7w/16+3b/4, while d₁≥3c/4 and c is even. Assume w≥976.

## Zero third divided power

By the [second-digit bounds](nineup.md) the only remaining branches with Ξ=0 have even phase spectrum, with p=0 or 1024. Here w is a multiple of sixteen. In fact the [covering count](../spectral/odd.md) gives the same residue modulo 32 for the sign sums of q and T when A^[3]=0. Thus d₀≥428 and the [spectral bounds](../spectral/cubic.md) give d₁≤52 in either case. In particular c≤68.

Suppose first that C vanishes on an affine hyperplane. There the sign r equals Y₁ modulo eight, so its integer multilinear coefficients of degrees at least five vanish modulo eight. The argument for a vanishing correction in [the cubic reduction](../spectral/cubic.md) applies to this restriction. Its normalized Fourier absolute sum is at most √128. To recall the argument, if the cubic top vanishes or has a linear factor, the two quadratic sections have identical divided squares of their polars. For a nonzero factored top their polars are distinct, hence of rank at most four. For zero restricted top, A itself has a linear factor, so D=0 and C has degree at most five. Since C is nonzero we have c≥64, leaving at most four positions with Y₁=r since d₁≥3c/4+#{Y₁=r}. The restricted quadratic must have rank at most four. Otherwise partition the ten-flat into sixteen nondegenerate six-flats, each giving at least one such position by the [zero indicator argument](../spectral/zero.md). The normalized absolute sum is at most eight. In the remaining case the cubic top has zero divided square and no linear factor, so it uses at most seven variables by the contraction argument there. The degree-five restriction removes all quadratic couplings to other variables, giving the asserted bound by Parseval.

Write the two restricted sign Walsh transforms, divided by 32, as u,v with u on the empty side. These are integers of the same parity if p=0, since their sum and difference are even integers. Hence

    max(|u|,|v|) ≤ |u| + v²/2.

This holds pointwise, including |v|=1 by parity. For p=1024 the two values can instead be half-integers. Nevertheless, summing first over the two full frequencies, the normalized Fourier absolute sum of r is the average over 1024 positions of 32 max(|u|,|v|). [The spectral identity](../spectral/cubic.md) bounds d₀+d₁ by sixteen times this normalized sum minus 32.

For p=0 the pointwise inequality gives a normalized absolute sum at most √128+16 by Parseval on v. This contradicts d₀≥428.

For p=1024 use instead the slack in the even spectral inequality. Put x=|hat r|/32 and let j be the indicator of the support of the time-domain difference from [the cubic reduction](../spectral/cubic.md). At each position

    δ=x²+4j−(x mod 2)−4jx ≥ 0.

Since the correlation is signed, Σδ≤16(416−7d₀/8−d₁)≤88 using [d₁≥36](../spectral/minimum.md). Among the two values |u±v| of x one reaches at least |u|. If |u|≥4 its slack is at least (|u|−2)²−1. Now Σu²=1024 by Parseval. In the case of at most seven effective variables, at most 128 entries u are nonzero and they are even integers by cubic divisibility (each is eight times a seven-bit Walsh coefficient divided by 32). Thus the entries of magnitude at least four carry squared mass at least 512. On them the slack bound is at least 3u²/16, giving total slack at least 96. In the quadratic-section case Σ|u|≤256. Here u is integral since each section transform is divisible by 128. At each position the slack on the pair is at least 3(u²−3|u|)/4, giving at least 192 in total. All possibilities contradict the allowance.

Thus C has full affine span. If D has a linear factor, restriction to its two levels gives nonzero words of degree at most five on ten variables. Both must have weight 32 by the weight gap and c≤68, and are affine five-flats. Their directions must be complementary in the common ten-space by the full span. In coordinates with the factor first, contraction of D in that coordinate is the sum of two complementary five-volumes and hence has nonzero divided square. But any contraction of D=A^[2] has the form A∧i_h A, whose divided square vanishes. Indeed for products of two positive-degree forms, every contribution to the divided square pairs with the contribution obtained by interchanging just the first factors between the disjoint monomials. This is impossible.

If D has no linear factor, the dual five-form has zero radical. The [pair against triple bound](../spectral/odd.md) actually gives rank at least 23. In its notation, s≥7 and t≥s+1, and equality at the old bound t+2s=22 requires t=8 and s=7. Then 11−t≤dim C(P)≤t−s=1 by that same proof, impossible. Thus the constant, linear and quadratic evaluations in the support of C span a self-orthogonal space of dimension at least 12+23=35. This requires c≥70, the final contradiction when Ξ=0.

## Positive third divided power

By [the second-digit table](nineup.md) the remaining cases are odd with rank Ξ at least eight and even with p=512 and rank Ξ two. In both cases

    3c/4 ≤ d₁ ≤ 448−7d₀/8.

Write F(a) for the unnormalized Walsh coefficient of the indicator C. For every pair of normals a,u with Ξ(a,u)=1, the [nine-flat support bound](../spectral/cubic.md) gives at least 20 points of C in each of the four sections. Indeed on their direction the restriction of A has nonzero third divided power. Therefore c≥80 and |F(a)|≤c−80 whenever a is outside the radical of Ξ.

In the odd case b≥10 so d₀≥436, c≤88. For every nonzero normal each side has at least 16 points, since D has no linear factor. Indeed if D were divisible by a linear form so would A^[3]=A∧D, which would give Ξ rank at most two. Hence every nonconstant magnitude is at most 56. Parseval is impossible since

    2048·80 > 88² + 7·56² + 2040·8².

## The remaining rank two

Here b≥4 so d₀≥432 and c≤92. Let V be the two-dimensional space of directions h obtained as h·u=Ξ(a,u) as a varies. No nonzero h has a constant derivative of q. Otherwise at most 1024 Walsh positions of r are nonzero. Among the integers x=|hat r|/32 exactly 512 are odd. On the nonzero positions use 4x≤x²+4−(x mod 2), giving Σx≤1920. Then d₀+d₁≤1920/4−32=448, contrary to d₀≥432 and d₁≥60.

We give the restriction argument in detail. Choose a nonradical normal a with |F(a)|>4, and let h correspond to a. On the lighter ten-flat P the weight of C is at most 42 since it is even by degree. Every normal u with u·h=1 splits P into two sections weighing at least 20, so the indicator coefficients on P at those normals have magnitude at most two. The direction h is tangent to P. By Parseval the derivative of C restricted to P along h has full ten-bit weight at most 4·512·2²/1024=8. Its degree is at most five, so it vanishes.

**Local implication.** On P choose h as the last coordinate t. The remaining nine coordinates have cubic top R with R^[3] nonzero by the choice of normals. If the cubic top on P is R+tQ with Q a two-form, the vanishing derivative of C gives R∧Q=0 from its sixth part. In fact Q=0.

To see this put Q in paired coordinates and suppose its rank is 2j>0. When j=1 every triple of R meets the pair, ruling out three disjoint triples. When j=2 every triple must meet the paired four-space in at least two coordinates, again impossible. These assertions follow by looking at a triple with an unused pair and no complete pair. Such a triple occurs uniquely upon multiplying by that pair. For j≥3 use the [same kernel calculation](../spectral/cubic.md). Within each group with one fixed singleton or one fixed outside coordinate, the coefficients on the available complete pairs are equal by comparing each two of them. Hence R is a multiple Q∧L plus possibly, for j=3, terms with exactly one coordinate from each pair. In that case R uses at most seven coordinates. For j>3 it has a linear factor. Neither allows R^[3] nonzero.

Consequently the t dependence of the phase polynomial on P is t times an affine function. Its slope ℓ must vanish too. Indeed in the integer expansion of the phase sign modulo eight, the fifth part involving t comes only from pairing tℓ with R. Since Y₁ has no such coefficient modulo eight and C is independent of t on P, we have ℓ∧R=0, which for nonzero ℓ would give a factor of R. Thus Δ_h q is constant on P.

For fixed nonzero h the nonconstant polynomial Δ_h q has degree at most two. It is constant on hyperplanes of at most three different normal directions. For affine degree this is immediate. Otherwise the quadratic top must be divisible by the normal, so is simple, and each such normal lies in the same two-space of factors. The local implication therefore leaves at most nine nonradical normals with |F(a)|>4. All others have |F(a)|≤4.

Finally fix any nonzero h in V. All 1024 normals with nonzero pairing against h are nonradical. Their magnitudes are at most 12 and at most nine exceed four. Thus the full eleven-bit weight of Δ_h C is at most

    4(9·12² + 1015·4²)/2048 < 64.

This forces Δ_h C=0 by degree. Apply the local implication to both hyperplanes of every normal a producing h. It says Δ_h q is constant on each such hyperplane. There are 512 such normals, contradicting the bound of three.

This finishes all weights at least 976. The [integer checks](check_upper968.py) verify the numerical inequalities in the proof.

## Stronger bounds by spectral type

In fact **w≤952 in every odd branch and in the even branches with positive rank Ξ and p≥768**. For the even branches with p=0 or 1024, w≤960 by the divisibility above. Hence the only remaining possibility at 968 is p=512, with c in {94,96,98}. The lower bound c≥94 in this last case follows from the local implication just proved, which works unchanged when w≥960 since d₀≥424 and c≥80 still give d₀+d₁>448. At w=968 the upper bound c≤98 follows from d₀≥428.

To prove the stronger assertions suppose w≥960. If p≥768 and Ξ has positive rank, the only case needing consideration is p=768 by [the earlier table](nineup.md). Here rank Ξ=4 so b≥6, d₀≥426 and d₁≤432−7·426/8<60, a contradiction.

For the odd cases through rank four the previous table suffices. At rank six the [certificate for k=3](nineup.json) gives the slightly stronger inequality

    308w + 528b ≤ 4·74576.

Indeed b counts exactly the positions with Y₀=±4. On such states the coefficient of the original certificate exceeds its required zero by at least 528. This follows directly by substituting the allowed values of ρ and is also checked below. Now b≥8 gives w<960.

For odd spectrum and rank eight or ten, b≥10 so d₀≥430 and c≤94. As before |F(a)|≤c−80 on nonradical normals. At every nonradical normal with |F(a)|>6 the lighter ten-flat has weight at most 42 since its weight is even. The local implication shows that the contraction i_h A is divisible by a for h=Ξa, where we identify the map with its associated bilinear form as above. We bound the number of these normals by 256.

Let G be any set of nonradical normals with this divisibility. If they are mutually orthogonal for Ξ, their span has dimension at most 11−rank(Ξ)/2≤7. Otherwise take a,b in G pairing to one. Use a,b as coordinates, and complete them with nine coordinates x annihilating Ξa and Ξb. By divisibility at a and b, the three-form is

    A=abL + R,

where L and R are a linear and a cubic form on x. The form R^[3] is nonzero by the pairing. In these coordinates Ξ splits as the pair on a,b and a form Ξ′ on the other nine coordinates dual to L∧R^[2]. Hence L is nonzero since rank Ξ>2, and Ξ′L=0.

For a member u=αa+βb+γ of G with (α,β) nonzero and γ on x, contraction gives (αa+βb)L+i_{Ξ′γ}R. Its divisibility by u implies

    i_{Ξ′γ}R = γ∧L.

Indeed reduce modulo u. The space of solutions γ has dimension at most three. On ker Ξ′ the solutions lie in the line generated by L. The image of all solutions under Ξ′ lies in the radical of the restriction of R to ker L. This restriction uses at least six of the eight coordinates there, since writing R=LP+R₀ gives nonzero R^[3] only if R₀^[2] is nonzero. This proves the dimension bound. Thus at most 24 members are outside the common perpendicular to a,b.

If the remaining members are mutually orthogonal there are again at most 128 of them. Otherwise take a second pair there, apply the same 24-member bound, and note that the common perpendicular to both pairs has dimension seven. This proves the claimed bound, with room to spare.

Finally, at most seven nonconstant radical coefficients occur, each of magnitude at most 62, and the zero frequency has magnitude at most 94. Parseval now gives a contradiction since

    2048·80 > 94² + 7·62² + 256·14² + (2040−256)·6².

The [arithmetic transcript](upper968_checks.txt) is obtained by running **python3 check_upper968.py** with assertions enabled. This checks the numerical steps and the reused rank-six certificate. The algebraic and geometric arguments above are independent of the new code.
