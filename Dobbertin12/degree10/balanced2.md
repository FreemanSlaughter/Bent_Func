# Balanced quadratic parity of rank two in degree ten

Let F be a balanced sign on twelve bits with Walsh peak at most 72, and Y its Walsh transform divided by eight. Suppose Y is integral and its parity Q is quadratic of polar rank two and weight 2048. Choose linear frequency coordinates (a,b,c,x) with Q=ab+c and x on nine bits. This is possible because the restriction of Q to the polar radical is nonzero linear. Of the eight x slices, index the even slices by e=(a,b,ab) and the odd ones by o=e+(0,0,1), in the same order. All binary polars below refer to x.

**Proposition.** The four odd phases qᵢ=(Yₒ−1)/2 modulo two cannot all have degree at most two and polar rank at most four.

## Notation and costs

Write Xᵢ,Yᵢ for the even,odd slices, rᵢ=(−1)^qᵢ, and Tᵢ=Xᵢ/2 modulo two. The coefficient of order j in Y is divisible by 2^(j−2) for 2≤j≤11, by expanding Walsh characters. These divisibilities persist under affine changes, since translation of the spectrum just multiplies the input sign by a character. In particular all eight phases have the same third-degree part, hence are quadratic or lower under the hypothesis. Their polar forms are an affine function of the three index coordinates since the coefficients of two index and two x coordinates are multiples of four. Denote the four even polars by Rᵢ and the odd ones by Uᵢ. Summing the affine map over the four even indices shows

    Uᵢ=Rᵢ+Σ Rⱼ.

In particular with two nonzero even polars A,B the odd ones are A,B,A+B,A+B in some order.

Set 2jᵢ=rank Uᵢ, and Sᵢ the Fourier support of rᵢ. This is an affine 2jᵢ-flat with direction the image of Uᵢ and with transform magnitudes 512/2^jᵢ. Use unnormalized Walsh transforms. For each physical frequency ξ on nine bits, the eight slice transforms divided by 64 are exactly the eight Walsh coefficients of a three-variable sign, by Fourier inversion. In particular each magnitude is at most 512 before division, and the sum of any two magnitudes is at most 512 by the disjoint sums on two complementary character levels.

Put t=Σ wt Tᵢ and

    d = Σᵢ Σₓ [1−Xᵢ²/64 + 1−(Yᵢ−rᵢ)²/64].

All terms are nonnegative if grouped by slice. By Parseval,

    d = (2 Σᵢ Σₓ rᵢYᵢ−2048)/64 ≤ Σᵢ (16·2^jᵢ−8) ≤224.

The three possible contributions to the upper bound are 8,24,56. If two rank-four odd phases have equal Sᵢ, subtract 64 from this upper bound because the sum of two magnitudes is at most 512 on the sixteen common frequencies, saving 512·128·16/(512·32). We always spend at least 7t/16 on the Tᵢ ones, since there |Xᵢ|≤6. The origin, on a Tᵢ zero, contributes one more unit.

Write D for the common fourth-order part of the eight slices of Y after dividing order-four coefficients by four modulo two. Write E for the analogous common fifth part with division by eight. They are common by the next order of divisibility. Define

    Hᵢ=(Yᵢ−rᵢ)/4 mod 2,      Kᵢ=(Xᵢ−2Tᵢ)/4 mod 2.

They have degree at most four with fourth parts D+Γ(Uᵢ), D+Γ(Rᵢ), where Γ is the exterior divided square. This follows by expanding quadratic signs to modulus eight, using 2T=1−(−1)^T. Each Hᵢ one, and each Kᵢ one on Tᵢ=0, costs 3/4 of a unit. They do not overlap the origin charge. A nonzero unrestricted quartic costs at least 24 and an unrestricted cubic at least 48. At rank four Γ is the product of a basis of the polar image, so determines that four-dimensional space.

When Hᵢ=0, let Pᵢ=1+(Yᵢ−rᵢ)/8 mod 2. This is exactly the indicator of Yᵢ=rᵢ, spending its full weight. Similarly when Tᵢ=Kᵢ=0, let Pᵢ on that even slice be 1+Xᵢ/8 mod 2, the indicator of zero. All such P have degree at most five. For even slices and for odd polar ranks zero and two the fifth part is E. Indeed a quadratic sign of rank at most two is an affine sign times one product sign. In fixed coordinates its integer coefficients of order j≥1 are divisible by 2^(j−1), by expanding the two linear factors. For rank-four phases of common image W choose coordinates (u,z) with the four u forms spanning W. Then rᵢ is a quadratic sign on u times a character of z with frequency λᵢ. The coefficient on the full u monomial is four modulo eight before multiplying by the character. Thus Pᵢ has fifth part E+Cλᵢ, with C the product of the four u forms. For these phases Sᵢ is determined by λᵢ. In particular the degree-five bound holds for each odd slice separately by choosing adapted coordinates. We shall use the minimum weights 16 and 32 in degrees five and four on nine bits.

Finally the ordinary integer sum of all eight slices has x-degree at most two modulo sixteen. This follows from summing the index characters, leaving the transform of a sign on nine bits, whose order-j coefficients are divisible by 2^(j+1) for 1≤j<9.

## Counting nonzero even polars

Let k count the nonzero Rᵢ. Each forces weight at least 128 in Tᵢ, and rank at least four forces at least 192. Any nonzero affine Tᵢ weighs at least 256. Consequently k=4 is impossible, and at k=2,3 the slices of zero polar all have Tᵢ=0.

For k=3 the lower bound 169 on d forces at least three odd ranks to be four, since three contributions 56 and one 24 allow 192 and two contributions 56 with two 24 allow only 160. To justify the remaining possibility of a single lower rank, note that it permits at most 23 beyond the lower bound. Thus all four Hᵢ vanish and D must equal all four divided squares, impossible for mixed ranks. With four rank-four phases the margin is at most 55. Thus D is nonzero, since otherwise four Hᵢ cost 96. The even zero slice costs at least 24 from Kᵢ, leaving room for at most one nonzero Hᵢ. All phases with Hᵢ=0 have common image, and their Fourier supports must be distinct because a loss of 64 is impossible. Their fifth parts in Pᵢ are therefore distinct. At least two Pᵢ are nonzero, costing at least 32 in addition to 24. This exceeds 55.

For k=2 the nonzero polars A,B have rank at most four by the formula for the odd polars. If both have rank two the upper bound 160 compares with the lower bound 113. At least one odd rank must be four, since otherwise the upper bound is 96. Then exactly two are four, and either D=0 with two nonzero Hᵢ, or D≠0 with two unrestricted nonzero Kᵢ. The minimum cost 48 exceeds the margin 47. If one rank is two and the other four the lower bound is 141, so A+B must have rank four by the upper bound. The margin is at most 51. Either D=0 gives three nonzero Hᵢ or D≠0 gives two nonzero Kᵢ and the nonzero Hᵢ of rank-two phase, both impossible. If both ranks are four the lower bound is 169, and A+B must have rank four as otherwise we have at most 160. Now use exactly the k=3 argument with one more zero slice.

At k=0 all phases are affine and d≤32 forces every Tᵢ=0. Then D=0 since otherwise all eight quartics are nonzero, and no Hᵢ or Kᵢ can be a nonzero cubic. Thus all eight P exist, with E=0 by cost. Only one can be nonzero, necessarily on the slice through the origin, with weight 32 and degree four. But the sum of all eight slices modulo sixteen equals eight times this P plus four affine signs. Each such sign has all order-four coefficients divisible by sixteen. This contradicts the degree-two bound on the sum.

## A single nonzero even polar of rank two

At k=1 write R for the nonzero even polar. The odd polars are R,R,R,0, so R has rank two or four. The nonzero even polar occurs on the special slice X with phase T.

At rank two the upper bound is 80 and the contribution from t alone is at least 56. Hence all other even phases vanish. The seven other slice corrections Hᵢ,Kᵢ vanish by the margin of 23 beyond the origin. Their P have common top E, necessarily zero by their combined minimum if E≠0. Thus each of the seven P vanishes and the origin is on X. On the special slice K vanishes on T=0. The weight of T is 128 by the bound.

Take coordinates (u,z) with two u forms spanning the image of R and z on the other seven bits. T depends only on u since it is unbalanced. On each of the three u values with T=0 put P=1+X/8 mod 2. Its combined weight is at most 24. On these cells the sum of all slices is eight times P plus the four odd signs, modulo sixteen. At fixed u these signs are affine in z. Consequently P has z-degree at most three, and its cubic part is common to the three cells since changing the sign of a character does not affect the cubic coefficients modulo sixteen. If the common part is nonzero the weight is at least 3·16. Otherwise the cell containing the origin costs at least 32. Either way the margin is exceeded.

## A single nonzero even polar of rank four

The upper bound is now 176. The special T contributes at least 84, leaving at most 92. Thus the other even phases vanish. If D≠0, the three other even slices and the affine odd phase cost at least 96, so D=0. The three rank-four odd Hᵢ cost at least 72 combined, leaving at most 20, hence T has weight 192. For the three other even slices and the affine odd phase, Kᵢ,Hᵢ vanish since they have degree at most three. Their P all vanish by the common E argument. The origin is on X.

Choose (u,z) as before with four u and five z coordinates. T depends only on u and is zero at ten u values. Write C=u₁u₂u₃u₄. Each rank-four Hᵢ has fourth part C and weight at most 32+20·4/3<64. A z derivative is quadratic or lower, and weighs less than 128. It must vanish. Thus each Hᵢ is the indicator of one cell u=uᵢ, of weight 32.

Define Pᵢ on each rank-four odd phase by

    Pᵢ=1+(Yᵢ−rᵢ−4Hᵢ)/8 mod 2.

It spends its full weight off the cell uᵢ. The integer lift of Hᵢ depends only on u and E=0, hence Pᵢ has degree at most five with fifth part Cλᵢ. In fact no z terms of degree at least two occur. A z quartic has constant coefficient and would cost 15·2=30 off the cell. A z cubic has affine coefficient, costing at least 7·4=28 if nonzero. A z quadratic has coefficient of degree at most two, costing at least 3·8=24 if nonzero. It follows that every nonzero restriction of Pᵢ to a cell other than uᵢ costs at least sixteen.

We now show that if Pᵢ is supported inside uᵢ the upper bound 176 drops by at least four on that odd phase. Indeed there Pᵢ is affine in z with slope λᵢ, by its fifth part. Also Yᵢ−rᵢ=±4 there with sign (−1)^Pᵢ. Since rᵢ has the same z slope, the z transform of Yᵢ on the row u=uᵢ at λᵢ has magnitude 96 or 160. On Sᵢ put

    hat(Yᵢ)(ξ)=128 sign(hat(rᵢ)(ξ)) (4−δ(ξ)),    δ≥0.

Attaining the upper bound on this phase would require δ=0 throughout Sᵢ. This would give a z transform of magnitude 128 on that row by inversion in the four u frequencies, since hat(Yᵢ)=4 hat(rᵢ) on Sᵢ would suffice. Each unit of δ can change this value by only eight. Thus Σδ≥4 and each unit loses exactly one from the upper bound on d. The losses are additive over phases.

If any Pᵢ has a nonzero restriction off uᵢ we spend sixteen and lose at least eight on the other two phases, impossible. Thus the upper bound drops by twelve and only eight units remain.

On the special slice K has fourth part C and its weight on T=0 is now at most ten. On this level it vanishes. Indeed a z cubic term would cost 10·4=40 since its coefficient is common. A nonzero z quadratic term has affine coefficient in u, nonzero at at least four of the ten zeros by the rank-four spectrum, costing 4·8=32. Any cell containing a nonzero affine restriction in z costs at least sixteen.

It remains to count P=1+X/8 modulo two on the ten cells of T=0. This is the zero indicator and is nonzero at the origin. As in the rank-two argument, sum all eight slices modulo sixteen. The terms besides eight times P on this level are the four odd signs, terms depending only on u, and eight times words of z-degree at most one. Thus P has z-degree at most three and any z cubic is common to all ten cells, impossible by the weight bound of eight. The coefficient of each z quadratic term on these cells is the restriction of an affine word in u. Indeed on the sum side the corresponding integer coefficient is constant modulo sixteen by the degree-two bound. In an odd sign the coefficient is zero or four times the sign on u, which is four minus eight times its binary phase. The phase on u is either affine or differs from T by an affine word. In either case its restriction to T=0 is affine. Subtract and divide by eight. A nonzero coefficient on these cells would therefore cost at least 4·8=32. Hence P on the origin cell is affine in z and costs at least sixteen. This final contradiction proves the proposition.
