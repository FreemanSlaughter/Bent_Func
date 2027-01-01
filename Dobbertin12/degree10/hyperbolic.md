# The rank-two hyperbolic parity obstruction in degree ten

Let F be a balanced sign on twelve variables, with Walsh peak at most 72, and suppose Y=hat(F)/8 is integral. Then Y modulo two cannot be the product of two independent linear forms. This excludes the weight-1024 hyperbolic type of quadratic parity. All transforms are unnormalized.

Suppose to the contrary that coordinates (a,b,x), x∈F₂¹⁰, give Y≡ab mod 2. In these coordinates the coefficients of Y of orders j=2,3,4,5 and higher are divisible by 1,2,4,8 respectively: expand each Walsh character into a product of 1−2a_i u_i and use the even number of summands up to order eleven.

On the three even slices 00,10,01 put T_i=Y_i/2 mod 2 and on the odd slice put q=(Y_11−1)/2 mod 2, r=(−1)^q. Each T_i has degree at most three and they have the same homogeneous cubic part C. Also q=T_00+T_10+T_01 up to an affine term, since the second difference of Y in a,b has all x-degree ≥2 terms divisible by four.

Let t be the sum of the three weights of T_i. Parseval gives

    ∑_{even slices}(64−Y²) + ∑_{odd slice}(81−Y²) =17·1024.

Every T_i=1 costs at least 28 and the origin contributes 64 independently. Thus t≤619. The odd slice also satisfies

    9 ||hat(r)||∞ ≤ 512 + (17·1024−28t−64)/2.                          (1)

Indeed, |hat(Y_11)|≤512 by the four physical slices of F and Walsh inversion. Also rY_11 is −7,−3,1,5 or 9, so 9−rY_11≤(81−Y_11²)/2.

## A short classification of C

At least one T_i has weight ≤206. Every nonzero derivative of this polynomial has weight ≤412. Its quadratic part therefore has polar rank at most four, since rank six or higher gives weight ≥448.

If all contractions of the cubic part have rank ≤2 and C≠0, then C is decomposable. Indeed normalize one contraction to x₂x₃. In the highest-degree part we may replace x₁ by x₁ plus a linear combination of the other coordinates to remove any other term involving x₂x₃. In the remaining coordinates z we then have

    C=x₁x₂x₃+x₂A(z)+x₃B(z)+D(z).

The contractions at x₂ and x₃ force the quadratics A and B to vanish, as they would supply additional rank beyond the displayed pair. Contraction along the sum of the first direction and an arbitrary z-direction similarly gives D=0.

Otherwise take a rank-four contraction and write T_i=sQ(y,z)+h(y,z), with s one bit, y four bits and z five bits. Q has weight ≤206 on nine variables, so its rank-four weight formula gives 192. After a change of affine coordinates, Q=y₁y₂+y₃y₄. Thus

    wt(T_i)=192+2·|{(y,z) : Q=0, h=1}|.

The exceptional set has size at most seven. Every point of Q=0 lies on an affine seven-space inside Q=0: view the four y-coordinates as entries of a 2-by-2 matrix with determinant Q and use a plane of matrices with a common nonzero kernel vector, together with all z. A nonzero cubic restriction on such a space would have weight at least sixteen. Hence h vanishes on Q=0.

Expand h in z. Its terms of z-degree at least two have affine or constant coefficients in y, necessarily zero since the ten zeros of Q span the four-space. Each coefficient linear in z has degree at most two in y, vanishes on Q=0, and is a multiple of Q. The constant coefficient, of degree at most three, is Q times an affine function of y. For completeness, the six points Q=1 affinely span the four-space (their intersection with a hyperplane has size ≤4 by the quadratic Walsh spectrum). The degree ≤3 functions supported on those six points are exactly their even-weight functions, a space of dimension five, equal to Q times the five-dimensional affine space of functions. Multiplication by a nonconstant affine function gives genuine cubic degree since its linear part wedges nontrivially with the rank-four form. This proves both coefficient assertions. Absorb the affine factor of h into s. Consequently C is equivalent to s(y₁y₂+y₃y₄).

These changes of coordinates take place inside the x slices. They leave (1), the weights, and the relation among the four Boolean phases intact.

## Excluding the two nonzero cases

If C=s(y₁y₂+y₃y₄), each T_i=sQ_i+h_i with h_i of degree ≤2 and Q_i differing from that rank-four form by affine terms. Each weight is ≥192 and hence ≤235. Thus every Q_i has weight 192 on nine bits and is a translate of the same form in the four y-coordinates. The set where Q_i=0 and h_i=1 has size ≤21, so h_i must vanish there. Indeed if h_i has quadratic z-terms they contribute at least eight points over each of ten y. If it has nonzero linear z-terms, the coefficient of some z_j is a nonzero affine function of y and so is nonzero on at least four of the ten zeros of Q_i, costing sixteen each. If h_i is independent of z, one nonzero value on these ten points costs 32. Therefore h_i is a constant multiple of Q_i, by the same support argument as above. Each T_i=(s+c_i)Q_i. On one of the two s slices, an even number of Q_i occur, so q is affine there. This gives ||hat(r)||∞≥512, since taking the two frequencies in s gives the sum and difference of the two slice coefficients. This contradicts (1) with t≥576.

If C=x₁x₂x₃ every T_i has weight ≥128 and hence ≤363. Write u=(x₁,x₂,x₃) and let z be the other seven bits. Normalize each T_i separately with u unchanged. If its pure z quadratic has rank 2s, complete its pairs by affine shifts depending on u. This leaves a cubic in u with leading term u₁u₂u₃, the s pure pairs, and a linear function of the radical coordinates with affine coefficients L(u). The bias sum of (−1)^{T_i} is ≥298 and equals 2^{7−s} times a sign sum on L(u)=0. When L≡0 this last sum is ±2 or ±6, since the three-variable cubic has odd weight. Otherwise its absolute value is ≤4.

Thus the only possibilities are weight 128 (s=0, L≡0), weight 256 (s=0, L=0 on a plane), and weight 320 (s=1, L≡0). The weight-128 functions depend only on u. At least two T_i have weight 128 because t≤619. Consequently q equals the third T_i plus a quadratic in u and an affine term. If all weights are 128, the peak of r is 768, since a three-variable cubic sign has Walsh magnitudes 2 or 6 and must attain 6. If the third weight is 256, choose the radical frequency to select a plane of four u values and then a frequency in u giving absolute sum ≥2 by Parseval, so the peak is ≥256. If the third weight is 320, the same pure-pair normalization gives peak 2⁶·6=384. These three lower bounds contradict (1) for t=384,512,576 respectively.

## Excluding C=0

Now q is quadratic, of rank 2j. By Parseval,

    d=∑_{even slices}(1−Y²/64)+∑_{odd slice}(1−(Y−r)²/64)
      =(2∑rY_11−1024)/64 ≤16(2^j−1),

because the absolute sum of the Walsh transform of r is 1024·2^j and |hat(Y_11)|≤512. All the terms are nonnegative. Thus 1+7t/16≤16(2^j−1). The case t=0 gives j=0, impossible. Each nonzero quadratic has weight at least 256, so j≥4. Two nonzero T_i would both have weight 256 by t≤619 and the quadratic weights, forcing q to have rank at most four. Thus exactly one is nonzero, has the polar rank 2j of q, and gives t≥480.

Take one even slice where T_i vanishes. The functions H_i=Y_i/4 mod 2 and H_o=(Y_11−r)/4 mod 2 have degree ≤4, and their sum has quartic part

    ∑_{p<q} x_p y_p x_q y_q

in paired coordinates for the polar form of q. Indeed the order-four coefficients of Y_i and Y_11 agree modulo eight, while the quartic part in r arises from choosing two quadratic factors in the sign expansion. On each six-dimensional slice varying just three pairs, the quartic part is dual to a nonsingular alternating matrix of rank six. The support of H_i+H_o must therefore have at least six points on each slice: the sum of the outer products vvᵀ of these support points has zero diagonal and off-diagonal entries equal to the complementary quartic coefficients by summing over the six-bit cube. This gives weight at least 16·6=96.

On the other hand, a one of H_i costs 48 units in the initial Parseval budget and a one of H_o costs at least 56. Neither contribution overlaps the T_i costs or the origin. Thus 48·96 ≤ 17·1024−28·480−64=3904, impossible. This proves the obstruction.
