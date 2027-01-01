# Weight 1024, a varying line with nonconstant uv coefficient

Use [the balanced comparison](balvar8.md), with T=q+z. Suppose the matrix variation has dimension one and both uv coefficients vary. We exclude this case. Throughout, the ceiling on j+f is 3128/28. Put t equal to the varying bit of F, and t' equal to either t or 1+t for J. Use the forms

    F=t uv + z(bu+cv) + M_u u + M_v v + M_z z + A
    J=t'uv + z(b'u+c'v) + L_u u + L_v v + L_z z + B.

The weights and frequency comparisons allow independent affine translations of the internal coordinates for the J estimate. Only the F transformation must also be used on X in its frequency tests. The masks are in v,u,z order. Let k=b+2c and j' = b'+2c'. The old argument handles (j',k)=(0,0) and (1,0), so we need only (0,1),(1,1),(1,2).

Use Q for the rank-six restriction of the polar of q to the seven-dimensional direction of a half. In adapted coordinates Q is on six bits with one extra bit d, and the eight-bit polar is Q+td. Write C₃ and C for the respective divided squares. A type ik gives the half-ranks of a two-form before and after adding Q.

## Finite comparison

Run the [seven-bit enumeration](check_uvline.cpp) and [price calculation](check_uvline.py) next to check_balvar8.cpp.

    g++ -O3 -std=c++17 check_uvline.cpp -o uvline
    ./uvline | python3 check_uvline.py

The old necessary conditions give 1034,59,37 assignments respectively. The new comparison gives 22 in total. Its columns are j',k, the seven rank pairs, two quartic floors c₀,c₁, and prices for J, the paired half of F beyond 16, the affine half of F, and the remaining allowance. Prices are scaled by 504. We keep the old bounds too.

### Seven-bit quartics

For rank pairs of P,R,P+R we lower-bound the weights of words with top PR, and with top C₃+PR. For each quartic form take its exterior dual three-vector. Contract with each nonzero linear form and let the maximum resulting rank be 0,2,4 or 6. The bounds are 0,8,12,16 respectively. Indeed on both levels of the contracting form the top is dual to the contracted matrix on the six-dimensional direction. The [Gram argument](../spectral/zero.md) gives the nonzero rank plus two on each level.

The program uses all 21-bit alternating forms, with Q represented by the pairs 01,23,45 in zero-based numbering. It reduces the first form P under ten substitutions preserving Q, namely the six coordinate symplectic transvections, the transvections on the sums encoded by bit masks 5,20,21, and adding coordinate zero to the last coordinate. Breadth-first orbit enumeration gives 23 representatives. For each, all second forms R are used. No assertion that these substitutions generate the whole stabilizer is needed. The first table uses 4i+k as the internal code for ik. It retains the least second bound for each possible first bound, enough to minimize either one separately. The Python step sorts the three pairs since exchanging generators preserves the exterior product.

### Prices for J

Use the previous prices with the following refinements. On a zero matrix take half the union size of nonzero labels, using the sum of minimum weights over the seven projections divided by eight, plus any forced B errors on the common zeros. In polar dimension one with rank two this gives at least 22. Indeed a nonminimal support or extra affine label costs at least 32. Otherwise the support is a five-flat. Each of its three avoiding hyperplanes has restricted Q of rank at least four, hence at least four B errors. Each point off the support is counted twice. In type 30 take at least 30 by the degree-six product argument in the old comparison.

In dimension two with three rank-two polars add four to the union price. If the generating labels have three minimum scalar weights, their supports intersect in 16 points so have a common defining equation at the same level. The opposite six-flat gives four errors. A nonminimal weight adds at least eight, and an additional nonzero affine label also suffices by the projection sum.

On a nonzero matrix the radical bit λ costs wt(λ)/4 above 32. On λ=0 the wrong constant costs 1/2 per index. In polar dimension at most two, for a nonzero radical polar choose a paired basis and add paired bits to the radical variable to make one paired polar zero. The discrepancy then retains top C₃. For a rank-two λ add three by the avoiding hyperplanes above. For type 30 add one by multiplying the discrepancy by 1+λ. If λ is affine, a nonzero one costs at least sixteen over baseline. For zero λ use the quartic table on the paired polars, whose product is zero in polar dimension below two.

### Prices for F

On either half put

    N=(M_u+qb,M_v+qc),     D=A+qM_z,     λ=M_z+bM_v+cM_u+bc.

In the following formulas polar forms on a half are denoted by the same letters as their functions when forming exterior products. Write P,R for the two polars of N and S for that of M_z. On t=0 let s be the number of N zeros and e the number of D ones at those zeros. The uv coefficient of the active parity bit has quartic part PR by [the affine calculation](balvar8.md). Its weight floor c₀ comes from the first quartic table. On t=1 the inactive paired discrepancy is D+N_u N_v and the active parity coefficient differs from it by degree at most three. Their common top is

    C₃+PR+QS.

Call the common weight floor c₁. If PR is forced zero, apply the second table to Q,S. Also try all four shifts adding Q to two members of the triple P,R,P+R, or none. For the shift leaving member p unchanged, add that member to S to preserve the top. Adding Q itself to S has no effect. Whenever one of the resulting S or S+Q has rank at most two and the other rank six, C₃+QS is the divided square of the rank-six member by the divided-square addition law. Apply the second table relative to that new form. The routine look computes the required pairs by xoring the masks. An absent triple rules out the row.

For the affine half use the following price, minimized over the appropriate scalar weights and integer e.

    (128−s)/4 + e/2 + max(c₀/4, 3c₀/14 + (18s−36e−γ)/56).

The scalar weights of N are 64 or 64±64/2^i in half-rank i. Their sum is twice 128−s. If s=128 use at least the floor for C₃+QS for e. The script uses the two integers around the intersection of the price lines and the lower endpoint. Here γ is 128 times the smaller of B,B' in the [balanced comparison](balvar8.md). The test uses frequency (b,c) and sign of M_z, either on the whole half or on N=0 only. The first entry in the maximum uses 224 per parity point instead of 192 and drops the frequency estimate.

For the paired half take 16 plus the minimum over even w≥c₁ of

    w/4 + max(c₁/4, 3c₁/14 + (1152−18w−β)/56),
    β = 128(2^i+2^l) − 16·4^l,

where w is the weight of the inactive discrepancy and il the type of λ. This tests the active mean with the sign of λ as in [the paired proof](pairvar8.md). At z frequency zero its Fourier bound is 128·2^i. At z frequency one there are twice 4^l coefficients of normalized magnitude 1/(2·2^l) from extending a seven-bit quadratic sign by zero. Each occupied frequency loses eight units in the numerator by the correlation adjustment, giving the stated subtraction. The affine-half test uses a different internal frequency so has no conflict with this one.

## The 22 rows

The following exclusions use prices without the scale factor. In all but the last offset pair, k=1, so b=1 and c=0. Where we refer to a minimum rank-two label or a minimum scalar projection, the weight is the smaller biased weight in its rank.

### Offset (1,1)

The only row has free polar types 03,21,21 and z type 32. The affine N polars have types 03,12,12. Its common zeros number at most 96, and unless this maximum is attained they number at most 64 by the affine and rank-two weights. The latter costs at least sixteen, above the available 5400/504+1. Thus the common zeros are the complement of a five-flat.In particular the affine inactive label with zero polar is identically zero.

Let U=(X_{uv}+4t)/8 modulo two in the index variables and z. It is quadratic or lower. On the affine half the active parity coefficient on uv is U evaluated at z=q+1, as the v label vanishes. It has degree at most three there and must vanish. Otherwise its weight of at least sixteen costs more than the spare unit even using only 3/14 per point above the frequency price. Writing U=U₀+zU₁, the affine U₁ has constant restriction on that half, since multiplication of a nonzero linear form by Q gives a nonzero cubic. Consequently U evaluated at q+1 has polar zero or Q on the paired half. Indeed the two U₀ restrictions have the same quadratic part. But on that half the sum of the inactive discrepancy and active parity coefficient is

    λ + M_u + M_v + (q+1)(b+c) + U(x,q+1)

by the sign expansion. Its polar is S plus that of M_u, up to adding Q, since b=1 and M_v has zero polar. The type of S plus the polar of M_u is 32, so this sum weighs at least 48. The price of the two words together is at least 48/4 above the paired baseline, in place of six, impossible.

### Offset (0,1) with nonzero z polar

There are nine such rows. In each the zero class of J has at most one independent label as a function, since any extra affine projection raises the union charge by at least sixteen before the constant-error floor. For the eight rows of z type 22,23,32 or 33, L_v vanishes on t'=0. Write L_v=t'ℓ for ℓ affine. Then B'=B+ℓL_u agrees with B wherever the zero class has zero labels, and gives the paired discrepancy on t'=1. The indicator (1+L_z)B' weighs at least six. Its degree-six part is C times the full polar of L_z. The [Gram matrix calculation](three.md) gives rank at least four, since both L_z and L_z+q already have rank at least four on the seven-dimensional direction. Each such point adds at least 1/2, exceeding the largest allowance of 1152/504.

For type 13 the zero-class label has minimum weight 32. The three avoiding hyperplanes already charged six constant errors. In fact there are at least eight. If a defining form involves d then two avoiding hyperplanes have rank six for Q, giving at least (8+8+4)/2. Otherwise the equation plane is isotropic for the inverse of Q on its six coordinates, since adding this type 13 form does not change rank. On each of the three parallel five-flats off the support the restricted rank is two, so B has degree at most three. Each such flat contributes zero or at least four. Each pair of these flats contains at least four errors by the hyperplane bound, proving the improvement.

### Offset (0,1) with a single free polar

These eight rows have zero z polar and types 12,21,22 or 30 for the single free polar. The radical label L_z must vanish on the paired J half since a nonzero affine costs sixteen instead of the eight allowed for constant errors. It vanishes on the other half as well by the union estimate. There is only one independent free label on t'=0, again by the union estimate. By a change of paired basis make the other label zero there and hence t' times an affine form. Clear that label by an affine translation of its partner. For J alone we have

    J=B+t'uv+Lv

where B retains the original top. On t'=0 the scalar L must be minimum. Any increase in weight costs at least four, more than the allowance even retaining just the projection price for the larger ranks, and in type 12 a nonminimum costs sixteen more before constant errors.

The paired B has at most twenty ones, allowing for its floor sixteen. It is independent of d. Indeed the difference between the two six-bit sections is quadratic at most, so if nonzero it must have minimum weight sixteen. Off its support, the three avoiding hyperplanes in six variables have restricted rank four, giving at least two ones of B on each with multiplicity two. These at least three ones occur in both sections, forcing 22 in total. Consequently on t'=0 the derivative of B in d is Q up to affine terms, by the term t'dQ of C.

For types 12,21,22 this forces too many B errors at L=0. If L is independent of d, write i,k for its type. Counting over the six paired bits, the derivative has weight at least 28 and its sum with L has weight at least 32−32/2^k. Therefore its weight on L=0 is at least

    (28 + 32/2^i − 32/2^k)/2.

For type 12 this is eighteen in place of six, and in the other cases at least ten in place of zero. Only type 22 can involve d by the complementary splitting for 12 and 21. Write L=dℓ+L₀. On the five-bit hyperplane ℓ=0 the residual rank of L₀ is two by eliminating the pair containing d. The same holds for L₀+Q. The derivative there has weight at least twelve and its sum with L₀ at least eight. Since L is minimum it has just eight ones on this five-space after removing the d multiplicity. The derivative at L₀=0 has at least six ones, again impossible.

It remains to exclude type 30. The affine F price must be at most 3128/28−70−16−8=17+5/7. Hence s>56, and N reduces to a single type 30 scalar with s=64 or 72. Indeed an extra nonzero affine projection would leave at most forty common zeros. Since L_z vanishes, M_z is affine. Thus the affine D has top C₃. If s=64 the scalar has form d plus a nonsingular quadratic in six variables. Substituting its zero graph into D gives top C₃+QH for a two-form H, nonzero by the odd-sum test. Thus e≥4 and the price is at least eighteen.

At s=72 the scalar is independent of d.The elementary inactive price gives e≤7. The errors on the scalar zero set come in repeated pairs at the two values of d. To see this first suppose e≤5. The d derivative is quadratic on six variables. A quadratic that does not vanish on the 36 zeros of a minimum nonsingular scalar has at least six ones there. Indeed unless it equals zero or the scalar, its weight and that of its sum with the scalar total at least 16+24 by rank subadditivity. If e≥6 then the affine price is at least seventeen and the paired inactive discrepancy weighs at most eighteen, since the paired parity coefficient already weighs at least sixteen. This discrepancy has top C₃, so by the preceding two-section argument it is independent of d. We can arrange N_u=0 on the affine half by adding u to v if necessary. Thus N_u=tℓ globally with ℓ affine. The paired discrepancy is D+ℓN_v on t=1. Its difference with the affine D has cubic top dQ+ℓQ modulo quadratics, since N_v has polar Q and M_z is affine. Hence on the affine half the d derivative of D has polar zero or Q. On the scalar zero set it is affine, and a nonzero restriction would have at least sixteen ones. This proves repetition in both cases. On one d section the number e/2 is odd, by the full degree-six coefficient in the product of D by the scalar complement. Thus e=2 or 6.

Test the true signs on the active group N=0. The mean absolute unnormalized Fourier transform of its signed indicator in the seven-bit direction is the mean on the six bits, ignoring the affine modulation M_z. The z frequency one has the same mean since q is affine on this set. Write the common mean as b. Thus the affine price is at least

    14+e/2 + (18·72−256b)/56.

Initially the unsigned 36-set has transform 36 at zero and ±4 elsewhere. At one error the mean becomes 4.25. Indeed the signs of these transform values form a bent sign, with transform eight at any point of the set. Flipping one point decreases the absolute sum by sixteen. At three errors, using the original signs as multipliers would give sum 288−3·16. An absolute value can exceed that signed value only where all three error characters agree, at most sixteen frequencies since two distinct differences are independent. The excess is at most four each. This gives b≤304/64=4.75. Both bounds contradict the allowance.

### Offset (0,1) with two independent free polars

In the four remaining rows L_z vanishes globally by the same affine prices. Denote the polar of L_v by P of type 30 or 31, and the type 12 polar among L_u,L_u+L_v by R. The third polar P+R has type 21. The J zero class attains all three minima with no B errors on their common zeros, since each departure increases the price by at least one and the maximum allowance is 360/504. On the paired J half the discrepancy B+L_uL_v has exactly eight ones, since its floor is eight and weights are even.

Write Q=R+K where R and K are complementary pairs of ranks two and four. For type 31, W=P+Q has rank two and shares an equation with R since W+R has rank two. Its plane also meets the image of K because K+W has rank four. Thus W=ab for forms a in the plane of R and b in the image of K. The discrepancy on the paired J half has top C₃+PR equal to the volume on K, so is a minimum indicator depending only on those four coordinates. The difference of its two t' sections has cubic top dQ+ℓP+mR for linear ℓ,m. On the common zeros on t'=0, taking the derivative in d forces Q to be affine there, since the minimum labels have no d dependence and P,R equal affine terms there. This is impossible. Indeed R and K+W are complementary forms with the latter obtained from K by adding a to the partner of b. In these coordinates their common zeros are a product of a three-set and a ten-set, each affinely spanning its own coordinates, with d free. The restriction of Q is ab up to affine terms, which is not affine on that product.

For type 30 the paired F floor is attained, and on the affine half the two N polars span Q and R. The best remaining affine price is at most 10944/504. The common zero set has size 60. Indeed its maximum of 60 requires the three minimum weights 32,48,56. Size 56 would change only the last weight, impossible as the first two minimum supports on disjoint coordinates already determine the third weight. Size at most 52 costs at least 19+12/4. Hence N=0 is the same kind of product of three and ten points with d free, and e≤3 by the price 17+e/2+3. The errors are repeated across d. A nonzero quadratic restriction on this product without d weighs at least four. If two of the three rows differ, their difference is nonzero affine on the ten-set and weighs at least four since the set is the zero set of a nonsingular hyperbolic quadratic on four bits. Otherwise the three identical rows each have even weight by multiplication by the quadratic complement. Apply this to the derivative in d.

If e=2, test the true signs again, with the modulation by q affine on this group. The unsigned six-variable transform has absolute mean (3/2)(5/2)=15/4 by the product formula. Its smallest magnitude is two and the sign vector has transform eight at a support point as before. One flipped point reduces the mean to 14/4. Thus the affine price is at least

    17+1+3·12/14+(18·60−256·14/4)/56,

too much. With e=0 use the unsigned mean 15/4 in the same comparison. This requires equality, including exactly twelve ones of the affine parity coefficient, all on the N=0 set since off it each parity point costs 1/4 instead of 3/14.

This last coefficient has top RK. Its two d sections coincide since a nonzero quadratic difference weighs at least sixteen. On the six-bit section it has weight six with complementary-coefficient Gram matrix of rank four supported on the K directions. The affine evaluations on the six points have dimension five, since the nonzero constant vector is in their radical. Their radical therefore consists of the constants. Both R coordinates are in this radical, so are fixed on the support. Removing the corresponding two indicator factors leaves on the four remaining bits a quadratic of top K and weight six. It cannot avoid the minimum support of the type K label, since their sum would be affine of weight twelve. This gives a parity point off N=0 and the final contradiction.
