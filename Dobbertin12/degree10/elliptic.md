# A partial exclusion for the elliptic rank-two parity case

Let F be a balanced twelve-variable sign of Walsh peak ≤72. Suppose Y=hat(F)/8 is integral and its parity is a+b+ab in linear frequency coordinates (a,b,x), where x has ten bits. Write Y_0 for the even slice and Y_1,Y_2,Y_3 for the odd slices. The following argument rules out the case in which all three phase functions

    q_i=(Y_i−1)/2 mod 2,   i=1,2,3,

have degree at most two and polar rank at most four. It makes no construction assumption.

## Basic estimates

Write r_i=(−1)^q_i, rank(q_i)=2j_i, and T=Y_0/2 mod 2. As in the hyperbolic case, T equals the sum of the q_i up to an affine term. In particular it is quadratic. By Parseval,

    d = ∑(1−Y_0²/64) + ∑_{i=1}³ ∑(1−(Y_i−r_i)²/64)
      = (2∑_{i=1}³ ∑ r_iY_i−3072)/64 ≤16∑_{i=1}³2^{j_i}−48 ≤144.             (1)

Indeed |hat(Y_i)|≤512 and ||hat(r_i)||₁=1024·2^{j_i}. Write S_i for the affine (2j_i)-flat supporting hat(r_i), and W_i for its direction, the image of the polar map. If j_i=2 then |hat(r_i)|=256 on S_i.

At each physical frequency ξ of the ten-variable transform, let z_i(ξ)=hat(Y_i)(ξ)/256. The four z_i are the Walsh transform divided by two of the four physical signs with fixed ξ, so either one z_i=±2 and all others are zero, or all four are ±1. If j_1=j_2=2 and S_1=S_2, the bound in (1) decreases by at least 64: on each of their sixteen frequencies |z_1|+|z_2|≤2 in place of 4, costing 2·256·256/(32·1024)=4 units per frequency. If all three supports coincide at rank four the decrease is at least 96.

Put H_i=(Y_i−r_i)/4 mod 2 for i=1,2,3. Where H_i=1 the corresponding defect is 3/4. The order-four coefficients of the four Y_i agree modulo eight, since all terms of order five or higher are divisible by eight. Thus H_i has degree at most four with quartic part D+C_i. Here D is the common fourth-order part of the Y_i after dividing those coefficients by four, and C_i is the divided square of the polar form of q_i. For rank ≤2 we have C_i=0, and for rank four this is the volume form on W_i, the product of four independent linear forms spanning W_i in the top-degree exterior algebra. This follows by expanding r_i into factors (1−2m) over its monomials. Distinct W_i at rank four give distinct C_i. When T=0, set H_0=Y_0/4 mod 2 as well. Its quartic part is D, and each one costs 3/4. Every nonzero H_i costs at least 48 by minimum distance.

When H_i=0 on an odd slice put P_i=1+(Y_i−r_i)/8 mod 2. This is its zero indicator for Y_i−r_i, and its weight is the full defect on that slice. It has degree ≤5 and a nonzero P_i costs at least 32. In any fixed linear coordinates let E be the common fifth-order part of the Y_i after division of those coefficients by eight. For j_i≤1 the quintic part of P_i is E. Indeed, r_i is the sign of a product of two linear forms plus an affine form, allowing zero factors. The integer lift of a linear form has order-k coefficients divisible by 2^{k−1}. Expanding the product sign and the affine sign separately shows that the order-k coefficients of r_i for k≥1 are divisible by 2^{k−1}. In particular those of order at least five vanish modulo sixteen.

Whenever rank-four phases are compared below, they have a common polar image W. Choose a common linear coordinate system (u,v) with u the four forms spanning W, and recompute E in this system. Then each such sign is the product of a rank-four quadratic sign on u and a character at some λ_i on v. Its Fourier support is the coset S_i=W+λ_i. The u-sign's fourth-order coefficient is 4 modulo eight, while the order-k terms in the v-character are divisible by 2^k. Thus r_i has no terms above order five modulo sixteen, and the quintic part of P_i in this system is E+D_W∧λ_i, where D_W is the product of the four u coordinates. The same calculation in coordinates adapted to any one rank-four phase proves the degree bound for its P_i. If T=H_0=0, P_0=1+Y_0/8 mod 2 has quintic part E, contributes its entire weight to d, and is nonzero at the origin.

## The case T≠0

The even slice contributes at least 1+(7/16)·256=113 from the origin and the support of T. The upper bound in (1) forces all three j_i=2, and all H_i vanish on the odd slices. Hence all C_i=D and all three W_i coincide. Pairwise equal S_i would cost 64 from (1), so these parallel flats are distinct. But then the three P_i have distinct quintic parts, forcing at least two to be nonzero at a cost of 64, impossible.

## The case T=0

The origin contributes one unit separately from the H_i, so at most two of the four H_i are nonzero. At least two of 0,C_1,C_2,C_3 must equal D.

If all j_i≤1, (1) gives d≤48. Hence all H_i vanish. If E≠0 all four P_i have degree five and together cost at least 128. Otherwise P_0 costs at least 64. Both are impossible.

If just one j_i=2, the upper bound is 80, D=0, and its H_i costs at least 48. All other H vanish, so P_0 costs at least 32 and each remaining odd P must vanish. This forces E=0, increasing the even cost to at least 64, impossible.

If just two j_i=2, the upper bound is 112. If D=0 their H_i cost at least 96 and H_0=0 forces P_0 to cost at least 32 more. Otherwise D equals both of their C_i. The other two H then cost at least 96, and these two rank-four odd slices have vanishing H. Their S_i must be distinct by (1), so their P_i have distinct quintic parts, costing at least 32 more.

Thus all j_i=2. Two of the C_i coincide with D, so two W_i coincide. The third polar form is the sum of those two, since T=0. Its image is therefore also that same four-space W, so all three C_i equal D. Now H_0 costs at least 48. The H_i on the odd slices all have degree at most three, so a nonzero one costs at least 96 beyond H_0 and the origin. Thus all three vanish.

All three S_i must be distinct. If all coincide then d≤48, insufficient for H_0 and the origin. If exactly two coincide then d≤80, while the distinct quintic parts of the P_i cost at least 32 beyond H_0 and the origin. With three distinct S_i, at least two P_i are nonzero and three nonzero would cost too much. Relabel so P_3=0 and E=D∧λ_3. Both P_1 and P_2 have weight below 64 since one costs at least 32 and the even slice costs at least 49.

Retain the coordinates (u,v) adapted to W. The weight of H_0 is below 128. A derivative in any v-direction has degree at most two, since the quartic term depends only on u. Its weight is below 256, so it vanishes. Thus H_0 depends only on u and has weight 64 since the next multiple is 128. Its support is a single cell u=u₀ with u₀≠0. Similarly the quintic part of P_i for i=1,2 is the product of the four u-forms and the nonzero form (λ_i+λ_3) on v. Every derivative along their common kernel has degree at most three and weight below 128, so it vanishes. Thus P_i has weight 32 and is the indicator of a cell

    u=u_i,   (λ_i+λ_3)·v=c_i,

using representatives λ_i depending only on v.

Take a linear hyperplane in u avoiding u₀. On its nine-dimensional lift, Y_0 is divisible by eight. Here the zero indicator 1+Y_0/8 mod 2 has degree ≤4 since the quintic top E restricts to zero. To check this, first form 1+(Y_0−4H_0)/8 mod 2 globally, where the lift of H_0 depends only on the four u-coordinates. Its quintic part is E. The restricted indicator is one at the origin, so at least 32 additional zeros occur outside the H_0 support. The total defect is at least 48+32+32+32=144, giving equality throughout (1).

## The equality contradiction

Equality forces z_i=2 sign(hat(r_i)) on S_i, and z_i=0 on the two other S_j there. Write ψ_i=(Y_i−r_i)/8. Its values are 0,±1 and its zero set is P_i. At the ten-variable frequencies corresponding to S_i, hat(ψ_i)=32 sign(hat(r_i)), and on S_3 it is zero for i=1,2.

Fix i=1 and the row u=u_i. Its v-Walsh coefficient at λ_i is ±8. Indeed invert the four u frequencies along S_i: hat(ψ_i)=hat(r_i)/8 there and r_i restricted to this row is a signed character of v with frequency λ_i, giving magnitude 64/8. The coefficient at λ_3 is zero. But ψ_i on the row is supported where the character at λ_i+λ_3 is constant, since P_i is its zero set. These two coefficients have the same absolute value, a contradiction.
