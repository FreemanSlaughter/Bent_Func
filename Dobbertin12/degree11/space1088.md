# Weight 1088, affine cells with three independent scalar labels in F

In the [affine notation](many960.md), take T of weight 136 and assume that F=A+M·v and J=B+L·v are both affine in the three internal bits. Suppose the values of M span all three dimensions. **This is impossible**, for every dimension r of the span of the label polars.

## Numerical reduction

Use units with ceiling 3264, so j=wt(J)/8 costs 28j. Use the [active and parity estimates](const960.md) and the [parallel-plane test](plane1088.md). For each of the seven nonzero projections of M let (i,k,u,n) be the half-ranks before and after adding T and the inactive and active weights. Use m(i)=128−128/2^i. If U,V denote the sums of the seven u,n respectively, the counts of nonzero labels on the two parts are U/4,V/4. For each nonzero label b, twice the sum over projections taking value one on b, minus the full sum, divided by four gives its count on that part.

The basic cost is

    28j + 14(U/4 + 136 − V/4) + Σ max(0,18s−128√s),

where s runs through the seven nonzero active label counts. Use j≥Σm(i)/8, by counting nonzero L four times. Also use the two-dimensional j estimates of [the plane test](plane1088.md) on each plane of independent polars and the [single-component floors](constbal8.md) 46,56,58,60,66, raising 60 to 62 at k≠1 and 66 to 70 at k=0. For the two-dimensional bounds one may freeze the third bit on either setting.

The [integer check](check_space1088.cpp) enumerates seven scalar profiles as in the plane test. On a line of three masks summing to zero, additionally use this elementary rule after adding T to zero or two of the terms. If two half-ranks sum to the third and both corresponding biases are nonzero, their normalized biases multiply to the third. Their polar images are disjoint and nonzero bias forces each function to depend only on its polar coordinates. The program keeps a lexicographically least list in mask order 1 to 7 under changes of basis. Profiles are ordered first by m(i)+u−n. The lower bound on the remaining terms in that order suffices for pruning since 28·68 plus 7/2 times the sum of these seven costs is a lower bound. Square roots are rounded up after multiplication by 128.

We use two possible lower bounds a₀ on the number of inactive A errors with M=0, each costing 28.

* If two affine projections E,D and their sum all have n=72 and U=336, the flat E=D=0 has 28 active and 36 inactive points. These are all the inactive M=0 positions. The restriction of T to this six-flat has rank six by its weight, so (1+T)A has odd weight there by the degree-six coefficient. Take a₀=1.
* If E is affine with n=72 and U=224, all 64 inactive points on E=0 have M=0. There T is balanced of rank six, hence has form z+q(y), q the sum of three paired products. The restriction of A is D(y)+zR(y), with D of quartic top C₃, the divided square of q, and R of degree at most two. Write A₀=D+qR. Its quartic top is nonzero since wedging with q gives the volume form. Therefore take a₀=4 by the minimum weight.

A nonconstant affine projection E also forces at least 48 in active parity costs. At any fixed values of the two other bits the derivative along the E bit of π=(X−2(−1)^F)/8 modulo two, restricted to E=1 and T=1, is A plus a cubic or lower. Indeed the X difference is 4E+8D' modulo sixteen for a cubic or lower D', by the integer lift and the degree divisibilities in [the scalar calculation](const1088.md). On E=1 multiplying the derivative formula by T gives degree six with nonzero top, hence weight at least two. There are four settings and each point costs at least six. More generally the same derivative formula holds on H=1 for any rank-two projection H, since the possible quartic of D' is the divided square of the polar of H, hence zero.

For any two independent masks compare their plane and a parallel plane exactly as in [the two-dimensional test](plane1088.md), separately on each fixed third-bit slice. Here are the changes in the estimate.

1. The p active paired occurrences cost six each per slice, raised to seven on any projected group where every occupied full label is nonzero with group size at most 50. If d counts inactive U' ones on the projected zero group, for U' the quadratic correction to the paired coefficient, subtract the difference between the projected and actual zero-group sizes and subtract a₀, taking the positive part. The remainder costs six per slice. Each further inactive A error costs 28 and can remove at most twelve.
2. For the paired coefficient Y on the Z side use the full coset Y+span(L) indexed by all eight masks with multiplicity. The mean of its eight weights is half the nonzero L count plus the number of Y ones on the L zero set. Thus any excess above j counts at most the number of Y ones on identically zero J cells. The first four polar ranks in the coset are those of the parallel plane in the original test, up to reindexing. Bound each other half-rank below using its difference from each of the first four. If two terms sum to a known label, the unknown half-rank is at least the absolute difference of the half-ranks of the other two, also after adding T to both of them. Use m at these half-ranks, divide the sum by eight and charge six per slice for the positive excess over the lower bound on j. Raising j costs more than it can save.
3. Minimize the total on one slice and double it, since the estimates have identical input on both slices. Take the maximum over planes and the separate linear parity estimate.

The output gives r, basic cost, j floor, added cost and the seven profiles written ik.u.n. Numbers of numerical lists before and after the additional tests are respectively 12 and 9, 2050 and 5, 4436 and 1, 1422 and 4 in order of increasing r. We exclude all 19 lists below. When using a new estimate we start again from the basic cost.

## Polar dimension zero

The basic cost is at least 2800 with j≥46, so L=0 as any nonzero affine projection forces j≥64. For any pair of masks the paired Y must be affine. Otherwise on each slice its weight off B is

    (wt(Y)+wt(B+Y)−j)/2 ≥ (64+46−j)/2.

At j=46 replace 46 in the numerator by 66, by the [quartic table](quartic8.md). For larger j the next value is at least 54. In either case the two slices' costs plus 28(j−46) exceed 464. Thus the corresponding U' must also be affine. Whenever the two chosen affine labels have independent slopes their product plus U' has rank two and at least 28 active ones, by the scalar list. With a constant one projection some such pair exists and the basic cost is at least 2968, so even one pair is enough.

Otherwise all seven planes force this bound. The triple coefficient of π on active cells is the restriction of an affine polynomial, by the X divisibilities and the affine internal F. The corresponding triple coefficient from Z divided by eight differs by a constant since X+Z has order-four coefficients divisible by sixteen. A nonconstant triple gives at least 64 active X occurrences and at least 128−j occurrences on B=0 for Z, too many at six each. A constant one for X costs at least 6·136. Thus π has degree at most two in v on every active cell. A nonzero quadratic part on three bits has nonzero restriction on four of the seven planes, each counted on two parallel slices, and forces at least two π ones. Thus at least 7·2·28/4 parity points occur, exceeding the budget.

## Polar dimension one

All five lists have j≥56 and basic cost at least 3080. There are two nonconstant affine projections E,D with independent slopes. A nonzero affine projection in L would give j≥(128+2·64)/4=64, too large. Thus L has just one scalar label H of rank two and weight 64.

Suppose a pair of M projections has product of rank two with polar different from that of H. On at least one slice the active paired coefficient must vanish, since a quadratic or lower with positive active weight has at least 28 active ones and 2·6·28 exceeds the margin. There U' equals this product or differs by 1+T. The polar of U' is the same on both slices since its difference is affine. Thus on both slices Y and Y+H have positive rank, since adding T to a rank-two form gives rank at least six. On H=0 there are at least (64+64−64)/2=32 ones of Y. On this set B has weight j−32 while B+Y has weight at least 56−32 by the same scalar floor. Thus at least (32+56−j)/2 of the Y ones are off B there. The two slices cost at least 192−6(j−56), impossible.

Apply this first to ED. If the polar agrees with H, the third M projection has form ED+G for affine G. If any nonlinear projection has weight 128, G has slope outside the span of E,D. Then E(ED+G) gives the prohibited product. This excludes four lists.

In the remaining list the nonlinear projections have weights 192,64,64,64. The map M depends only on E,D and vanishes on their common zero flat. The four sections given by E,D have 28,36,36,36 active points and each T restriction has rank six. On every nonzero section choose any internal direction whose scalar projection equals one there. For every pair of internal positions separated by this direction, the derivative of π has odd weight on that active section by the same quartic argument as above on six bits. Thus each nonzero section has at least four π ones, costing seven each. The basic cost is 3136 and the inactive zero section requires an odd number of A errors, so only a singleton is possible.

On the 28 active points of the zero section the signed indicator with signs from A has absolute Walsh values 2 and 14 in multiplicities 56 and 8 by [the singleton calculation](plane1088.md). Each repeats four times on the full space. The zero-frequency estimate can therefore replace 4·28 by

    Σ (|W|/2−4)₊ = 32·3 = 96

using the actual transform W, by [the frequency argument](const960.md). This adds sixteen. Now 3136+28+3·4·7+16=3264 requires equality throughout. In particular the internal mean of X has Fourier coefficients zero except where |W|=14, and there they are one half with the sign of W. By inversion this mean vanishes outside E=D=0, since the transform repeats along the two normal frequencies up to the character of that flat.

But on a nonzero section let N(v) count its active π ones at internal position v. There are exactly four in total, and N(v)+N(w)=1 whenever M·v differs from M·w, by the odd derivative condition. All four are therefore on a single side of M·v. Equality in the cost forces (−1)^F X=10 at those points and 18 elsewhere on the active section. This gives nonzero internal mean wherever any such point occurs, a contradiction.

## Polar dimension two

The sole list has basic cost 3068. Its affine projection E has n=72, U=224. By the two estimates above 48 is spent on linear parity and at least four inactive A errors occur on E=0. Six would exceed the margin and their count is even. Thus wt(A₀)=4 in the coordinates already used on E=0.

All 64 active points on E=0 have one common nonzero label, by the list. Indeed T itself is a projection, and the two projections of weight 64 sum to E, so both vanish on E=0. The basic estimate used mean absolute transform 8 on that group. In fact it is at most 7. To see this, A₀ has decomposable quartic top by equality in the Reed–Muller minimum. Write Q for the polar of q and R₂ for the polar of R. The alternating dual of the top, up to symplectic interchange, is

    R₂+(1+tr R₂)Q,

by complementary monomials as in [the balanced calculation](constbal8.md). It has rank two and trace one. Consequently the two polars R₂,R₂+Q have ranks two and four, since a trace-one decomposable form removes a symplectic pair from Q. Transforming the graph z=1+q gives the average of the absolute transform means for signs of A₀+R and A₀+R+q on six bits. Removing A₀ gives means 2 and 4 in some order. Restoring its four sign changes increases each by at most 4 by Parseval. The claimed bound follows. This saves 128, more than enough.

## Polar dimension three

Every list has a projection equal to T. In the first three, three further masks summing to zero have rank two. Their polar forms have a common linear factor since the sum of two decomposables is decomposable only if the factor planes intersect. Raise the j floors 82,82,84 by two. Indeed unless all seven L projections have minimum weight this follows from the scalar weight gaps divided by eight. Otherwise the three rank-two labels have weight 64 each and their supports meet in pairs in 32 points. Thus their shared equation has the same affine setting and all three vanish on the opposite hyperplane. On that hyperplane the fourth independent choice, the L projection corresponding to T, has rank six. Multiplying its complement by B gives a nonzero degree-six top, so at least two B errors occur with L=0. This eliminates the third list.

In the second list the two M projections of type 13.28.36 have disjoint supports since their sum weighs 128. They are supported on opposite settings of the common factor. On each setting, avoiding the one remaining support gives a six-flat of rank six for T by type 13. Each requires at least one inactive A error, exceeding the remaining allowance.

For the first list, the projections 13.28.36 and 14.24.40 are likewise disjoint. Avoiding both gives two six-flats on opposite sides of the common factor, of ranks six and four for T respectively, with 28 and 32 active points. These 60 points share one nonzero label. The signed transform on this group has all magnitudes 2 modulo four. Indeed the sign parity on each flat is given by the volume coefficient of TA there, one and zero respectively, unchanged by modulation. Thus the mean absolute transform is at most (60+6·10)/16=7.5. The full bound becomes

    28(84+26+a) + 18·60 − 128·7.5 ≤ 3264,

where a counts inactive A errors at M=0. Therefore a≤2. The rank-six section has a singleton since its count is odd. As in [the plane comparison](plane1088.md), averaging over the frequency of the common factor gives the mean of max(b,c), where b has the singleton spectrum 2,14 with probabilities 7/8,1/8 and c has mean square 32 with values divisible by four. The inequalities max(2,c)≤8/3+c²/12 and max(14,c)≤14+c²/12 give a bound 6.75 in place of 7.5. This exceeds the ceiling even with a=0.

### The fourth list

The basic cost is 3192. Take P of type 14.24.40 and H of type 22.44.52 such that H+P has type 22.44.84. Split the index into four-bit variables y,z according to the complementary polar images of H,T+H. Write H=h(y), T=t(y)+b(z). Here H has minimum weight 96, so it depends only on y. Since H+P and T+H+P have rank four, each projection of the factor plane of P onto a block has dimension at most one. Indeed two independent projections onto the opposite block would raise the rank to six by taking the projected factors with their original lifts as two new coordinates. Thus P=c(y)d(z) for nonconstant affine c,d, using wt(P)=64.

The paired coefficient for P,H has at least four active occurrences per slice. Multiplying it by T gives the nonzero degree-six top c⁽¹⁾∧d⁽¹⁾∧t⁽²⁾∧b⁽²⁾ since both block polars are nonsingular. This adds at least 48, leaving less than one inactive A error. In particular A=0 on the inactive set P=H=0.

On c=d=1 the 40 active points imply the two restricted quadratics have opposite biases, so their weights on the eight-point halves are two and six. Transfer a constant so t has weight two and b weight six there. On P=1, H has 16 ones by the full counts, just four of them active. Thus h has two ones on c=1 and they must be exactly the t ones, since each y contributes two active points when t=1 and six otherwise. Therefore h+t vanishes on c=1 and equals 1+c, as T+H weighs 128 and h+t is affine. On the opposite halves t and b each have weight four by nonsingularity.

Consider the 48 active points with H=P=0. On c=0 these are four y with h=0 times the six zeros of b. The four y are affinely independent in their three-flat since the balanced rank-two restriction is the graph of a paired product. On c=1 there are six y with h=0, each with four z satisfying d=0,b=1.

For the four rows on c=0, the signs on the six zeros of b agree up to global signs. Indeed A vanishes on the ten complementary positions, and any two rows differ by a quadratic or lower function of z since the quartic top splits into the two volumes and the product of block polars. A quadratic vanishing on the ten-set is zero or 1+b, by the [row argument](plane_end.md). Each row has odd sign parity by the z volume coefficient, so its absolute transform is four at six frequencies and zero elsewhere. This follows from the xor zero of the six-set, the congruence modulo four and Parseval.

Write a and g for the transform magnitudes on the c=0 and c=1 halves, over seven variables. The desired mean is the mean of max(a,g). For six of the sixteen z frequencies, a is four times the absolute sum of four independent fair signs in distribution, since the four y are affinely independent and simultaneous negation does not affect the magnitude. Otherwise a is zero. Thus E a=9/4 and Pr(a>0)=15/64. Also E g²=24. Since

    max(a,g) ≤ 3 + (a−3)₊ + g²/12,

the mean is at most 3+9/4−45/64+2=419/64. The group now costs at least 18·48−128·419/64=26. Including the paired cost gives 3192+48+26=3266, a contradiction.
