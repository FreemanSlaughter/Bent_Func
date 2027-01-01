# Rank eight, weight 960, constant matrices

Use [the normalization](allranks.md). The index x has eight coordinates, T=q is a sum of four pairs, and w has three coordinates. Write C for the divided square of q, as an exterior four-form. Assume the cubic on w vanishes and both polar matrices on w are constant. Thus J and F have linear labels L,M respectively and constants B,A, all on x, with B,A having top C. The labels have degree at most two and corresponding labels differ by affine functions. Each nonzero matrix has rank two, hence can be represented by a paired product after changing coordinates and adjusting affine terms in the labels. We exclude a positive rank in either matrix. When both vanish we exclude zero or one independent quadratic part among the labels.

## Charges and projections

Use j=wt(J)/8, h=wt((1+T)F)/8 and call T=1 active. The ceiling on j+h and added charges is

    (68·120+15·256−32)/112 = 2992/28.

This is [the unshifted Parseval inequality](allranks.md) retaining the origin and using ρ=E[(−1)^T Z]≤8. The budget permits charging (324−X²)/896 on each active point and any unspent part of (16−2ρ)·256/112. As in [the six-rank proof](index6.md), on active points write g=(−1)^F and P=(X−2g)/8 mod 2. Use 324−X²≥192P+4(18−gX). Charge 192/896 for the next parity bit R=(Z−(−1)^T)/8 mod 2 where J=0, and the same for X/8 mod 2 at inactive F=0. The latter never charges at the origin.

At a fixed internal frequency, suppose m active x have internal sign magnitude b. The frequency charge on these cells is at least

    (18bm−128√m)₊/28,       or (18bm−4m)₊/28 at frequency zero.

These may be added on disjoint groups with a single aggregate improvement at zero. Indeed per cell the mean of 18−gX is at least 18b minus the internal coefficient magnitude of X by the triangle inequality. Adding the magnitudes by signed summation over x costs half the absolute sum of the unnormalized index transform of these signed cell indicators, since the normalized coefficients of X are at most 1/2. This is at most 8√(um) with u occupied index frequencies, u≤256. At zero internal frequency each occupied position uses up 1/16 from the bound 2ρ≤16 by disjointness. Maximize 8√(um)−4u to get 4m. When b=1 and using the actual signs of g, we can use the actual absolute transform sum, since the term 18−gX gives the signed correlation directly.

For a scalar quadratic label H write (i,k,u,v) for the half-ranks of H and H+T and its counts on inactive and active indices. We have i+k≥4 and

    u+v=128+c·128/2^i,     u−v=8+d·128/2^k,        c,d in {0,±1}.

At i+k=4 the two polar images split the space and if both biases are nonzero their product is positive by the bias of T. These are the scalar profiles in [the integer check](check_const960.py). In particular a quadratic or lower with zero active count is 0 or 1+T. Otherwise it has at least 24 active ones. Vanishing on the inactive set gives 0 or T.

For later use, take two w coordinates s,t with all other coordinates fixed. If F has no quadratic term st, the coefficient of st in P on active indices is

    U(x)+M_s M_t,

with M_s,M_t evaluated on the chosen slice, and U of degree at most two. Indeed U comes from the st coefficient of X divided by eight, possible here by X≡2T+4F mod 8. The sign lift supplies the product. On inactive cells where F vanishes identically the same formula gives the coefficient of X/8. If J also has no st term, the corresponding coefficient from Z/8 is Y with U+Y affine, since X+Z has order-four coefficients divisible by sixteen. On cells where J vanishes this gives the coefficient of R. Each nonzero coefficient forces at least one parity point on the four-element slice, costing 3/14. These statements hold separately for both settings of the third w coordinate.

## Cost of J when its matrix is zero

The [eight-bit quartic bound](../spectral/rank2.md) gives j≥46. For a nonzero M component of half-ranks i,k we also use the following floors.

| i | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| j | 46 | 56 | 54 | 60 | 66 |
| improvement | | | 58 if k=2 | | 70 if k=0 |

Here are details. For a corresponding scalar H of L of positive rank the nonzero cells already contribute wt(H)/2. In the case of a single nonzero scalar label, also count B on H=0. At i=1 and minimum weight 64, the support of H is a six-flat. Each of the three hyperplanes avoiding it has at least sixteen ones of B by the [six-bit bound](radical6.md), applied twice since q restricts to rank six. Halving the sum gives at least 24 outside. The other weights of H give at least 64 by themselves.

For i≥2 the degree-six term of (1+H)B is C∧H⁽²⁾. Its dual alternating form in the paired basis, interchanging the members of each pair, is H⁽²⁾+c q, where c is the sum of the four coefficients on the original pairs. This follows by taking complementary monomials. It is nonzero and has rank at least four for i=2 or 4, at least two for i=3. For i=4, rank two in the c=1 case would give a decomposable difference from q with coefficient sum one. Its two factors then pair to one under the symplectic form on covectors, and subtracting the decomposable term from q drops the rank to six. When k=0 the dual rank is eight. The coordinate Gram argument of [zero.md](../spectral/zero.md) now adds at least the dual rank plus two. Finally at i=k=2 the complementary polar images split q. When H has minimum weight, at each of ten four-bit zeros of H the remaining four bits retain a nonzero quartic of B. This gives the improved bound. Other weights give at least 64.

If two independent scalar functions occur in L, the three weights of those functions and their sum, divided in total by four, already give a lower bound for j. A nonzero affine component gives at least (128+64+64)/4=64, and a rank-four component gives at least 56. With three rank-two components the only difficult case is three minimum supports. Two then meet in a five-flat, their union lies in a hyperplane and the opposite hyperplane adds sixteen if they are the only independent components. With three independent functions, summing seven weights gives j≥56, improving to 60 if any rank is four. A rank-six component in a pair gives at least (112+64+96)/4=68 and a rank-eight one gives at least (120+64+112)/4=74. These arguments give all floors except potentially 58 for i=k=2 with just two functions, ranks 2,2,4. For both minimum rank-two supports take a six-flat missing both by setting one factor in each to its zero value. The rank-four sum forces the four forms independent. The six-flat retains rank at least four for q, hence supplies at least four ones of B, as required. A nonminimum weight already suffices.

## F with a pair

Normalize F's product as w₁w₂ and take H=M₃. Thus h plus frequency charges is at least

    (136+u)/4 + 5(120−v)/28.

This uses the minimum 1/4 at H=0, 1/2 at H=1, and active mean magnitude 1/2 at H=0. When the J matrix vanishes the [check](check_const960.py) leaves only H=0, H affine with u=v=64, or H=T. With a paired J, j≥64 and it leaves only H=T.

First let H=0 or affine. The floors above force L=0 and M affine. Complete the pair in F by an affine shift of w and absorb the change into A, retaining its quartic top. The active cubic coefficient of P is an affine function plus H. This compares X/8 in order three with the paired term times H. On zero cells of J, R has affine cubic coefficient with linear part equal to that from X/8. When H is nonconstant either at least 56 active cells pay 3/14 or at least 128−j zero cells of J do. Either exceeds the allowance. With H=0, at least ten inactive indices have A=1 by [the general bound](allranks.md), each costing another 1/2. The coefficient of w₁w₂ in P at each fixed w₃ is A plus a quadratic or lower, by expanding the sign of A+w₁w₂. Its active weight is also at least ten, since the product by T has top the sum of the four triple pairs. Thus 46+34+5+5·120/28+30/7 exceeds the ceiling.

If H=T and J has zero matrix, the cubic comparison suffices again. A nonzero active cubic would cost at least 56·3/14 above 70+34. Otherwise the affine part from X/8 is identically one. Hence the corresponding cubic from Z/8 is constant, but it need not have the same constant value. We can instead use the coefficient of w₁w₂ in P. The two other labels of M can be made affine by a linear shear of w₃ by w₁,w₂, since the floors force just a single independent component of L. Complete the pair. The w₁w₂ coefficient of P on fixing w₃=0,1 is A+w₃T plus a quadratic or lower as above. Both restrictions pay at least ten active occurrences. This gives 70+34+30/7 above the ceiling.

## A paired J

Write J=w₁w₂+L·w+B in adapted coordinates. If L₃≠0 then j≥64+wt(L₃)/4≥80. Otherwise

    j=64+wt(D)/2,     D=B+L₁L₂.

The top of D is C+P₁∧P₂ for Pᵢ the polar parts of Lᵢ. It is nonzero. Multiplication by C on two-forms is injective by the same complementary-monomial formula above, whereas a nonzero P₁∧P₂ annihilates its two factors. Thus j≥72. If j<76 the quartic is decomposable by the Reed–Muller minimum and weight gap (see [the discussion of the gap](../spectral/zero.md)). In that event the three half-rank pairs (i,k) of P₁,P₂,P₁+P₂ are either

    (2,2),(3,1),(3,1)    or    (2,2),(4,2),(4,2).

The [short exterior computation](check_const960.py) proves this claim. A decomposable correction can be put into the form of one monomial on coordinates with masks 85,23,15, according to rank 0,2,4 on their covector span, by symplectic basis extension. For each such monomial V the script finds the kernel of multiplication by C+V on the 28 pairs by binary elimination and tests every two elements of that kernel for product C+V.

For paired F we already have H=T. This excludes L₃≠0 and forces q into the span of P₁,P₂. Consequently j≥76 by the list, impossible since h≥34.

Assume now the F matrix vanishes. Let d be the dimension of the span of the values of M. At d=0 the 120 active zero labels cost 60. At d=1 the lower estimate

    max(10,u/2)+(120−v)/2+(18v−128√v)₊/28

together with j≥72 fails for every scalar profile by the check.

### Three independent components of M

If L₃=0 then M₃ is nonzero affine. The constant one is immediately impossible. On its zero hyperplane any other M component having at least six inactive ones would force failure since there are at least 64 inactive indices outside the hyperplane and h would reach 35. The restriction of T has rank six. A quadratic with fewer than six inactive ones on such a hyperplane is zero or T. Indeed its product by 1+T has weight zero or at least eight by degree. Vanishing on the inactive set implies zero or T by the six-bit quadratic test on a rank-six section, applied also on its parallel mate. Distinct choices on the two sections would give degree three. Thus the restrictions of P₁,P₂ are proportional on the direction hyperplane, so D has at least sixteen ones on each parallel half. Then j≥80, impossible.

For L₃≠0, j≥80. Since h≤26, the weight of L₃ must be 64. If T is a component of M, choose the J pair so that P₁=q, by a change of basis and adding a multiple of L₃ to the paired labels by a shear of w₃. On every hyperplane the top C+q∧P₂ remains nonzero since multiplying by q gives the divided cube of q and the restriction of q has rank six. Thus the three hyperplanes avoiding the support of L₃ give at least 3·8/2=12 additional ones of D where L₃=0, so j≥86. On taking T as the first M component, collect scalar data on the other two and their sum. The inactive bound is the sum of the three u values divided by four. On the active side the first coordinate is fixed and the four label counts are 120−s and the three values s−v, with s half the sum of the three v. The nonzero-frequency charges and the inactive bound with j≥86 exceed the ceiling by the check.

Otherwise all seven scalar combinations have u≥28. Write a,b for their respective sums of u and v. We require b≤480 and

    80+a/8+(120−b/4)/2 ≤ 2992/28.

Adding the seven scalar profiles leaves only (208,480). The margin is below one. Hence D vanishes off the support of L₃ or it would already cost at least 8/2 by a hyperplane avoiding that support. A rank-two component of the polar space besides that of L₃ is then impossible. In fact on such a hyperplane the product P₁∧P₂ must equal the restricted C, which has no linear factor. This product on the hyperplane is unchanged if a paired label is modified by L₃. A rank-two component independent of L₃ could thus be taken as one of the paired forms, impossible. The other six scalar combinations therefore have v≥84 except for (u,v)=(36,60), which can occur at most once by the total 208 and the floor 28. Even 5·84+60 exceeds 480 on including the seventh component, a contradiction.

### Two independent components of M

Take the three profiles of two independent components and their sum. The check imposes triangle inequalities on their counts and the first half-ranks, and also the rank triangle obtained by adding T to two of the three forms. The sums of counts are at most 272 and 240 respectively. Use the same inactive bound as for three components with T, and active counts 120−s at zero frequency and s−v at the other three frequencies. Apply j≥72, with j≥76 unless the pair types are in the exterior list. Only the following rows survive, in (i,k,u,v) notation.

| First | Second | Third |
|---|---|---|
| (2,2,36,60) | (2,2,36,60) | (4,0,0,120) |
| (2,2,36,60) | (3,1,28,84) | (3,1,28,84) or (3,1,36,92) |
| (1,3,28,36) | (3,1,28,84) | (4,0,0,120) |
| (1,3,60,68) | (3,1,28,84) | (4,1,32,88) |
| (1,4,32,32) | (4,0,0,120) | (4,1,32,88) |
| (2,3,44,52) | (3,2,44,68) | (4,0,0,120) |
| (2,3,60,68) | (3,1,28,84) | (4,1,32,88) |

The check gives j<84, and j<81,77,78,79,77 respectively for the last five rows. A nonzero L₃ would have to be of rank two and weight 64, since a larger weight costs at least 96/4 over 64. Its polar can then be added to the other two to make their polar parts dependent, since the polar span has dimension two. Thus D retains top C, contributing at least 24/2 outside the support of L₃ by the three avoiding hyperplanes. This excludes L₃≠0. We can take any two independent M components as paired coordinates in J. Indeed M₃ must vanish because there is no nonzero affine component of M. The two polar forms P₁,P₂ may be replaced by any basis of their span without changing the top of D.

We will use two Fourier bounds on rectangles in four plus four dimensions. Write p for a sum of two pairs in four variables. On the Cartesian product of the six-point support of p and either its ten-point complement or the nine-point product of two three-point sets in two bits, take signs with exponent a function on each factor plus an arbitrary bilinear term. Their unnormalized transform has absolute sum at most 1680 for the 6 by 10 rectangle and 1584 for 6 by 9. See [the finite check](check_rect8.cpp). The six points span their four-space and have xor zero. Thus, modulo affine corrections, just two choices of signs remain there, the constant and one sign change. The second factor admits 32 or 16 choices modulo affine additions, obtained by taking the least mask in each coset. All 65536 bilinear forms are tested by Walsh transformation on each factor. Affine additions merely shift frequencies.

**First row.** The first two components M₁,M₂ sum to T, with images of their polars splitting q, and each has weight 96. Thus each component is a four-bit hyperbolic quadratic in its own coordinates after translation. The active groups are two rectangles of size 6 by 10. In those coordinates the top of D is the sum of the two four-bit volume monomials. We have wt(D)≤36 from the bound before using the rectangles. In fact D must be a sum of two separate point indicators.

To prove this, view D as a 16 by 16 matrix. Every row and column has odd weight. In a row of weight one the location of its singleton is determined by the four pure cubic coefficients there, independent of the row index. Similarly in columns. At least six singleton rows and six singleton columns exist. Translate the singleton positions to zero on each side. If the quadratic coefficients in a row vary, at most eight rows have all these coefficients at their required singleton values, since each varies affinely. At least eight rows therefore have weight at least three. Each row with the required quadratic coefficients is the singleton plus an affine function, hence has weight one or at least seven. Since 16+8·2+6>36, all such rows must be singletons, and their index set is an affine hyperplane. If the quadratic coefficients do not vary, at most three rows are not singletons. The same holds for columns. Add the two separate indicators at zero to D. Every singleton row away from row zero now vanishes, and likewise in columns. Row zero cannot be a singleton, since it has at least six ones supplied by singleton columns. The analogous assertion holds for column zero. Thus the difference, of degree at most three, has support on at most eight rows and eight columns. If either dimension is at most three the difference vanishes by minimum distance. Otherwise the supporting rectangle lies in two affine hyperplanes and a nonzero difference there is affine inside the rectangle. Such a difference has weight 32 or 64. In the first case it meets the two punctured axes in at most eleven positions, because one coordinate block must have a nonzero slope. In the second case at most fourteen. Its addition to the weight-30 sum of indicators would exceed 36. This proves the claim.

On each active group the first two L components are affine since their corresponding M components are fixed. Hence A=D+L₁L₂+(A+B) restricts to an exponent of the type tested, because A+B has degree at most two. The total lower bound is now at least

    72+18+2(18·60−1680/2)/28 > 2992/28.

**Second row.** Use as paired variables the two components with k=1, writing these components as T+K₁ and T+K₂. Each K has weight 64, and their sum K₁+K₂ has half-rank two, as does its sum with T. The three polar images of K₁,K₂,T+K₁+K₂ thus split the space as 2+2+4. Moreover the last polynomial has weight 96 (from the first entry of the row), so all three are hyperbolic quadratics on their respective bits. The simultaneous active zero group is exactly K₁=K₂=1 with the four-bit quadratic equal to one. Its size is six, excluding (3,1,36,92) which would give only two.

The top of D is now the volume monomial on the four-bit block. Here j<80 by the check's frequency estimate, so wt(D)<32. Each of the sixteen sections in those four bits has odd weight. At least nine have weight one, with the same singleton position since the pure cubic coefficients coincide. Adding that singleton indicator in the four-bit block leaves a cubic or lower word of weight less than 32, hence zero. On the active group K₁=K₂=0 of size 54 the sign exponent A is therefore of the rectangle type again. In addition the coefficient of the paired product in P on the active set is K₁K₂ plus a quadratic or lower, after substituting T=1 into the paired labels. Its product with T has degree-six term q∧K₁⁽²⁾∧K₂⁽²⁾, dual to a rank-four form, so at least six ones by the Gram argument. This applies for either fixed setting of w₃. Thus the lower bound becomes

    72+23+6/2+(18·54−1584/2)/28+6·3/7 = 107 > 2992/28.

This finishes the paired matrices.

**Rows three through five.** Since one component has rank two we may take its form p as P₁. On each half obtained by fixing a linear factor of p, the top of D restricts to C for three pairs, hence gives at least sixteen by the two parallel rank-six sections. This yields j≥80, sufficient for rows four and five.

In row three the first two components sum to T and are hyperbolic quadratics on complementary two- and six-dimensional blocks, by the same rank splitting as in row one. The 84-point active group is the product of the three zeros of a pair with the 28 ones of the six-bit quadratic. The unnormalized Walsh sums of its signed indicator with sign (−1)^A have absolute sum strictly below 2304. Indeed fixing any of the three pair values, the restricted signed indicator on the 28 points has all Walsh coefficients 2 modulo 4. This is because the product of the six-bit quadratic and the sign exponent plus any linear function (that is, the quadratic times the corrected exponent) has odd weight, by its degree-six coefficient. Thus the full Walsh sums are also 2 modulo four. For their magnitudes d we have d²≥16d−60, with equality only at 6 and 10. The mean square is 84, proving a mean at most nine. For equality, at any fixed six-bit frequency let the three restricted magnitudes be a,b,c. The four full magnitudes at that frequency are the absolute values of all their signed sums up to global sign, since the three pair positions are affinely independent. Each of a,b,c is 2 modulo four. Their sum could only be 6 or 10, yielding the triples (2,2,2) or (2,2,6) up to order, both with a signed sum of magnitude two. Thus the bound is strict. Consequently the total is strictly above

    80+14+(18·84−2304/2)/28 = 2992/28.

**Row six.** Use the component with polar q and the one of type (2,3) as the paired coordinates. Then D has weight at least 36 by [the twisted bound](twisted8.md), giving j≥82, impossible.

**Row seven.** The final two forms are q+p and q+r for decomposable two-forms p,r. Their sum has rank four, so their factor planes are independent. The p plane is symplectic since q+p has rank six. Thus q∧p∧r is nonzero. Otherwise the four factors of p,r would span a Lagrangian subspace, since q would vanish modulo their span. In the paired coefficient of P for those last two coordinates, multiplication by T gives exactly q∧p∧r in degree six. Thus there are at least four active charges on each setting of the remaining coordinate. This adds 12/7 beyond j≥76 and the checked costs, contradicting j<77 after those costs.

## Both matrices zero and at most one independent polar

In this section r denotes the dimension of the space of polar parts of the components of M or equivalently L. At r=0 the active charge at zero and h together give at least 60. Indeed if the zero label set of the affine M is a flat then its signed T sum is at most 16 by Fourier expansion. The same holds if empty. Thus j≤46+6/7, so L is zero, since a nonzero affine label would force j≥64. The zero M and the case of one independent label are excluded by the same one-component check as above with the floors for zero J matrix. In higher dimensions, M has no constant one projection because 68+46 is too large. Choose two independent affine components. In the paired coefficient calculation use the pair so obtained. The active coefficient U+M₁M₂ must be zero on the active set, since 24 occurrences at 3/14 exceed the margin. Thus U+M₁M₂ equals 0 or 1+T. The corresponding Y then has positive rank and is nonzero at least 64 times, of which at least 64−j occur off J. This too exceeds the margin.

Suppose r=1 and the values of M span just one dimension, with scalar H. The check uses the same lower bound as for one component in the paired-J argument, with the J floors for zero matrix. It leaves only (i,k,u,v)=(3,1,28,84). Take w₁ dual to H. At fixed w₂,w₃ write the w₁ coefficient of X as 4H+8D' modulo sixteen. Then D' is quartic or lower with top the divided square of H⁽²⁾ by the integer lift of the quadratic. Therefore (1+H)D' has top the divided cube of H⁽²⁾, nonzero by rank six, and weighs at least four. Where H=0 the F cell is constant. On active cells this derivative charges at least one P value for each such D' occurrence. On inactive cells it charges at least one X/8 parity value if F=0. If F=1 there, its full weight pays instead, as h was bounded below by only 28/2 on H≠0. Add the four occurrences at each of the four settings of w₂,w₃. The lower bound is

    60+14+36/2+(18·84−128√84)/28+16·3/14 > 2992/28.

It remains to treat r=1 with g=1 or 2 additional independent affine components. Again there is no nonzero constant projection. Denote the nonlinear label by H, and let D₀ be the common zero flat of the g affine ones. Put K=T+H. The combined h and active zero charge is at least

    68−(a+b)/4,

where a,b are the signed sums of T,K respectively on D₀. This is exact for the basic lower counts since the zero label occurs there when H=0. We have a≤16, b≤min(256/2^k,256/2^g) by Fourier expansion. For g=1 we have a=0 or 16, and if b is less than its upper bound it is at most half that bound, by the possible restricted polar ranks. Using these bounds, the [check](check_const960.py) leaves the following cases.

* i=k=2, with margin at most 6/7 above j≥58 and the displayed count. For any affine component E with nonzero slope the active paired coefficient U+EH has at least eight occurrences. Indeed after multiplication by T its degree-five top is q∧H⁽²⁾∧E⁽¹⁾, nonzero since H and H+T split the eight variables into complementary rank-four forms. Wedging either rank-four form with a nonzero linear form in its own space is injective. Even one setting of the third w bit gives too much.
* g=1, i=4, k=0, b=128. Here H=T up to adding the affine component E, since K vanishes on E=0. Two active peaks of sizes 56 and 64 give at least (18·120−128(√56+√64))/28, above j≥70 and h≥32. Their sum is too large.
* g=1, i=3 or 4, k=1, b=128. Thus K=Eℓ with ℓ affine. The E=0 half has t=56 or 64 active indices. They all have label (1,0), writing the labels as H,E. On E=0 and T=0 the label vanishes. There are at least two indices there with A=1, since (1+T)A on the entire half has the nonzero degree-six top of the divided cube of the rank-six restriction. Consequently the lower estimate for F is at least

      (8+t)/2 + 2 + (18t−128√t)/28.

  The first term counts the inactive half-cell contributions from E=1. In the following comparisons the added two on E=0 can be dropped if counting inactive parity there instead. If L has a nonzero affine component, then j≥(128+2·112)/4=88, impossible, so only its first component is nonzero. Call it L as a scalar and put l=wt(L).

For the last case use the paired coefficient for H,E at either fixed value of the third bit. On active indices it equals V=U+E+K. On the E=0 inactive cells the same V is the coefficient of X/8 whenever F=0. For the coefficient Y of Z/8 recall that U and Y differ by an affine form. Let y be the half-rank of Y and let S count its ones outside L. The extra J charge beyond l/2 and the B errors is at least 3/14 times S minus the number of B errors on L=0, with this difference taken before multiplication by 3/14, for each setting separately. These errors are full units, so increasing their number can only strengthen the total. We have

    S ≥ (wt(Y)+wt(Y+L)−l)/2

with equality. The polar of U, and thus y, is common to both settings.

For clarity, here are the remaining bounds, allowing the affine parts of V,Y to differ between settings.

* If V=1+T on the indices for even one setting, the inactive E=0 cells alone cost at least 64·3/14 beyond the half-cell contributions (including A errors instead of parity where needed). Also Y has the same polar as L, so on the other setting V equals 1+T or has at least 56 active ones. This suffices.
* If V vanishes identically then Y has the polar of K. Hence S≥(64+120−l)/2 on both settings. In this event the two J charges alone, beyond l/2 and the B errors, are at least (3/7)((184−l)/2−b'), with b' the number of such errors. With i=3 use l≥112 and b'≥4. With i=4 use l≥120 and b'≥6. Adding the F bound above exceeds the ceiling. The same applies if V vanishes for just one setting.
* Otherwise both settings have at least 24 active V ones, giving at least 72/7 extra. This already suffices for i=4. In rank six, if y=0 the polar of V is that of K, supported on a complementary pair to L's polar since i+k=4. Each V then has at least 28 active ones, by restriction to a six-flat when V has minimum support 64 and by the scalar profiles otherwise. The charge is at least 12. If y>0 and the polar of Y equals that of L, then V has the polar of T, giving at least 56 active ones per setting. In all other cases wt(Y)+wt(Y+L)≥160 by rank subadditivity and the quadratic weights. Thus we have the J bound of the preceding bullet with 160 instead of 184, in addition to 72/7 on the active side. These bounds all exceed 2992/28, even taking the smaller F estimate at t=56.

This proves the exclusion for r≤1.
