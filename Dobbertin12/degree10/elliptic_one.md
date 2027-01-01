# Elliptic quadratic parity with one larger phase

Use the setting of [the elliptic argument](elliptic.md). Suppose Q=Y mod 2 is a+b+ab, so there are three odd ten-variable phases. Assume all three are quadratic or lower. Write their polar half-ranks as j,b,c with j≥3 and b,c≤2. Let T=X/2 modulo two on the even slice X. Then the only remaining possibility is

    (j,b,c) = (4,2,2),      wt T = 0,      D indecomposable or D = Γ(B) or Γ(C),     D ≠ 0.

Together with the earlier argument, this in particular excludes any quadratic-phase triple in which the second largest phase rank is below four. The proof below imposes no hypotheses on how the twelve-variable function was constructed.

## Costs

Write A for the rank-2j polar and B,C for the smaller ones. Let S=A+B+C, the polar of T, and write t=wt T. As T vanishes at zero it is either zero, nonconstant affine, or a quadratic of half-rank s≥1, hence in the latter case

    t≥512−512/2^s,    s≥j−b−c.

Write H_A,H_B,H_C for the three odd corrections defined in [the earlier proof](elliptic.md), with weights h_A,h_B,h_C. Put K=(X−2T)/4 mod 2 and k=wt(K on T=0). With D the common fourth part used in that proof, the four words H_A,H_B,H_C,K have fourth parts D+Γ(A), D+Γ(B), D+Γ(C), D+Γ(S), where Γ denotes exterior divided square. For d as defined there,

    1 + 7t/16 + 3(k+h_A+h_B+h_C)/4 ≤ d ≤ 16(2^j+2^b+2^c)−48.     (1)

The origin cost one is already counted. When using an additional zero count on the even slice we count the origin only once.

At j=5 there is a better bound. Write z=hat(Y_A)/256 for the odd spectral slice Y_A and r=(−1)^q for its phase sign. By the physical four-sign description, z has magnitudes 0,1,2. Put R=Σ r Y_A/32, d_A=Σ (1−(Y_A−r)²/64). Since |hat(r)|=32, Parseval and the integer inequality 3|z|≤z²+2 give

    R≤Σ|z|/4 ≤ (2048+Σz²)/12,
    Σz²=Σ Y_A²/64=1008+R−d_A.

Hence 11R≤3056−d_A, and in (1) at j=5 we may use

    d + (3/44) h_A ≤ 3056/11 +16(2^b+2^c)−48.                   (2)

## Distances between the odd corrections

Use the [minimum weights for divided squares](../degree11/allranks.md) on ten bits, namely 64,128,184,232 at polar half-rank 2,3,4,5. We also use the following bounds for a quartic with fourth part Γ(A)+Γ(B).

| j | b≤1 | b=2 |
|---:|---:|---:|
|3|128|96|
|4|184|160|
|5|232|212|

The first column is immediate. In the second, restrict to the parallel cosets of a nonsingular 2j-space for A. The extra term is zero or a product of four independent forms, since Γ(B) is decomposable. The [Gram bound](../degree11/r10pairs.md) gives the stated numbers by the following short calculation. On these 2j variables use paired coordinates for A. A four-plane in the dual restricts the inverse symplectic form to rank 0,2 or 4. Choose a paired basis on the plane's nonsingular part and extend its radical vectors to pairs. Thus, numbering the coordinates from one, the possible nonzero extra terms are represented by the masks 1357,1235,1234 respectively, where each digit denotes one coordinate. Omit 1357 at j=3. The multiplication ranks for degrees 0 through j−2 are

| j | No extra term | 1357 | 1235 | 1234 |
|---:|---|---|---|---|
|3|1,6|—|1,6|1,4|
|4|1,8,28|1,8,28|1,8,28|1,8,22|
|5|1,10,45,120|1,10,45,120|1,10,45,120|1,10,45,100|

The [short verifier](check_elliptic_one.py) checks these ranks. Double all but the last entry, add, and multiply by the number of cosets.

For any pair of odd corrections of weights x,y and indicated distance bound L, we use

    x+y−xy/512 ≥ L.                                             (3)

Indeed the bound holds for the sum after translating either word arbitrarily since their fourth parts do not change. Average over translations. For two rank-four polars with different images the same argument gives L≥64. If the two images intersect in dimension at most two, use L≥96. To justify this, a sum of the two volume forms on distinct four-spaces with intersection of dimension ≤2 cannot be decomposable. Factor off their common coordinates. After this, contraction by any nonzero vector of the dual of the remaining direct sum gives two terms on disjoint blocks of degree at least one, so the sum has full support dimension. This also follows before factoring by separating components according to their degrees on the two blocks. Thus equality at the quartic minimum 64 is impossible and the [low-weight gap](../spectral/degree9.md) gives 96. If the four-spaces are disjoint, use L≥120 instead, by the Gram bound on the eight variables. Multiplication ranks are 1,8,12, giving 30 per section.

We shall often use the fact that a nonzero correction on ten bits weighs at least 64. At weight 64 it is the indicator of a six-flat. In particular its fourth part is decomposable. A correction of fourth part zero, if nonzero, weighs at least 128.

## One phase of rank six

First suppose b,c≤1. If b=c=0 then (1) allows 112 while t≥448. With just one rank-two small phase the allowance is 128 while t≥384. With two such phases it is 144 while t≥256 and h_A+h_B≥128. All are impossible.

Suppose b=2 and c≤1. The upper bound is 160 or 176. For t>0 the cost is at least 113+3·128/4, impossible. Hence S=0, c=1 and the two smaller polar images span the six-space of A directly. The upper bound is 176. At D=0 we have h_A+h_B≥192. If K or H_C is nonzero it costs 96 more. Otherwise the even and C zero indicators from [the earlier proof](elliptic.md) have common fifth part, forcing at least 64 additional units, since the even one contains zero. At D≠0 all four corrections cannot be nonzero, since 4·48>176. Thus H_A or H_B vanishes. If H_A=0 then k≥128 and h_C≥128, also impossible. If H_B=0 then D=Γ(B), k,h_C≥64 and h_A≥96. This spends at least 168 units. The special zero count argument below rules out the remaining eight.

Suppose b=c=2. The upper bound is 208. For t>0 the remaining margin after the T charge and origin is at most 95. If H_B and H_C are both nonzero they cost at least 96. If one vanishes then D is its fourth part Γ(B) or Γ(C). If the smaller polar images differ, the other small correction weighs at least 64 and h_A≥96, impossible. If they coincide, a nonzero small correction costs at least 96, so both vanish. The two Fourier supports must be distinct since equality costs 64 in addition to the 72 on A. Their zero indicators then have distinct fifth parts so cost at least 32, again too much.

Now t=0, whence S=0. The smaller polar images have intersection of dimension at most two since their sum supports A. For D=0 the three odd corrections cost at least 192 units and either K costs at least 96 or its zero indicator costs at least 32. If H_A=0 then k≥128, h_B,h_C≥96. If all four corrections are nonzero then each must weigh 64, since the next weight is at least 96 and the resulting cost would be 216. But Γ(A) cannot be the sum of two decomposable four-forms. On a nonsingular six-space its complementary two-form has rank six whereas each summand contributes rank at most two. Thus only H_B=0 or H_C=0 remains. Take H_B=0. Then k≥64, h_A,h_C≥96, leaving at most 16 units.

In both residual cases with S=T=0 and H_B=0, the weight k must equal 64 by the low-weight gap. The zero indicator P_B vanishes since any nonzero one weighs at least 32. Put u on the polar image of B and z on the six other coordinates. Then K indicates one u cell u₀, with u₀ nonzero by the origin condition. The common fifth part of the spectral slices divided by eight equals Γ(B)λ_B in these coordinates, as in [the earlier proof](elliptic.md). Take any linear hyperplane in u avoiding u₀. On its nine-dimensional lift the even zero indicator is 1+X/8 modulo two of degree at most four. Indeed the integer lift of K depends only on u, so the global corrected word 1+(X−4K)/8 has degree at most five and the fifth part vanishes on this hyperplane. The origin therefore forces at least 32 additional zeros away from K, impossible.

## One phase of rank eight

When b=c=0 we have t≥480, h_A+h_B≥184, and allowance 240. If one small rank is zero and the other is two we have t≥448 and allowance 256 with the same pair bound. If (b,c)=(2,0) or (1,1) we have t≥384 and allowance respectively 288 or 272, again using h_A plus an affine or rank-two correction of combined weight at least 184. These are impossible.

Suppose (b,c)=(2,1). Then the allowance is 304, and t≥256 with h_A+h_C≥184, so t=256 as the next possible positive weight is 384. The half-rank of S is one. Since A=S+B+C has rank eight, the three polar images of S,B,C span an eight-space directly. The remaining margin for all corrections after the T charge and origin is 191, so the sum of their counted weights is below 255.

If h_B and h_C are at least 64, then h_A cannot vanish, since this would force h_B≥160 and h_C≥184. Thus h_C is between 64 and 126. By (3) we have

    h_A+h_C ≥ h_C + (184−h_C)/(1−h_C/512) > 191

by direct multiplication. Thus one small correction vanishes. If H_B vanishes then h_C≥64 and h_A≥160. On each of the three inactive eight-flats of T the restriction of K has fourth part Γ(B), giving k≥48 since the polar images of S,B are independent. This is impossible. Hence H_C vanishes and D=0. We have h_A≥184, h_B≥64, leaving only seven units before the origin charge. The zero indicator of the C phase must vanish, so the common fifth part E vanishes. Also K vanishes on T=0 by the minimum distance on each eight-flat and the available allowance. On the inactive eight-flat containing the origin, the even zero indicator 1+X/8 therefore has degree at most four since E=0. Its weight is at least 16, impossible.

Finally take b=c=2. We show t≥384 is impossible. The allowance is 336, so the correction weight sum is at most 222. If both small corrections are nonzero, then H_A cannot vanish, since this would force h_B,h_C≥160. Hence h_B≤94. Now (3) gives

    h_A+h_B ≥ h_B + (160−h_B)/(1−h_B/512) ≥ 64 + 96·512/448

for 64≤h_B≤94, by direct multiplication. Adding h_C≥64 exceeds 222. Thus one small correction vanishes, say H_B. We have h_A≥160. If Γ(C)≠Γ(B) then h_C≥64, impossible, so the two rank-four images coincide. As before H_C must vanish, their Fourier supports must differ and their zero indicators cost at least 32. This yields t<448, so t=384 and S has rank four. Since A=S+(B+C), the polar images of S and B+C are disjoint four-spaces, the latter equal to the common image of B,C. The inactive set of T consists of ten six-flats. On each, the restriction of K has fourth part Γ(B) and hence weight at least four. The extra charge 30 then contradicts the budget 336 since 169+120+32+30=351.

## One phase of rank ten

For (b,c)=(0,0),(1,0),(2,0),(1,1),(2,1) the respective lower bounds on t are 496,480,448,448,384. Use h_A plus the correction on the smallest phase, with combined weight at least 232. Even the last case gives 169+174=343, exceeding the largest right hand side in (2) for these five cases.

For b=c=2 the right hand side of (2) is 3056/11+80. If H_A vanishes both h_B,h_C are at least 212, impossible since t≥256. If H_B vanishes then h_A≥212. At t≥448 this already costs too much since 197+3·212·10/44>3056/11+80. At t=384 the smaller polar images cannot coincide since rank S≥6 would follow. Thus h_C≥64, also too large. At t=256 the smaller images are disjoint by the rank-ten condition on S+B+C. Then h_C≥120, again impossible. The same argument treats H_C=0.

If h_B,h_C≥64 and t≥384, (1) and (2) require h_A+h_B+h_C<252. At h_B≥96 we already have h_A+h_C≥212. Otherwise h_B=64 and (3) gives h_A≥148·512/448, again impossible. Thus t=256. The three polar images of S,B,C span the ten-space directly. If k≥48 then the sum of the three odd correction weights is at most 278. At h_B≥96 we again have h_A+h_C≥212, and at h_B=64 we have h_A≥148·512/448. Both cases exceed 278. Hence k<48. The common fourth part of K on the three inactive eight-flats must vanish, since otherwise each such flat costs at least sixteen ones of K. Thus D restricts to zero there. The polar of A restricts to a nonsingular form on each such eight-flat, and likewise on the fourth parallel flat. It follows that h_A≥4·46=184. But then

    d + (3/44) h_A ≥ 113 + 3·(184+64+64)/4 + (3/44)·184 > 3056/11+80,

as required.

## The remaining nonzero T, ranks (8,4,4)

Suppose t=256. Write U,V,W for the polar images of S,B,C, of dimensions 2,4,4 respectively. As A=S+B+C has rank eight, their total span has dimension at least eight, so dim(V∩W)≤2. Since T has rank two and is unbalanced we may use the two coordinates of U to label four parallel eight-flats of direction R, where R annihilates U. Three of these flats are inactive (T=0). The defect inequality gives

    k+h_A+h_B+h_C ≤ 297.

We record three elementary observations.

1. If k<48 then D restricts to zero on R. Otherwise each inactive flat contributes at least 16. Once D restricts to zero, a nonzero cubic coefficient of a restriction of K on any inactive flat costs at least 32. These cubic coefficients are affine functions of the two labels. If k<32, they all vanish identically, since the three inactive labels span the affine plane. Hence D is divisible by the product of the two coordinates of U in the exterior algebra. In this case h_A≥128 by restricting H_A to the two parallel hyperplanes given by one of the U coordinates. There D vanishes and A has rank at least six. Moreover k=0 in this case since any remaining nonzero restriction has degree at most two and would cost at least 64.
2. For a quartic with fourth part Γ(A) plus at most two decomposable terms, the weight is at least 136. If the four-spaces of two nonzero added terms intersect in dimension at least two, the bound is at least 140. Indeed restrict to parallel nonsingular eight-flats for A. The multiplication ranks at degrees zero and one remain 1,8. Otherwise a hyperplane of the eight-space would have Γ of a rank-six polar equal to a sum of at most two decomposable terms, impossible by restriction to six nonsingular variables as above. At degree two the rank drops from 28 by at most 6 per decomposable term. For a volume form of a four-space the image is the span of degree-six products containing its four coordinates. Two such images intersect nontrivially if the four-spaces together span at most six coordinates. This dimension condition survives restriction if both terms remain nonzero. The resulting Gram bounds are 34 and 35 per eight-flat.
3. For a sum of two volume forms on four-spaces V,W meeting in dimension p≤2, its support space V+W and common factor space V∩W are intrinsic. Indeed the annihilator under contraction is exactly the annihilator of V+W, and the kernel of multiplication by linear forms is V∩W. Both statements follow in a basis adapted to the intersection by separating the monomials from the two blocks. A representation of the same sum by two other volumes must again have intersection dimension p, since intersection dimension three would give a single volume. For p≤1 the two four-spaces themselves are unique up to interchange. After removing the common factors and passing to the quotient, there are two disjoint blocks of size 4−p≥3. Among linear functionals on their sum the ones giving a decomposable or zero contraction form precisely the union of the two block annihilators. A functional nonzero on both blocks gives two disjoint nonzero terms of degree 3−p≥2 whose sum has twice the support dimension of a single volume of that degree. The two maximal subspaces of that union recover the blocks. Also, at p=1 the weight bound for a quartic with this fourth part is at least 112. Restrict to the seven essential coordinates and take the derivative in the common coordinate on each seven-flat, viewing the resulting cubic on the other six bits. Its top is the sum of two disjoint triple products. Its weight is at least 14 by the Gram bound with multiplication ranks 1,6, and the original weight on the seven-flat is at least that large. There are eight such flats.

First suppose H_B=0, the case H_C=0 being symmetric. Then D is the volume of V, h_A≥160 and h_C≥96, so k≤41. Thus U intersects V by observation 1. If the intersection has dimension one, K has a nonconstant vector of cubic coefficients on the four flats, giving k≥32. Since U+V has dimension five, W intersects V in dimension at most one. Hence h_C≥112 and the counted sum is at least 304, impossible. If U lies in V then V and W are disjoint, so h_C≥120 and k≤17. By observation 1, k=0. The remaining margin, including the origin, is at most 336−112−3·280/4=14. Thus the zero indicator P_B vanishes, forcing E to be the volume of V times the radical slope of the B phase in coordinates adapted to U inside V. It vanishes on R. On the inactive flat containing zero, the even zero indicator 1+X/8 has degree at most four and costs at least 16. This excludes both cases.

If H_A=0 then h_B,h_C≥160, impossible. Suppose then that all three corrections are nonzero. If h_A=64, its top is decomposable, so h_B,h_C≥136 by observation 2. This also exceeds the budget. If all three weights are at least 96 then k≤9, implying h_A≥128 by observation 1, again too much.

By symmetry we may now assume h_B=64. Thus D is the sum of the volumes of V and some four-space V′. We have h_A≥136 by observation 2, so h_C≤97. The weight of a quartic on ten variables is even, hence h_C is 96 or 64. At 96 we have k≤1, so D is divisible by both U factors. The cases D=0 or decomposable give h_A≥160, impossible. Otherwise V and V′ have intersection of dimension at most two. This intersection contains U by observation 3, so observation 2 gives h_A≥140, again impossible.

It remains that h_C=64. Now k≤33 and D restricts to zero on R. Let W′ be the four-space of the top of H_C. Writing vol for the volume form gives

    vol(V)+vol(W)=vol(V′)+vol(W′).

If V,W intersect in dimension two then U is disjoint from V+W and V′,W′ are contained in V+W by observation 3. Restriction to R is injective on this exterior algebra, so D=0, contradicting h_A+h_B+h_C≥184+64+64. For intersection dimension at most one, observation 3 implies D=0 or D=vol(V)+vol(W). Only the latter remains. The projected volumes of V,W on R must agree. They cannot both be nonzero, since this would put U+V+W in a space of dimension at most six. Thus each four-space meets U. Since the total span has dimension at least eight, it is exactly eight, each intersection with U has dimension one, and the two projected three-spaces are disjoint. If both intersection lines agree, choose a common coordinate x on that line and choose the first polar pair of S,B,C to contain x. The sum of those three pairs has rank at most two and only two other pairs remain, contradicting rank A=8. If the lines differ, the linear part has rank two since the projected triple products are independent. At least two inactive flats then have a nonzero cubic part of K, giving k≥64, impossible.

## Ranks (8,4,4) with T=0 and D=0

We exclude this case. Now A=B+C and the polar images V,W of B,C are disjoint. Use coordinates u,v,z of sizes 4,4,2 with u spanning V and v spanning W. We write ζᵢ for the slopes of the three phases on z, and denote their Fourier supports by Sᵢ. In particular S_A is the entire eight-flat at slope ζ_A.

The assumptions D=0 and T=0 give h_A≥184 and h_B,h_C≥64. If K is nonzero it has degree at most three and weight at most 446−312=134, so it indicates an affine seven-flat. Take a hyperplane disjoint from this flat through the origin. On that hyperplane 1+X/8 mod 2 has degree at most five and is one at the origin, costing at least 16 beyond 3·(312+128)/4=330. This is impossible. Hence K=0. The even zero indicator P₀=1+X/8 mod 2 has degree at most five, fifth part E, and weight at least 32.

Each H_B,H_C either has weight at least 128 or indicates a single cell u=u₀ or v=v₀ respectively. For example, H_B has fourth part the volume of V. A derivative not changing u has degree at most two, hence vanishes if h_B<128. This leaves a word on u of weight one. At least one of the two corrections must be such a cell, by 3·(184+128+128)/4+32>336.

### Costs for a correction on one cell

Write

    δᵢ(ξ)=2−sign(hat(rᵢ)(ξ)) hat(Yᵢ)(ξ)/256,     ξ∈Sᵢ.

The exact loss in the upper bound 336 is

    L = Σδ_A/2 + 2Σδ_B + 2Σδ_C,

where all sums run over the respective supports. Consider H_B supported on one cell u=u₀. Put

    P_B=1+(Y_B−r_B−4H_B)/8 mod 2,

and let b₀ count its ones outside this cell, which cost one each beyond the charge for H_B. Its degree is at most five, with fifth part E+vol(V)λ_B, where λ_B denotes the radical slope on (v,z). This follows by the same expansion as for H_B=0 since the cell indicator depends only on u.

When E is divisible by vol(V), including E=0, either b₀≥32 or b₀=0. Indeed off the cell there is a quartic representative for P_B after subtracting a product of the cell indicator and a linear form to clear the fifth part. Any point off the cell lies on a nine-flat defined by a linear equation on u avoiding u₀, on which a nonzero quartic costs at least 32. At b₀=0, P_B on the cell is affine in (v,z), with slope λ_B+μ when E=vol(V)μ. Here we take μ using only the (v,z) coordinates.

The signed sum of Y_B on this cell against r_B would equal 128 if all δ_B vanished, by inversion in the four u frequencies as hat(Y_B)=2 hat(r_B) on S_B would suffice. Each unit of δ_B changes it by at most 256/16=16. On the cell Y_B=r_B−4(−1)^P_B. Thus at b₀=0 the actual signed sum is 64 if E≠0 and 64±256 if E=0. We have proved

    b₀+2Σδ_B ≥ 8    if E≠0 is divisible by vol(V),
    b₀+2Σδ_B ≥ 24   if E=0.                                  (4)

For nonzero E let p be the dimension of the space of linear factors of E in V, namely those forms l in V with lE=0 in the exterior algebra. For each of the 16−2^p forms outside this space, the hyperplane in u with that normal avoiding u₀ has nonzero restriction of E and zero restriction of vol(V). Thus P_B weighs at least 16 there. Every off-cell point lies on eight of the hyperplanes avoiding u₀ when all nonzero normals are counted. So

    b₀ ≥ 32−2^(p+1).                                         (5)

The same arguments apply to C, with notation c₀ and q for the count and dimension. We have p+q≤5 since independent linear factors can be taken as coordinates and then divide every monomial of E.

### The cubic relation

Write each phase as its quadratic part plus an affine word. Summing the four spectral slices gives one half of the Walsh transform of a sign on ten variables, of degree at most two modulo eight by character expansion. On the other hand, modulo eight the sum equals

    3−2(q_A+q_B+q_C)+4(H_A+H_B+H_C),

where the q terms are added over the integers. Their binary sum is affine. The integer lift of an affine word has degree at most two modulo four. Taking the carry of the three binary summands shows that

    H_A+H_B+H_C = q_A q_B + q_A q_C + q_B q_C    modulo degree ≤2.

In particular the difference of the left side between any two z sections separated by a direction d has quadratic part

    ((ζ_A+ζ_B)·d) B + ((ζ_A+ζ_C)·d) C.                        (6)

For H_A the four z sections always have common fourth and third parts since the fourth part is Γ(A). Their weights are at least 46 each. We use the [eight-variable table](../degree11/quartic8.md), including its refinement for differences from a minimum word. If the section difference for some d has rank at least four, then h_A≥232. Indeed the two pairs along d have the same difference of polar forms. If the minimum section weighs 46 each partner of a 46 weighs at least 70, since a 66 differs only by rank two and no other word can weigh at most 62. The other pair either contains a 46 or has both weights at least 70. If the minimum is 54 then a 54 must be paired with at least 62 since all its 58 neighbors differ by rank two. All other cases have minimum at least 58. This proves the asserted bound.

Suppose h_B≥128, so h_C=64. The available margin beyond the minimum charges 3·(184+128+64)/4+32 is 22. Hence h_A≤213 and all its sections coincide by the same table. Indeed any section of weight at least 54 in a list with minimum 46 must weigh at least 66 and differs from the 46 by a nonzero quadratic or lower word. For precision, if three sections are equal then the fourth can differ only by an affine word, as the section polar is affine in the two labels. A distinct affine difference from a 46 forces weight at least 128−46=82, giving sum at least 220. With two or more sections different from the 46 the sum is at least 224. With no 46 the sum is at least 216. Thus all sections coincide. If (6) is nonzero for some d, then each of the two pairs of H_B sections along d has difference of weight at least 96 on eight bits, impossible since h_B≤157. Hence all ζ agree. In particular S_B lies in S_A, giving loss at least 16 on A,B because δ_A+δ_B≥2 on S_B. By (4) and (5) the additional cost c₀+2Σδ_C is at least eight. This exceeds 22. The case h_C≥128 is symmetric.

### Two cell corrections

Both smaller corrections are now on single cells. If the ζ are not all equal, (6) and the preceding comparison give h_A≥232. At E=0 the even indicator costs at least 64 and the two cell corrections together spend at least 48 beyond their basic charges by (4). At E≠0 the even indicator costs at least 32 and (4),(5) give a combined extra cost of at least 36 for the cells. Indeed if p,q≤3 then (5) alone gives at least 40 by p+q≤5. Otherwise take p=4 and q≤1. Then (4) gives eight and (5) on C gives at least 28. In either case the total exceeds 336 since 3·(232+64+64)/4=270.

We may therefore take ζ_A=ζ_B=ζ_C. Now S_B,S_C lie in S_A and intersect in one point. On the 30 points in just one smaller support, δ_A plus the corresponding smaller deficit is at least two. At the common point the three deficits sum to at least three by the four-sign description. Consequently

    L ≥ 63/2 + (3/2)(Σδ_B+Σδ_C).                              (7)

The margin beyond 3·(184+64+64)/4 is 102. At E=0 the even indicator spends at least 64, and (4),(7) give a further 63/2+36, impossible. At E≠0 with p,q≤3, the cost is at least 32+40+63/2>102. The only possible situation up to interchange is p=4, q=1. Now P₀ costs at least 32, c₀≥28, and b₀+(3/2)Σδ_B≥6. Using (7), the margin left is at most one half. It follows that c₀=28, δ_C vanishes identically, and E=vol(V)μ for a nonzero μ in W.

Equality c₀=28 in the hyperplane count (5) implies that P_C vanishes on μ(v)≠μ(v₀), since the omitted hyperplane must contribute zero. On each v row the degree of P_C in (u,z) is at most four. Its fourth part varies with v by μ(v)vol(V), so it equals vol(V) on μ(v)=μ(v₀). The seven such rows other than v₀ each cost at least four, and hence exactly four. They are independent of z since a z derivative has degree at most two and weight at most eight on six variables. On the exceptional row v₀ the z derivative of P_C in any direction is the constant given by the z slope of r_C. Indeed globally it has degree at most four, is supported on this single row, and has fourth part that constant times vol(W) by the fifth part of P_C. Thus the signed sum of (−1)^P_C against r_C on this row is four times a signed sum on u of a Boolean word with fourth part vol(V). Such a word has odd weight. The signed sum on u is therefore two modulo four, and the sum on the full row is eight modulo sixteen. But the vanishing of δ_C requires this row sum to be −16, since the signed sum of Y_C against r_C must equal 128 and Y_C=r_C−4(−1)^P_C there. This contradiction proves the exclusion for D=0.

## A decomposable D distinct from both small fourth parts

We continue at T=0 with ranks (8,4,4), using the same coordinates and notation. Suppose D is the volume of a four-space P distinct from V and W. Write p=dim(P∩V) and q=dim(P∩W), interchanging B,C to arrange p≥q. Thus p≤3 and p+q≤4. We have h_A≥160. By the earlier bounds and observation 3, the respective lower bounds on h_B,h_C are given by the function

    M(0)=120, M(1)=112, M(2)=96, M(3)=64

evaluated at p,q. In particular h_B+h_C≥176. Hence k≤110 and K is the indicator of a single cell on the four coordinates of P. Indeed derivatives annihilating these coordinates have degree at most two and weight below 256. This gives k=64. A hyperplane through the origin avoiding that cell forces at least 16 additional zeros of X by the minimum weight in degree five. Thus

    k+h_A+h_B+h_C ≤ 426.

The bounds leave only (p,q)=(2,2),(3,1),(3,0). Moreover P lies in V+W. Otherwise one can choose a complement to the two-dimensional radical of A annihilated by some form in P outside V+W. On that complement A remains nonsingular and D vanishes, giving h_A≥184 on summing over its parallel flats. The only potential case with P outside V+W is (3,0), and 64+184+64+120>426.

Formula (6) now holds for the sum H_A+H_B+H_C+K by the same carry argument with the extra 4K term. The correction K is independent of z. For any of the odd corrections the z-section differences have degree at most two and the same polar for both pairs in each direction, because all fourth parts are on V+W. If that polar has rank at least four, the correction weighs at least 2·96=192. This is impossible for every correction by the bounds just obtained. At (2,2) both smaller corrections have weight at most 106 and are independent of z. At (3,1) we have h_B≤90 and h_C≤138. At (3,0) we have h_B≤82 and h_C≤138.

To justify independence of H_C in both latter cases, suppose a section difference is nonzero. A nonzero affine difference on eight bits costs at least 128 for that pair alone, in addition to the other two sections each weighing at least 28. Thus it has rank two. In either pair, weight above 64 for a rank-two difference means at least 128, again impossible. At weight 64 its zeros contain two nonparallel affine hyperplanes. The fourth part vol(P)+vol(W) has at most one independent linear factor by observation 3. Therefore it restricts nontrivially to one of these two hyperplanes. The two sections agree there and each contributes at least eight, in addition to the 64 disagreements. Each pair costs at least 80, impossible. This proves independence. Independence of the smaller corrections of weight below 128 follows directly from the degree bound on z derivatives.

Now (6) must vanish, as the only remaining contribution is from H_A while the right hand side, if nonzero, has rank at least four. Thus all ζ agree. Inequality (7) gives a loss of at least 63/2. But 3·(64+160+176)/4+16+63/2>336. This excludes every decomposable D except possibly vol(V) and vol(W).

## A small fourth part requires a single even cell

Suppose D=vol(V), interchanging the smaller phases if necessary. Then h_A≥160, h_C≥120, k≥64 and H_B=0, since a nonzero cubic would contribute at least 128. We claim k=64. If not then k≥128 by the derivative argument. In this event h_C≤158, so H_C is independent of z as proved just above using the fact that its fourth part vol(V)+vol(W) has no linear factor. Also h_A≤198 and k≤166. The margin beyond the basic corrections is at most 336−3·(160+120+128)/4=30. Thus all three ζ cannot coincide, by (7).

Choose a direction d for which (6) is nonzero, including K on the left as before. In either pair of z sections in that direction write P_A,P_K for the respective polar forms of the differences of H_A and K. These do not depend on which pair is chosen. We have rank P_K≤2 by the bound on k, as rank four or higher costs at least 192. Thus P_A is nonzero. Rank at least six would cost at least 2·112=224, so rank P_A is two or four.

At rank two, in each pair the difference has weight 64. Indeed the next weight is at least 128 and each pair has combined weight at least 80 by the fourth part of H_A. The zeros of this weight-64 difference are a union of three parallel six-flats, any two forming a seven-flat. The fourth part of H_A on any seven-flat is a rank-six divided square plus at most one decomposable term. Hence each of these seven-flats has at least twelve ones of either section by the six-variable Gram calculation above applied on two parallel six-flats. Summing over the three seven-flats counts each zero-level position twice, so the agreeing sections have at least eighteen ones there apiece. Each pair therefore contributes at least 64+36=100, impossible.

Thus rank P_A=4 and h_A≥192, leaving at most six units beyond the basic corrections, with k≤134. If P_K≠0, each corresponding difference of K sections must have weight 64. On any of the three seven-flats of its zero level the restriction of vol(V) must vanish, since otherwise the two sections would have at least eight ones there apiece in addition to 128 total disagreements. Consequently the two-dimensional image of P_K is contained in V since the normals of those three hyperplanes are exactly its three nonzero vectors. The conclusion also holds for P_K=0.

We have P_A+P_K equal to B,C or A. Equality to A is impossible by ranks. Equality to C requires P_K=0 since C is on the disjoint space W. In this case (ζ_A+ζ_B)·d=0. In fact ζ_A=ζ_B. Otherwise another direction gives B or A, and the argument below rules this out, since it applies to any direction with nonzero right side in (6). Then S_B lies in S_A, costing at least sixteen units, impossible.

Finally, equality to B means P_A has rank four on V. The difference of H_A sections has weight 96 on each pair, as the next weight is at least 128. Hence it is independent of v and zero on ten u values. There both sections have fourth part vol(W) on each v row and contribute at least ten ones apiece. Each pair costs at least 116, impossible. This proves k=64.
