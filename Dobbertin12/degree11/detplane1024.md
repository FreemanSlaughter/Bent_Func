# Shared mixed coefficients in variation dimension two, weight 1024

Continue [the plane refinement](uvrefine.md), with six residual variables of polar rank four. **All 150 incoming assignments are excluded.** The numerical test leaves three assignments. The last one requires a signed test on an affine graph and a second test on the complementary active cells.

The [verifier](check_detplane1024.cpp) includes the previous orbit reduction and price test. Run it alongside check_balvar8.cpp.

    g++ -O3 -march=native -std=c++17 check_detplane1024.cpp -o detplane
    ./detplane

The output gives a row identifier and seven rank pairs in the previous order. All survivors have offsets 02 in J,F order. The checker prints three rows, all excluded below. The comparison uses units of 1/504 with ceiling 56304. Denote the polar forms by P,R,S in v,u,z order and the residual index polar by Q. Write m(A) for the six-bit minimum weight of a quadratic with polar A, including zero for A=0. Use w for the quartic weight floor in [the first plane comparison](uvsix.md).

## Two words on an affine class of F

Use the matrix terms

    t uv + z(bu+cv),

where b,t are class coordinates and c is constant. Write M for the label vector. On t=0 the inactive labels at z=q are N=Mᵥ+cq and W=Mᵤ+bq with polars X=P+cQ and Y=R+bQ. Let s count their common zeros and e count wrong inactive constants there.

As before write the integer mixed coefficient of X, the Walsh difference, in the form −4t+8U modulo sixteen. Here U=U₀+zU₁ is quadratic or lower, with U₁ affine. Use H for the residual polar of U₀. On active cells the uv coefficient of the parity word is

    G = (N+c)(W+b) + U₀ + (q+1)U₁.

On N=W=0 an inactive cell with correct constant has all four F values zero. The mixed coefficient of X/8 there is

    D = U₀ + qU₁.

Thus G+D=bc+U₁ on the common zeros. Write p=wt G and let d count the ones of D there. Every D one apart from at most e forces an inactive parity error at rate 108. With M now denoting the old signed frequency estimate before the error correction, the class costs at least

    126(64−s) + 252e + max(126p,108p+9(M−36e)) + 108(d−e)₊.

As in [the previous refinement](uvrefine.md), the active rate 126 is available when dropping the corresponding frequency test. For fixed s,p,d it suffices to use the two integers around (M−2p)/36, clipped below by zero or by w(Γ(Q)+QS) if s=64. The price decreases before the crossing and increases after it. Larger p or d never improves the price at any fixed e.

For a preliminary bound enumerate the scalar weights x,y,z' of N,W,N+W as before. For constant U₁ on the class, let I=H+U₁Q. Then

    p ≥ [m(I)+m(I+X)+m(I+Y)+m(I+X+Y)−64]/2,
    d ≥ [m(I)+m(I+X)+m(I+Y)+m(I+X+Y)−x−y−z']/4.

The first inequality is the [four-weight identity](npos1024.md). For the second sum the weights of D,D+N,D+W,D+N+W. At any nonzero label exactly two are one. Also p+d is at least the number of common zeros with U₁≠bc. If only floors on p,d and p+d are used, substitute the floor on p and raise d to meet the sum floor. Increasing p can save at most 108 per point on d.

For the exact small comparison allow every affine correction of N,W and U₀+qU₁ independently at the specified polars. Compute triples (s,p,d) by truth tables. At fixed s discard any triple dominated in p,d.

## Sharing the coefficient with the paired classes

Use the paired discrepancies E,G' as in [the plane calculation](uvsix.md). Their xor δ on t=1 is

    M_z + bMᵥ+cMᵤ+bc + Mᵤ+Mᵥ + (q+1)(b+c) + U₀ + (q+1)U₁.

Keep the previous frequency tests and direct bounds on each paired weight. In particular their sum is at least wt δ.

When U₁ has zero residual slope, try every H, the two values k₀,k₁ of U₁ on t=0 and both changes under t translation. Since U₁ is affine this change is common. With I_b=H+k_b Q, the paired polar of δ at b is

    I_b + S + (1+c)R + (1+b)P + (b+ε)Q,

with one common bit ε absorbing c and the change under translation. Use its quadratic minimum. On the two affine classes use the preceding comparison.

When the residual slope L of U₁ is nonzero, restrict simultaneously to its two levels. There are 63 choices for L. On the five-dimensional common kernel restrict X,Y,Q,H, trying all 1024 restricted forms H. On the U₁=i level the polar of D is H+iQ. Thus for the exact comparison combine independently enumerated five-bit triples by adding their entries. The code represents a five-bit word on the coordinate subspace with one bit set to zero, eliminating one variable of L. The polarity of δ on the two levels likewise takes the two values above differing by Q, so sum the two quadratic minima. The code computes five-bit minima as half the six-bit minimum of the restricted form. In preliminary tests, at most

    32 − [m(X restricted)+m(Y restricted)+m(X+Y restricted)]/4

common zeros can occur on the level U₁=bc, giving the sum floor for p+d. Keep also the earlier cubic and quartic floors, including wt δ≥8 on each class.

## The corresponding coefficients in J

We use this extra test only when L=0. The mixed uv coefficient of Z after removing its fixed residue modulo eight and dividing by eight has the same residual polar H by the order-four divisibility of X+Z. Its z slope is constant on each class, since the linear part of this slope also agrees by order-four divisibility. These statements compare parallel classes and need no alignment of their offsets.

On a zero matrix let l count the union of the three labels. The price is at least 252l. At fixed z the common zeros of the u,v labels contain at least

    [m(H)+m(H+P)+m(H+R)+m(H+P+R)]/4 − wt(union of the u,v labels)/2

ones of the corresponding mixed coefficient. Add both z values. On the common zeros where the z label is one, one z value can be lost to the constant. Thus at least half the four-weight sum minus l remains, except that a wrong constant on the full zero label can remove two. Each costs 504, more than twice the 108 parity price. This total increases with l, so use the seven-projection sum divided by four for l.

At a nonzero t=0 matrix let λ be the radical label of polar A. On λ=0 one z setting makes both u,v labels zero. It is given by a quadratic of polar B, equal to R if b=1,c=0 and P if c=1. The selected mixed coefficient has polar H or H+B. Its weight on λ=0 is at least

    [min over I=H,H+B of (m(I)+m(I+A)) − wt λ]/2.

Alternatively use the four-weight estimate on each z level, giving half the four-weight sum minus 32 minus half the weight of λ, since the other two projected weights summed over z each give 64. Each constant error removes at most one parity charge. The implementation starts from wt λ=m(A) and the discrepancy count e₀ of the previous refinement. In the nonminimum alternative wt λ≥32, the baseline 126 per extra λ point absorbs both the 252e₀ charge and a drop of at most half the weight change minus e₀ in the new parity count. Here 2e₀≤32−m(A) in all ranks.

On t=1 write D₀ for the quartic top of the paired discrepancy and d₀ for the sum of its two weights over z. This sum equals the weight of λ plus twice the constant error count on λ=0. Use the former lower bound on d₀. Apply the [triangle of zeros](gram8.md) to the pair u,v on each z section. The three edge tops are

    Γ(P)+PH,   Γ(R)+RH,   and their sum.

For each such A add 54 times the positive part of w(A)+w(A+D₀)−d₀. Indeed adding the two section estimates counts each nonzero triangle twice. The baseline 126d₀ makes the combined bound increasing in d₀.

## A refinement to the lower bound on j

Here j is unscaled. Suppose the offset of J is zero. Use the [rank-two split](balplane.md) on its two global projections in v,z with external variables x,u. We claim j≥72 unless P=S=0 and R is zero or a rank-two form whose sum with Q has rank at least four. If the two nonzero members of a dependent triple P,S,P+S have rank at least four, use 74.

If the three global half-ranks are at least two, summing their minima gives 72, and gives at least 80 in the second claim. If a global rank-two projection occurs but none is minimum the same bounds follow from replacing its minimum by 256. For three rank-two projections use the earlier bound 72. Otherwise apply the split to a minimum projection. Use its notation a,b and its three half-ranks r,t,w, with the common factor variable denoted by u here. The three contributions are at least 32, the scalar price on u=0, and the last-section price on u=1,a=0.

For the second claim r≥2. At r≥3 use 30+14 besides 32. At r=2 use at least 30+12 unless t=2. Then f belongs to the image of D while b is outside since restriction to b=0 preserves rank four. The split gives either 32 on u=0 or 16 on the last section. This proves 74.

For the first claim, the split table gives 72 except possibly at r=t=1,w=3, with prices 28 and 11 on the two sections. Indeed at r=0 the split gives 32+10, and at r=1,t≥2 it gives 29+11. The rank-two scalar price below 30 must be 28 by [the scalar test](scalar1024.md). Again b must belong to the image of D, since otherwise the two-section improvement applies. Thus D has form bℓ on the seven-space and P=S=0. In the eight-space the scalar polar is b'ℓ' on the same pair after extending b,ℓ by multiples of a. The two factors are symplectic for the inverse index form by type 13. As a,b are isotropic for that form, ℓ restricted to the six-dimensional residual direction lies outside the image of Q.

On u=0 the scalar label is minimum and its three avoiding six-flats each carry precisely eight errors of the constant. Indeed their restricted index polar is nonsingular, giving eight apiece and the scalar price 28 allows no more. Each eight-set has affine dimension six, with any proper subset affinely independent, by the [six-bit Gram argument](../spectral/zero.md). On u=1,a=0 a price below 12 requires a minimum radical label and exactly two constant errors on each of the three avoiding five-flats. The restricted polar has rank four on these five-flats and each weight is even. Both avoiding families are indexed by the levels of b,ℓ after setting a=0, so some level avoids both.

On that common five-flat, the u=0 errors form a subset of at most six of the eight points. The other a section has at least two by the same rank-four restriction. The u=1 errors number two. Their symmetric difference has degree at most two, with polar R restricted to the five-flat, since the shear of u leaves its own coefficient unchanged and the other two labels vanish there. A nonzero polar forces at least eight points, so equality would require a three-flat containing six affinely independent points. This is impossible. Hence R restricts to zero on the kernel of the residual ℓ. A nonzero R then has rank two and contains that covector in its image. Such an R cannot lower the rank of Q by two, as rank additivity would put its image inside that of Q. This proves the stated exception.

### Three rank-four projections

In fact **j≥76** if all three global projections have rank at least four. Denote them by A,B,A+B on the nine coordinates x,u. If any rank is at least six or any projection is nonminimum, their weight sum divided by eight gives the assertion. Otherwise all three have weight 192. Their contribution is 72 and we need eight constant errors on A=B=0, each costing one half.

The two polar images together span at most six dimensions. If the intersection has dimension h the sum polar has rank at least 8−2h, by projecting each image modulo their intersection. Thus h≥2. Take a three-space D in the common radical. The projections descend to six variables by their minimum weights. The polar q on the nine coordinates has radical the u direction and is injective on D as a map to the dual, since the u direction couples to the two class bits.

First suppose the restriction of q to D has rank two. Summing the constant on each D coset gives a bit with nonzero linear part by contraction of Γ(q) with a basis of D. Indeed taking the third basis vector orthogonal to the first pair gives its nonzero image under q. On the quotient A=B=0 has 28 points. Each of the three quadratic signs has Walsh magnitude at most 16. Expanding the two zero indicators bounds the absolute character sum on that 28-set by 12 for any nontrivial character. Thus the affine bit is one on at least eight of these fibers.

Otherwise D is isotropic. The cubic coefficient along D is constant. If one, we have 28 odd fibers. If zero, the three quadratic coefficients along D are words on the six-dimensional quotient. Their polar forms are the three pair products of the independent images a,b,c of a basis of D under q, by contraction of Γ(q). Every nonzero combination has rank two. At least one such combination O is nonminimum. Otherwise the three coefficients are products of translated factors a,b, then a,c, then b,c. For each pair the shared factor must have the same translate, since their sum also has minimum weight, requiring intersecting supports. But the three products in the commonly translated coordinates have balanced sum.

Thus wt O≥32. Each of O+A,O+B,O+A+B has positive polar rank by the rank difference, hence weight at least 16. Their four weights sum to four times the weight of O on A=B=0 plus twice 36. This forces at least two such points. On either fiber the constant has a nonzero quadratic part and weight at least two.

Suppose there are fewer than eight errors. Then on this quotient every nonminimum O of the indicated kind has weight exactly 32, and each of O+A,O+B,O+A+B has weight 16. Indeed an increase of eight in any summand forces four fibers, each costing at least two. Thus these last three words are minimum rank-two products. Each pair has intersection size four since its sum has weight 24. Their triple intersection has size two by inclusion-exclusion for their xor O, of weight 32. Their six defining covectors therefore span only five dimensions. In particular the two original polar images together span at most five dimensions. Moreover the image of the polar of O lies in their intersection E by rank additivity in A=O+(O+A) and likewise for B.

Let D' be the whole common radical. It has dimension at least four and must be isotropic by the first case applied to any three-space inside it. As q maps it injectively to an eight-dimensional symplectic space, its dimension is exactly four, so E has dimension three. On the four-bit fibers the constant has degree at most two. Indeed Γ(q) vanishes with three arguments in D', and any nonzero cubic along the fiber would give a point in every one of the fourteen zero-label fibers. Thus there is at most one zero-label fiber carrying any errors, as each nonzero quadratic or lower word there weighs at least four.

Now every three-space in D' must have a nonminimum O as above. Its polar plane is contained in E and in the image of that three-space under q. Consequently E lies inside q(D'), since otherwise some three-space meets E in dimension at most one after this map. For every plane inside E choose a three-space in q(D') meeting E exactly in that plane. Its required nonminimum O is the contraction along the corresponding pair of directions in D'. Since the constant is quadratic or lower along D', this contraction is constant on each four-bit fiber. It must be one on the unique zero-label fiber carrying errors. This would make the alternating polar of the constant on that fiber nonzero on every plane in the three-space mapping to E, impossible by bilinearity. This proves j≥76.

### A rank-two global projection with a nonzero residual one

If a residual projection among P,S,P+S is nonzero, **j≥73**. It remains to examine the split with one minimum rank-two projection. The case r=0 is impossible. For r≥2 the three prices are at least 32,29,12. For r=1 the other residual projection is rank two, so the class partner b is outside the image of D. Thus at t=1 either the scalar price is at least 32 or the last section costs 16. For t≥3 or for t=2,w≥3 the scalar price is at least 30.

Suppose t=w=2. For a price below 73 the scalar label on u=0 must be minimum, as must the last-section label at u=1,a=0. Let M be the scalar polar on eight bits. It is rank four, dropping to two on a=0. Thus a is in its image. Since both labels are minimum, their linear terms after restriction are supported in that image modulo a. They differ by b up to a constant, so b also lies in the image of M. The complementary ranks of M and q+M split q as two disjoint symplectic blocks. Hence a,b are isotropic also for the inverse pairing on the M block. Restriction to a=b=0 annihilates M, contradicting the nonzero residual projection.

### Both residual projections zero

When P=S=0, increase 72 to **73** if R has rank at least four or R and R+Q both have rank two. This covers the previous candidate with R of type 11 and also row 319. The restrictions of R to the five-flats used below always have positive rank. For rank two this follows since the image of R lies inside that of Q by rank additivity, whereas the additional defining covector lies outside.

First suppose the three global projections all have rank two. The only case requiring attention has two minimum words. Their polar images share a common line and their two independent couplings to u force the common factor to involve u. Shift u by an affine function. The two words are then products of the respective class bits with either u or 1+u. If the two levels differ, each u section has one affine label on a seven-space complement, giving at least 32 for its support and at least 8 for the quartic errors on its zero hyperplane. If both levels are u, then u=0 costs at least 46/2 and u=1 costs at least 48+4/2. This gives 73.

Otherwise use the minimum rank-two split above. The other label on a=0 has rank at most two because restriction by b kills its polar. At rank zero the split gives 32+32+10. Thus take r=1 with D=bℓ. The case t=1,w=3 with scalar price 28 admits a stronger version of the preceding argument. There are at least two common avoiding levels. On each the last-section constant cannot have weight two, by the same six-point contradiction. It therefore weighs at least four on each of two levels and at least two on the third. This gives 28+32+8+10/2=73. All scalar prices at least 30 suffice as well.

In the remaining case t=w=2 we can take the scalar label minimum and the last-section label minimum, or their prices already suffice. The scalar polar M is rank four with q=M+K a decomposition on complementary four-dimensional blocks. Its image contains a since the rank drops on a=0. It also contains b,ℓ modulo a. In this block ℓ pairs with b after reduction by a, since the reduced polar is bℓ. Thus ℓ is outside the image of Q on the residual six-space. The scalar label depends only on its four-bit block. At price below 73 we can assume that the scalar price is 29. Indeed each of the ten zeros in this block gives at least one constant error on the other four bits by Γ(K). These weights are odd, so any increase adds at least one unit to the scalar price. Therefore there is exactly one error for each zero in the first block. On a=0 the two labels before and after adding b differ by an affine function of b only. Both avoid at least one common level of b,ℓ. On that level the scalar constant has two errors, one for each choice of the remaining block bit. The last-section constant has at least six there since the difference has positive polar rank and hence weight at least eight. The other two avoiding five-flats each contribute at least two. This proves the bound.

## Shears

The checker requires every surviving assignment to pass again after replacing v by v+u or v+z, or composing both changes. These preserve T, both offsets and the varying matrix plane. They act on the polar triple by adding P to R or S independently. The program prints one representative per orbit. All prices are lower bounds and the retained configurations need not be realizable.

## Global v projection and the three rows

For P=0 and S nonzero the check repeats the comparison with the following alternatives. If the global v projection of J has rank at least four then all three projections have rank at least four. Use 76, or 80 if S has rank four by summing the three minima. No candidate passes this alternative, as asserted separately in the program.

Otherwise the global v projection has rank two. Its terms involving u are t'u, with t' parallel to t. Eliminating this pair shows that the label Mᵥ of F is affine on each seven-space t fixed. Indeed its polar on that seven-dimensional direction agrees with that of the label of J. On t=0 the inactive label N therefore has rank six. Its residual polar Q has rank four. Of its two b restrictions at least one is balanced, since the b slope change lies outside the image of Q. The program tries either choice, requiring x=32 and hence s≤32 on that class.

This gives three candidate rows, with P=0 and the following residual polars. A pair gives the half-ranks before and after adding Q.

| Identifier | R | S |
| --- | --- | --- |
| 6 | 0 | 12 |
| 12 | 0 | Q |
| 319 | Q | 0 |

### Excluding 6 and 12

Use unscaled prices. We have j≥73 and j≥74 respectively. On t=0 we have wt N≥56 by rank six. If W+bN is nonzero on either b class, there are at least eight points with W=1,N=0 there. Indeed that difference is affine and Q has rank four. Thus the affine half costs at least 16. Otherwise W=bN, and the inactive constant on N=0 is A+MᵥM_z where A is the constant term of F. It retains fourth part Γ(q₇) for the restricted rank-six polar q₇ since Mᵥ is affine on the seven-space. Multiplying by 1+N gives the nonzero six-form q₇Γ(q₇), hence at least two errors. The affine price in this case is at least 56/4+2/2=15.

On t=1 the paired baseline is 16. Both discrepancies have fourth part Γ(q₇)+q₇L, where L is the polar of the quadratic

    λ = M_z + bMᵥ + Mᵤ + b.

Indeed the inactive discrepancy is A+MᵥMᵤ+qλ, and the other differs by degree at most three. Each has weight at least eight by the three-pairs argument. With half-ranks i,l for L and L+q₇ use the [seven-bit paired estimate](uvline.md) with

    β=128(2ⁱ+2ˡ)−16·4ˡ.

As in the class comparison, averaging the frequency estimate with weight 7/9 and the direct estimate with weight 2/9 gives an additional price of at least

    [112·8+7(1152−β)]/504.

For row 12 the form L+q₇ vanishes on b fixed, hence is zero or decomposable. The common fourth part is therefore Γ(L). If L has rank six, each discrepancy has weight at least sixteen by the two six-bit sections, adding at least eight in total by the direct price. Otherwise i=2 and l≤1, so β≤704 and the frequency estimate also adds at least eight. Thus 74+15+16+8 exceeds the ceiling.

For row 6 we have i≤2 and β≤768, giving at least 64/9 additional units. Hence W=bN since otherwise 73+16+16+64/9 exceeds the ceiling. In the remaining budget G must vanish on the affine half. Indeed G=b(1+N)+U₀+(q+1)U₁ there, of degree at most three on seven bits, so any nonzero weight is at least sixteen and the active parity charge alone suffices. In particular U₁ has zero residual slope since wedging Q with a nonzero linear form gives a nonzero cubic. The residual polar of U₀ is consequently zero or Q. On both t=1 classes the formula for δ now gives polar S or S+Q. Thus wt δ≥32 over the two classes and the direct paired price adds eight. The total 73+15+16+8 is again impossible.

## Additional restrictions on row 319

Here R=Q and P=S=0. Use b,t for the independent class bits, taking each matrix's own origin. In F write q modulo affine terms and a possible bt term as

    q = Q + tY + bZ.

On the six residual variables Y,Z give independent classes modulo the four-dimensional image of Q. Throughout this section equalities of residual slopes are taken modulo that image unless indicated otherwise.

Write ℓ for the change of slope of Mᵥ along b, the same for both matrices. On a t section Mᵥ has polar bℓ before taking the quotient. On t=1 put

    λ=M_z+bMᵥ+Mᵤ+b,

of polar Q+bK for some residual covector K. This is a quadratic because the residual polar of Mᵥ vanishes. Define d as the xor of the three residual slopes of the nonzero-class radical bits of J. These three bits are affine on their classes, since the radical never uses the u label. Put

    N=Mᵥ+q,      W=Mᵤ+bq,      D=W+(1+b)N        on t=0.

The word D is affine on each b class. The change of its residual slope along b is K+ℓ+d+Z. To check this, write A,B for the mixed slopes in Mᵥ along t,b, respectively, and C,E for those of M_z. Then d=A+E from the three projections and B=ℓ. If the b slope of Mᵤ is H and the initial slope of Mᵥ is p, one has K=E+H+p+A+B and the change for D is H+Z+p.

### Prices on the two halves

On t=1 the common paired top, now without assuming Mᵥ affine on the seven-space, is

    Γ(Q+bZ) + bℓ Q + (Q+bZ)(Q+bK) = Γ(Q+b(K+ℓ)).

It gives eight in each discrepancy and a total paired price at least 20. If K+ℓ is nonzero in the quotient, the displayed polar has rank six, giving sixteen per word and a price of 24. If K is zero, λ has rank four. Its sum with q has rank two since their difference polar has a factor b and Z is outside the image. Thus β=704, again giving 24.

On t=0 the union of nonzero labels costs at least 12. Each b class has s≤40 common zeros. In fact the price on this half is at least 100/7. In the full-class test S=0, so each b class costs at least

    126(64−s) + 252e + max(0,9(18s−640−36e))

in units of 1/504. At s=40 the minimum over integral e is 3600. Here N has rank four and either W or W+N is affine. If that affine bit is nonzero, s≤24 by restriction to a hyperplane. Otherwise s is 40,32 or 24. Thus s<40 gives at least 4032.

If ℓ differs from Z then N has rank six on t=0 and the price is at least 15. Indeed wt N≥56, and if D is nonzero on either class at least eight further points are in the union. Otherwise W=(1+b)N. On N=0 the inactive constant is A+MᵥM_z, retaining fourth part Γ(Q+bZ), since both label polars on the half have factor b. Multiplying by 1+N gives the nonzero top b(Z+ℓ)Γ(Q), forcing two errors and proving 15.

### Possible radical labels in J

Write h for the dimension of the span of the slopes of the v,z labels on class zero and a for the number of nonconstant nonzero-class radical bits. The zero class costs at least 12,22,24 for h=0,1,2 respectively. For h=1 sum the weights 32,24,24 of one affine component, the u component and their sum, then divide by four. The three nonzero classes together cost at least 54+6a, as a zero radical bit leaves a discrepancy of top Γ(Q) and a nonconstant one costs eight beyond its matrix baseline. A constant one would cost sixteen above baseline. Since the two F halves require at least 20+100/7, we have j<78. Thus h≤1, a≤1, and h+a≤1. A constant-one radical bit or a constant-one zero-class label is too expensive.

If ℓ=0 then the paired price is at least 24 and the affine price at least 15. With j≥73 this is impossible. The remaining alternatives for h,a give j≥73 and in fact at least 75 as follows.

* At h=1,a=0 use 76 above.
* At h=0 we have a=1 since the change ℓ is nonzero. The exceptional radical bit occurs on t=0,b=1. The two other radical bits vanish, so the z label can be cleared and the v label becomes (t+b)L, with L affine of residual slope ℓ, by a common shear of u. Indeed before the shear the z label is b times an affine word by its zeros on b=0. After clearing it the v label vanishes on t=b and is quadratic, so is (t+b) times an affine word.

For this second case the two u layers have respective labels in v,z given by ((t+b)L,0) and ((t+b)L+t,b). Their nonzero-label contribution is 56. On the common zero class t=b=0 the sum of their constant weights is at least 24 by the u label. On t=b=1 the first layer has at least four constant errors, and on t=0,b=1 at L=0 at least two. On t=1,b=0 the two layers together count the weight of the first constant plus L times the u label, because the second layer is selected on L=1. This has top Γ(Q), so contributes at least four.

To increase this sum from 34 to 38, take a residual direction outside the paired block, killed by ℓ and nonzero. The changes of the derivative polar from t=b=0 to those two classes are respectively (Y+Z)(direction)Q and Y(direction)Q. On t=0,b=1 the change before restriction to L=0 is Z(direction)Q. The product L times the u label in the selected word has derivative polar zero, since the u label has polar Q and L is constant along the direction. A nonzero derivative polar on the six-space forces weight at least eight. Thus it suffices to consider both six-space derivative polars zero. This forces Z(direction)=0 and Y(direction)=1, so ℓ=Z in the quotient. The derivative polar on t=0,b=1 at L=0 is then Q restricted to that hyperplane, of rank four. It gives at least six instead of two, as required. Thus j≥56+38/2=75.

Consequently a paired price of 24 is impossible. Therefore K=ℓ is nonzero in the quotient. If h=1,a=0 then d=0, and the change of slope in D is Z. If h=0,a=1 then d=ℓ, and this change is Z+ℓ. In the first case when ℓ=Z, at least one D slope is outside the image of Q. On that class the union of labels has size at least 44 since the N-one count is at least 24 and D is balanced independently of N if N is biased. If N is balanced instead, the union is also at least 44 by restriction to the hyperplane D=0, where Q retains rank four. This gives total size at least 68. For ℓ≠Z in either case the same argument gives 68, since the change for D is nonzero. The price 68/4+20+75 exceeds the ceiling.

Thus the sole remaining possibility has **h=0, a=1, ℓ=Z=K** in the stated quotient, with the normalized J labels ((t+b)L+tu,bu). This is a necessary condition only.

### The final configuration

We now work with the forced h=0, a=1 and ℓ=Z=K in the quotient. On the two t=0 classes write s for the number of common zeros of N,W. If the affine word D is nonzero on either class its s is at most 24, charging at least 10 on this class and 50/7 on the other. This contradicts 75+20+10+50/7>3128/28. Thus W=(1+b)N. The same prices exclude wt N=40 on either class. The slopes of N along the radical of Q agree between the two classes since ℓ=Z. Either both classes have s=32 or both have s=40.

We first rule out s=32. The two affine classes cost at least 16, hence j<76. In the preceding count for J this means the sum of constant weights is less than 40. For every direction in the radical of Q the two six-bit constant words counted on t=b=1 and t=1,b=0 have derivatives with the same polar. In fact the change between the two original constants contributes Z evaluated on the direction times Q. The product correction L times the u label changes this by ℓ evaluated on that same direction times Q. If this polar were nonzero, each six-bit weight would be at least eight, giving a sum of at least 24+8+8+2=42. Thus the two derivative polars vanish. Across all classes the corresponding derivative polar of the original J constant is therefore zero or Q.

The same statement applies to the constant A of F since F+J has degree at most two, with any class translation simply permuting the classes. On each t=0 class put

    E = A + MᵥM_z.

The correction is quadratic on this class, so E also satisfies the derivative assertion. It is the inactive constant at N=0. For s=32 there is a direction in the radical on which N has nonzero slope. Eliminating its coordinate by N=0 leaves a five-bit word with fourth part Γ(Q). Indeed the removed coordinate multiplies a quadratic with polar zero or Q, and the substitution has quadratic part Q, giving zero exterior product. The fourth part on the remaining coordinates is nonzero, so at least two errors occur. Even one class then costs an additional unit, contradicting 75+20+16+1>3128/28.

### Testing an affine graph when s=40

Here the baseline is 75+20+12=107. Use units of 1/56, leaving **264** for everything else. On t=0 we have

    G = b(1+N) + U₀ + (q+1)U₁.

It has degree at most three on seven bits. It must vanish since otherwise sixteen parity points cost at least 192 in addition to the affine frequency improvements, which already cost at least 2(50/7−6)·56=128. This use of the frequency improvement retains twelve per parity point. Thus U₁ has zero residual slope, by injectivity of multiplication by Q on linear forms. On each class U₁=b since otherwise every common zero requires either an inactive constant error or an inactive parity point.

Fix b on this half. Use the affine graph

    z=1+Mᵥ,         χ=(−1)^(M_z+bu+v).

Both labels in this display are affine on the class. This eight-flat consists of four-point cells over 64 values of the six residual variables. At N=0 it is active and g=(−1)^F equals χ times the sign of E. At N=1 it is inactive, with F balanced on each v line. The normalized Fourier coefficients of X have magnitude at most one half. The signed mean of X on this flat has magnitude at most 4, by summing the eight possible Fourier coefficients. Equivalently the sum of the cell means of χX is at most 256.

For fixed u let rᵤ be the v difference of X on the graph, with four subtracted and then divided by eight, modulo two. This is integral since the v coefficient of F there is one. The word r₀ has degree at most three by integer coefficient divisibility. Also r₁+r₀=b. Indeed the graph is at z=1+q+N, so the mixed coefficient divided by eight is U evaluated on this graph, equal to b(1+N)+NU₁=b. Define

    H = r₀ + 1 + M_z,       a₀=wt(H on N=0),      w₁=wt(H on N=1).

Let e=wt(E on N=0). On active cells the v difference of the parity word is H+E at both u levels, by subtracting twice the active sign. This gives at least 24|a₀−e| beyond the frequency estimate. The inactive constant costs 28e.

On the inactive graph cells the signed mean is at least −14 since |X|≤16 at each of the two F zeros and |X|≤12 at each of the two F ones. When H=1 this improves by twelve after including any inactive excess charges on the cell. Here are details at each u level. In units of one quarter of the sum, the two entries give at least −7. If the F zero has X divisible by sixteen and the F one has magnitude twelve, H=1 forces the latter entry to have positive sign after multiplication by χ. Indeed a negative signed twelve at the F one would give a v difference congruent to 4+8(1+M_z+bu) modulo sixteen, forcing H=0. Thus we improve by six. In the other cases the F zero has magnitude eight or the F one has magnitude four, giving respectively twelve or eight units of excess by the [Parseval cost](allranks.md). This also pays six. The distinguished origin with X=0 belongs to the divisible-by-sixteen case and requires no extra charge.

On the 40 active cells the signed sum of the means of 18g against χ is 720−36e. The signed means of X there total at most 256+24·14−12w₁, up to inactive excess charges as just shown. The sum of the means of 18−gX dominates the signed difference since |X|≤18. Combining the estimates, the extra price on this class is at least

    28e + 24|a₀−e| + max(0,128−36e+12w₁).

If H vanishes this is at least 128, rising to at least 144 for e>0. Otherwise a₀+w₁≥8 by the cubic minimum, giving at least 140. Indeed for e≥5 the first term suffices, and for e≤4 the expression is minimized with a₀=e and w₁=8−e, giving 224−20e. With 264 available for both classes, we must have H=0 and e=0 on each. At most eight units remain.

### The complementary active set

On the other 24 active cells of this class we have N=1 and z=Mᵥ. The label in u,v is (1,0) and the constant is E. On the whole six-space E vanishes at N=0 by the preceding test. A difference of E along any direction in the radical of Q has degree at most two since Γ(Q) contains no such direction. The difference is supported on N=1 and hence is either zero or N. Otherwise it and its sum with N would each weigh at least sixteen, impossible inside a 24-set.

Consequently the sign of E on N=1 separates as an affine sign in the radical variables times a sign on the six ones of a minimum rank-four quadratic in a four-bit complement. The latter sign has odd parity of negatives by the fourth part Γ(Q) of E and its vanishing on N=0. Every character modulation preserves this parity since the six-set indicator is quadratic. Hence every unnormalized transform of the signed six-set has magnitude zero or four, and the mean magnitude is 3/2 by Parseval.

The signed indicator of these active cells, with sign g=(−1)^(E+u), thus has normalized Fourier absolute sum 3/2. Affine modulation and extension by zero from an affine subspace preserve that sum. Pairing with X on the eleven-bit space, the sum of means of gX on the 24 cells is at most

    (2048/4)·(1/2)·(3/2)=384.

The frequency price on those cells is therefore at least 18·24−384=48. They were unused in the affine graph test, which on N=1 used the inactive cells only. This contradicts the remaining eight units.

**Conclusion.** Row 319 is impossible. Together with the previous exclusion at residual rank six and the branch with both free pair coefficients zero, this excludes all two-dimensional variation at weight 1024.
