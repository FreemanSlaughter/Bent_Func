# The 128 matrix lines missing zero in F

Continue the [line comparison](bal_line.md) at rank eight, weight 1024 with both uv coefficients zero. This section excludes all 128 remaining projection rows where the matrix of F misses zero and the residual free polars are dependent. Together with [the independent case](bal_line_end.md) and [the lines through zero](detline1024.md) this excludes variation of dimension one in this branch.

Write

    T=q+z,   F=A+zH₀+uP+vR,   P=M+tz,   R=L+z,   K=q+L.

Use J with the analogous coefficients B,H',P',S, and write its class bit as t' (t up to addition of one). Its v label S is independent of z for offset 1 in the verifier input and has coefficient one on z for offset 3. On the seven residual coordinates use Q for the polar of q, C=Γ(Q), and U,B₀,H for the polars of M,L,H₀. Corresponding polars in J agree. To avoid confusion B₀ throughout the comparison is a two-form. In the [verifier](check_detline_tail1024.cpp) u,b,h are the types of U,B₀,H. A type gives the two half-ranks before and after adding Q. By the ordering of the first comparison either U or B₀ vanishes. Put W=U+B₀ and V=W+H. One may interchange H,V using addition of z to the appropriate free variable. Let r be the global type of L on eight bits, which is the recorded nine-bit type of R.

Use the [exterior bounds and tables](detline1024.md) including g,g₆,m, the zero-class floor zeroJ and the symmetric-section estimate there. We keep the ceiling 6256, charging 56j with j=wt(J)/8 and 12 per parity point.

## Scalar prices

On seven bits let a scalar floor l(D) bound

    wt(N)/2 + wt(B on N=0)

when N has polar D and B has top C. Take zeroJ(D,0,D), improving to 30 at type 31 and 26 at types 22 and 23. For 31 the sixth part DC is nonzero. If D involves the radical of Q, contraction gives C times a nonzero linear form on the paired coordinates. Otherwise D+Q is an isotropic pair, with zero inverse pairing, so DC=QC. Hence at least two errors occur off N.

For 22,23 only the minimum N of weight 48 needs attention. There is a five-flat avoiding N on which Q has rank four. Indeed in the four-dimensional factor space of D take a Lagrangian plane for its inverse pairing. One common level of these two factors avoids N. In paired coordinates this follows by taking the two first factors of the hyperbolic quadratic, or by summing the sign on the four parallel planes, only one of which has constant sign. If some factor involves the radical, take a plane containing it, leaving Q of rank four. Otherwise choose a plane nonisotropic for the inverse pairing of Q on the quotient. If no such plane exists, that restricted pairing vanishes on every orthogonal pair for the inverse pairing of D, hence is proportional to it by testing one argument at a time. It cannot be zero since four independent covectors cannot be totally isotropic in six dimensions. Equality of the two pairings would split off D, giving type 21. Thus two errors occur on the five-flat.

On eight bits denote by l₈ the [scalar floors](balplane.md) used in the plane proof, including its linked refinements.

## J when S is independent of z

Put Z₀=zeroJ(W,H,V). When B₀=0 the J estimates in [the previous section](detline1024.md) apply directly, with the symmetric bound at fixed v. If r has positive first half-rank, S has distinct slopes on the two classes. Use the same extra bounds as for the six-flat there. When U=0 or when U=Q and H is zero or Q, the paired discrepancy retains C. If S vanishes on the zero class then its slope on the paired class is the other factor of the global rank-two polar, the first being t. On S=0 the paired discrepancy contributes at least four points, or eight at r=13 because that slope is then nonzero on the radical of Q. Raise the paired floor 48 by two or four respectively in this alternative.

When B₀ is nonzero we have U=0. On the paired class the u label before adding z is affine. Thus the completed discrepancy has top C, giving the floor

    A₁ = 32 + l(B₀)/2.

The zero class gives at least Z₀. If the global rank of L exceeds the residual one, at least one class has wt(S)≥64 by the global minimum. If paired, raise A₁ to 48. Otherwise use at least (64+m(H)+m(V))/4 on the zero class. Here m of a polar abbreviates its weight minimum by half-rank.

If the u label is nonzero on the zero class, use there also 32+max(4,Σm/8), taking the three m bounds after lowering each half-rank by one (no lower than zero). This is the affine-label argument of the preceding section. Otherwise translate z by an affine word so P'=t'z. At z=0 use l₈(r)/2 and at z=1,t'=0 use l(B₀)/2. At z=t'=1 the u label contributes 32. Use the smaller of these two alternatives.

## J when S contains z

All 28 such rows have U=0 and the first half-rank of B₀ at least two. At fixed u complete the v,z pair on each class. Let d₀,d₁ be the mean discrepancy weights over u on t'=0,1 respectively. Thus j=64+(d₀+d₁)/2. Both have floor d=g(C+B₀H), and d₁≥m(B₀)/2 since the two discrepancies on class one differ by a word of polar B₀. This also implies j≥72. For H zero or B₀, use d₀≥16,d₁≥l(B₀). For B₀=Q use d₁≥30 because multiplying C+QH by Q gives the volume, so at least two errors occur off the difference word.

### A mixed coefficient in the exceptional case

If B₀ has type 21, r=31 and H,V both have type 32, then j≥80. This follows already when C+B₀H is nonzero, since d₀≥8 and d₁≥24. Otherwise B₀ splits off from Q. Both B₀,H annihilate the radical direction of Q. For H contract C=B₀H in that direction and use injectivity of multiplication by a rank-four polar on linear forms.

Write the extra coordinate along the radical as a. On the six paired coordinates keep the notation Q,B₀,H. The coefficients of t'a in q and the v label before adding z are both one. For q this follows by nonsingularity, and the sum of the two polars retains rank two on restriction, so its residual radical vectors are global radical vectors. Let ε be the t'a coefficient in the z label. In either completed discrepancy the t'a coefficient has quadratic part

    Q+H+εB₀.

Indeed the global fourth part is the divided square of the global index polar plus the product of the two global label polars. The terms mixing a with the six coordinates vanish in those polars.

On t'=0 either the two discrepancies differ by a nonzero affine function, or they agree and have degree at most three. Thus d₀ is zero or at least sixteen. In the zero case the a coefficient on t'=1 has precisely the quadratic part just calculated. If the discrepancy difference on t'=1 has weight at least 64 we are done. Otherwise it has weight 48 and descends to a word of weight 24 on the six coordinates with polar B₀. The a coefficient and its sum with this word both have rank four, so each weighs at least 24. Hence at least twelve a coefficients are one off the difference word. This gives d₁≥24+12 as required.

## F prices and active derivatives

Let pᵢ,qᵢ,rᵢ be the weights of P,P+R,R on the inactive graph on t=i. Compute the first two from the recorded counts as in the [first comparison](bal_line.md), with reversed class order for the second projection. Split the known total r₀+r₁=wt K using the quadratic weights of polar B₀+Q and the weight triangles. At r=04, K is nonsingular and cannot have weight 128. Write s,l for the two common inactive zero counts, and n for the total active zero count. They are computed by subtracting half the sum of the three appropriate weights from the respective class or space size.

Let e₀,e₁ count the errors of E=A+qH₀ at the inactive zero labels and put e=e₀+e₁. Its residual top is f=C+QH. When a projection vanishes on the whole inactive class the other two coincide. Use g₆(Df) for their common polar D by multiplication by one plus the remaining label, or g(f) when all vanish. The code can drop this test for an affine remaining label. For r=04 and wt(P)+wt(P+R)=wt K on the inactive graph use e≥10. Indeed then the common zero set is K=0, and E agrees there with A+LH₀ of top Γ(q) globally. The sixth part of its product with 1+K gives the [ten-point Gram bound](allranks.md).

For H,V let a,b,c,d be 2 to their respective half-ranks before and after addition of Q, in that order. Put

    W₁=64(a+b+c+d),    W₂=min(W₁,128(a+b),128(c+d)).

Use 14(256−s−l)+28e plus the larger of

    (18s−W₂−36e₀)₊ + (18l−W₂−36e₁)₊,
    (18s−W₁−36e₀)₊ + (18l−W₁−36e₁)₊ + chord(n).

These are the [balanced replacement tests](balvar8.md), since both classes have nonzero matrix with distinct active frequencies on the inactive zero labels. The first permits full-class tests with either H or V by the free shear. The second uses restricted tests only. Before enumerating errors the check uses the weaker 7/9 absorption of the same bounds.

For active parity use the following rules.

* At fixed v, the u difference has sixth parts Uf,(U+Q)f on the two classes. Their sum is the volume, giving four points over both settings. For the v difference the sixth part is (B₀+Q)f on both classes at either fixed u. In particular B₀=0 gives eight points. These are the [first difference tests](balzero6.md).
* The mixed coefficient of active parity is PR plus a quadratic on the nine variables restricted to the active graph. When U=0 its fourth residual part on class one is QB₀. When B₀=0 it is QU on both classes. A nonzero such part gives eight, increased to twelve for types 12,21 of the other polar by the [rank-four dual calculation](balzero6.md). The product with Q is nonzero away from 03,30.
* At r=04 the v difference on the eight active variables has sixth part qΓ(q), giving ten points per u. At r=14 with U=B₀=H=0 the sixth part is KΓ(q). Indeed the global polars of L,H₀ contain the factor t so their product vanishes. The [six-form rule](lowzu8.md) gives ten per u since the symplectic trace of K is zero and K has rank eight.
* When U=B₀=H=0 and p₀=64,q₁=0 the two radical labels P on class zero and P+R on class one are nonconstant affine and zero respectively. In the mixed coefficient above the two cubic tops have form Q times linear forms differing by the slope of that nonconstant label. Indeed the quadratic correction on the graph has common cubic top. A nonzero product gives at least 24 errors by splitting along its linear factor, since the section difference has rank at least four. If precisely one of r₀,q₀ equals 64 then the slope is nonzero on the radical, so at least one of the cubic tops gives 28 by rank six. The other class still gives four by the v differences.

## Coupled differences when U=0

Use the [simultaneous X differences](gram8.md) in the v direction at each fixed u on all eight x coordinates. In that calculation M is now L and the z label is H₀+tu. Write Y for the common residual polar of the auxiliary quadratic in the vz coefficient. Use exactly the type triples for Y,Y+B₀,Y+H,Y+V as in the [preceding check](detline1024.md), with B₀ in place of U there.

The discrepancy V' of the difference test has fourth part Γ(L)+L∧Y_global, where L and Y_global denote the two global polars in this expression. Use a weight bound ν of twice the table minimum for g(Γ(B₀)+B₀Y). Also use 16 or 30 at global ranks six or eight of L, by the volume test on four parallel six-flats or the [twisted bound](twisted8.md). At r=31 and wt K=64, take at least y₀=4 of these errors on K=1. The rank-six part splits from K, so this section has nonzero fourth part by the volume test. Otherwise take y₀=0.

For O=1+L+H₀+tu+Y_global take a lower bound ω on its weight on K=0 by adding the weight minima for O,O+K, subtracting wt K and halving. The residual polars to use are Y+V and Y+H+Q. Each weight has a floor twice its residual minimum or the eight-bit minimum at the residual rank. This already gives 32 at wt K=64 when both residual polars are nonzero.

Write E* for twice e plus the number of inactive P ones off K. This is the sum over both u of the inactive errors off K. Adding the simultaneous tests gives the X parity count floor

    max(active floor, 2ν−E*, 2(ω+y₀)−E*, ceil((2ν+2ω+2y₀−E*)/2)).

When S contains z add triangle estimates for both classes of J, again with the pair v,z. With the same three edge sums tᵢ as in the preceding check, replacing its U by B₀, the count over both fixed u is at least

    ceil(Σᵢ [(tᵢ−d₀)₊ + (tᵢ−d₁)₊]/2).

This follows by convexity in each discrepancy weight. At a fixed sum choose d₀,d₁ as close as permitted by d₁≥max(d,m(B₀)/2). Use the floor on j for the sum 2(j−64), since increasing j by one adds 56 and recovers at most three parity charges of 12.

## Four end cases

The verifier leaves four rows, all with S independent of z. We handle them in printed order.

### First row

The residual polars all vanish. The type r is 13. Both radical labels vanish, so P=tR on nine bits. Indeed P is zero on class zero and P+R is zero on class one. Write the eight coordinates in paired blocks of six and two. The polar of L is a symplectic pair with factors t and a, complementary to that of K. Since K has weight 112 we may use K=Q₆ on the six coordinates alone, hyperbolic of weight 28. In the remaining two bits we allow affine changes of origin.

On K=0 the inactive constant is the word D=A+LH₀, and on K=1 this is the active sign exponent at zero label. It has global fourth part Γ(q), because the two residual polars of L,H₀ vanish. Write e=wt(D on K=0). Use the absolute unnormalized eight-bit transforms of the signed indicator on K=1. The zero-label test costs at least 512. In detail the magnitudes have a common residue 0 or 4 modulo eight. Modulation changes the negative count by a multiple of four, by the quadratic weights and degree at most seven of K times D times a linear form. With mean square 112 the mean magnitude is at most 10 by the chords through 8,16 or through 4,12. This gives 16·112−128·10.

Here j≥68 by the J comparison. The price is at least

    56j + 14·112 + 12·8 + 512 + 28e + Σᵢ(144−36eᵢ)₊.

Thus j≤68+48/56 and e≤9. In J the zero class must have S=0, since the other alternative costs at least 36+40. The paired class costs at least 52 and the zero class at least sixteen. Hence all zero-class labels vanish. Translate z by an affine function to make P'=t'z. This leaves K unchanged and retains the degree and common-cubic rules for the two constants. Now S=t'a after adjusting the second affine origin. The label L can use only the two pair coordinates up to constants. Indeed P=tR and P'=t'z have affine difference, so the slope of L on the six coordinates vanishes.

At z=0 the paired discrepancy is B. On t'=0 the two six-bit sections of B each weigh at least eight. On t'=1,a=0 its section also weighs at least eight. The first two weights contribute in full and the last with coefficient one half above 48. They are even, so all equal eight. As in the [scalar type 13 proof](scalar1024.md) the three sections coincide. Their differences have degree at most two, and no four-flat can contain a weight-eight support with nonsingular second moment and zero first moments.

Consequently on the four pair settings D has a common six-bit word plus a multiple of Q₆ and affine terms, with the four multipliers summing to one. Indeed B has this property by the fourth part, A+B has degree at most two and LH₀ is affine on each six-bit section. Each section has odd weight on Q₆=0 by the volume coefficient. Since e≤9 and nonzero affine differences weigh at least sixteen there, all four restrictions coincide in one singleton. Every section difference is thus zero or Q₆. On Q₆=1 the signs factor as a common six-bit sign times a nonsingular two-bit quadratic sign. Adding q makes the latter affine. The [singleton transform calculation](check_sixsign8.py) and the two-frequency bound in the scalar proof now give zero-label price at least 960 instead of 512, a contradiction.

### Second row

Here B₀=0, U=Q and we may take H=0. Translate z so R=z. On the inactive graph the P ones are contained in the R ones, and on class zero the labels agree while on class one P is zero. Hence on the active graph PR=tR. The charged base 56·70+14·120+28·10+12·20 leaves 136.

Write the active mixed coefficient as PR+Y, Y quadratic on nine bits, as in the [global coefficient test](balzero9.md). Put Ω=Y+tR. On R=0 every Ω one forces a parity point or an inactive constant error, because the two inactive labels vanish there. Even using only the first two base terms, 64 such charges of 12 exceed the ceiling. Thus Ω vanishes there by degree. It is R times an affine word on x. On active R=1 we have a nonsingular quadratic zero set of size 136. A nonzero affine word has at least 64 ones there, again impossible. Thus Y=tR.

The label S is zero. A nonzero affine S would give at least 80 in j. For a nonconstant slope independent of t, its one half costs 64. In its zero half the paired class alone adds sixteen and the other class has nonzero fourth part. For a class selector use the lower bound 30 or 40 on the other class. The mixed coefficient in Z has the polar of tR. Its z coefficient is therefore one on exactly one class. On the zero class this would force at least 128−2j₀ parity points. Indeed for each x choose the z with mixed coefficient one. Any x where J does not vanish for both u at that z contributes at least half to j₀. On the paired class choose instead z where P'=0. The resulting mixed coefficient is quadratic of polar Q, hence has at least 56 ones, and only the paired discrepancy points can remove them. As j≤72+24/56 and j₀≥30, either alternative exceeds the residual allowance of 136.

### Last two rows

Here B₀=Q and U=0. Take H=0 by shear. The active zero label occurs on a single six-flat of size 64 in class zero. Indeed K has weight 64 with zero residual polar, P vanishes on class zero and all 64 ones of K are there by the recorded counts. The factors of K are symplectically paired since r=31. Consequently q has rank six on this flat. The actual sign exponent A+(1+q)H₀ retains the divided square of this rank-six polar in degree four.

Its six-bit absolute Walsh mean is at most seven. To see this, all transforms have common residue zero or four modulo eight by degree. At residue four the chord through 4,12 at mean square 64 gives seven. At residue zero, divide by eight and reduce modulo two. This gives a nonsingular quadratic. Indeed integer character expansion gives degree at most two, with mixed coefficients the support moments on two coordinates, the matrix dual to the divided square. Thus at least 28 magnitudes are multiples of sixteen. Their squared distances to eight are at least 64 each. With mean square 64 the mean is at most 8−28/16. The signed flat has the same absolute mean after extension by zero to eight bits. This gives price at least 16·64−128·7=128 in place of zero from the chord estimate. The margins 48 and 104 are both smaller.

## Reproduction

    g++ -std=c++17 -O3 -march=native check_bal_line.cpp -o line
    g++ -std=c++17 -O3 -march=native check_detline_tail1024.cpp -o dettail
    ./line | ./dettail
    python3 check_sixsign8.py
