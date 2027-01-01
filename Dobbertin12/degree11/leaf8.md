# Weight 1088 with constant matrices, from thirty rows to eight

Start with the [25 two-label and five three-label profiles](pairj1088.md). Prices here use 28j units with ceiling 3264. A parity occurrence costs six, raised to seven on active groups where no frequency estimate is used. In the [parallel-plane test](plane1088.md), write U for the correction on a pair with F labels P,R. Thus the active paired bit is PR+U. The [checker](check_leaf8.cpp) records allowable parallel planes using the earlier scalar rows and inequalities. It uses integer units one thousand times finer.

## Two independent labels

The earlier rows have independent polars. Use M=(P,R,0). The [integer comparison](check_gram8.py) ignores the two cases previously excluded by hand. All 25 other rows have just one acceptable assignment of parallel scalar data, with W₀=U+P+R of profile 40.0.136, necessarily T. Indeed on a fixed exterior slice count p active paired errors and d inactive U ones at P=R=0. Allow 12(p+d) in doubled slice pricing. An inactive A one on this group already costs 28. The earlier test's separate charges for A apply only to profiles outside our 25. Using twice the cheaper combined slice accounts for any difference between settings. Thus only that slice needs further analysis.

A nonzero exterior label of J costs j≥88 as before. Otherwise the paired coordinates agree with those of F since the null direction has zero polar. Apply the [triangle estimate](gram8.md) with the polar of Y equal to that of T+P+R. The three tops of Wᵢ+D are

    Γ(q+S),     S=P,R,P+R,

by expanding Γ. Here q is the polar of T. Every required triple contains a form of type 22 or one differing from q by rank at most two, so the same orbit enumeration covers all. Take the lesser of 28·88 and 28·64+B. This excludes nine of the 25 rows.

### Another parity test

For any one of the three nonzero label projections P take R as a complement. The identity U=T+P+R persists under changes of basis. Replacing R by P+R changes U by P by taking the integer second difference. At fixed exterior setting write the first difference of X along the P coordinate when the other bit is zero as 4P+8L modulo sixteen. Then L has fourth part Γ(P). Put K=T+P and I=L+A+T where A is the constant of F.

On K=0, each I one forces at least one further charge on this slice.

* At T=P=1 the active first difference of π is L+1+A. This lies outside all p indices because PR+U=(1+P)(1+R) on T=1.
* At T=P=0 and R=1 choose the other bit equal to A. Both F values are zero and the X/8 difference is L+A because U=1.
* At T=P=R=0, U=0. If A=0 use the same difference. Otherwise charge the inactive A error. The old d is zero.

The sixth part of (1+K)I is K(Γ(P)+C)=KΓ(K). When K has rank six this is a volume, so there are at least four ones by degree. Charging 48 in doubled slice units excludes six more rows. The ten intermediate scalar triples are printed in [the verification output](tail_checks.txt). No claim of realizability is made.

## Three independent labels

Number the eight original three-label rows from one in [the earlier output](extension_checks.txt), counting only the final block for paired J. The [five inputs](gram8_inputs.txt) give this number, a cap on p and the seven scalar projections in mask order. As before the cubic coefficient of π vanishes identically. Indeed it is affine and any nonzero affine restriction to T=1 has at least 64 ones. The margin in each case is below 384. Thus the two settings have identical paired coefficients of X/8 after removing the prescribed multiples of four.

### Rows 2, 3 and 5

The projections at masks 1,2,4 are T,E,P. The only rank-two polar is that of E. In all three rows P has type 23 and weight 96. E is type 14 in the first two and 13 in the last. P+E has type 32,22,32 respectively, with weight 128 in the middle row.

We claim j≥87. As in [the paired estimate](pairj1088.md) it suffices to consider J exterior label of weight 64 with polar E. For its paired D the fourth part on each of the three hyperplanes avoiding this six-flat is the restriction of C+qP. Indeed the paired basis projects to a basis modulo E, which restricts to zero as a two-form there. All three restrictions are nonzero. If even one is not decomposable the counts are at least 12,8,8 by the second Reed–Muller weight. This gives at least 14 off the flat and j≥80+14/2.

Suppose all are decomposable. Let U be the covector plane of E. For each nonzero a in U and corresponding symplectic dual vector v, contraction on the hyperplane gives q restricted there times P(v,·) restricted there. A nonzero such product cannot be decomposable by the rank-six argument at the end of [the balanced comparison](constbal8.md). Hence P(v,·) is proportional to a. By linearity the scalar λ is common to all a.

For symplectic U, split off this pair. The form P has no cross terms and λ must be zero since adding E raises rank. On the complementary six-space P and q+P then both have rank four. The dual of the restricted four-form there equals P+(1+tr P)q up to symplectic interchange, of rank four, contradicting decomposability.

For isotropic U take covectors a,b spanning it, with symplectic mates c,d. If λ=0, P involves neither c nor d. Adding ab to q+P preserves rank by shearing c by b. This contradicts the second half-rank dropping from three to two. If λ=1 the same reasoning applied to P preserves its rank upon adding E. Only row 3 is possible. But both a,b belong to the polar image of P. The weight-96 function P depends only on the four coordinates in its polar image, and the weight-64 function E only on a,b. Thus P+E has rank four on four coordinates and cannot have weight 128 on the full space. This proves the claim.

On the plane of masks 2,4 the parallel-plane enumeration gives p≥12,8,10 respectively. The inactive nonzero-label counts are 48,52,50. In rows 2 and 5 even the largest active group has size at most 50. Without frequency charges we obtain

    28·87 + 14(48+12) = 3276,     28·87 + 14(50+10) = 3276.

In row 3 the 52-point group costs at least 18·52−128√52. Thus 28·87+14·52+12·8+18·52−128√52>3264. These estimates also exclude every p above the caps.

### Rows 7 and 8

The inactive nonzero-label count is 72. Hence j≤80+4/7. The J exterior label vanishes by the 88 bound and its direction is mask 1, the unique affine projection. Write the internal coordinates a,b,c in directions 1,2,4. Then J=B+Lb+Rc+bc and D=B+LR has weight at most 33, as j=64+wt D/2. The margin above the old minimum j=72 and the inactive cost is 240. On the plane 1,2 we therefore need p≤20. The only parallel options have W₀=T or d=64. The latter requires at least six per index, exceeding 240. Indeed on a projected inactive zero at least one setting of c has F identically zero on the pair, or F is identically one and costs 28. The paired coefficient is independent of c.

So U has polar q+P₂ of rank two, where P₂ is the polar of the second projection. In (Z−r) the ab coefficient divided by eight modulo two is Y+cδ with Y of this same polar and δ constant. This follows from divisibility for X+Z at order four and vanishing of the X cubic coefficient modulo sixteen. At c=L it has polar q+P₂ or q, so it is nonzero at least 64 times. When D=0 the entire ab slice there has J=0. Its residual parity must have at least one error for each such occurrence. Thus we require

    28(64+d'/2)+14·72+6(64−d') ≤ 3264,     d'=wt D≥16.

Even d'=16 exceeds the limit. This excludes both rows and completes the three-label case.

## Two more exclusions by the minimum support

Of the ten two-label rows after the parity tests, both triples of types 31,31,22 are impossible. The projections P,R of type 31 each differ from T by the indicator of a six-flat. Write K₁=T+P and K₂=T+R. Their factor planes are disjoint since P+R has rank four. Their four-dimensional span splits off symplectically because P+R has type 22. More explicitly, q is the sum of the polar of K₁+K₂ on four bits y and a nonsingular form on four bits z. Each Kᵢ depends only on its own two factors by minimum weight. Write T=t(y)+b(z), translating z so b is the sum of two paired products.

The printed margins in units of 1/28 are 44 and 21.6 above j=72. They force the exterior label of J to vanish and wt D≤19. The fourth part of D is

    C+PR = Γ(q+K₁+K₂),

the z volume. Thus wt D=16 by the second Reed–Muller weight, so D is the indicator of one fixed z. Indeed the fourth part of an affine four-flat indicator determines its space of defining covectors by the linear factors of its top.

The nine y with K₁=K₂=0 form a three by three array. Their active points comprise the full label 11, of size 74 or 78. The inactive points have zero label. At most one of these inactive points has A=1 by the margins, since d in the earlier inactive test is zero. On these nine rows

    A = D(z) + Q(y,z) + T·L(y,z)

for a quadratic or lower Q and affine L. This follows from A+B having degree at most two and the two paired labels of J being T plus affine terms there.

The two t values group the rows into sets of sizes 4,5 or 3,6 in order t=0,1, by counting six or ten active z per row. For rows of equal t the difference of A on their common inactive z is affine in z. A nonzero affine word on either the six or ten points has weight at least two by the quadratic spectrum, and both sets span. Comparing with a clean row shows that even one error is impossible. Therefore on their common active z the two rows differ by a constant, since the difference of L is constant. The active signs in each group split as a product of y and z signs.

On the array t is affine since its quadratic part is that of K₁+K₂. Each y group thus lies in a three-flat. Arbitrary signed indicators of sizes 3,4,5,6 there have mean absolute unnormalized transform at most two. For size five use that odd magnitudes m satisfy 4m≤m²+3. For six, four of the eight magnitudes are 2 modulo four, as the two omitted points have nonzero xor. The other four are multiples of four, so 4m≤m² there and 4m≤m²+4 elsewhere. The smaller groups follow by Cauchy.

Every z row has odd weight in A by its z volume coefficient. Thus each z sign on the active set has odd negative count. Its transform is divisible by four by the zero xor of both quadratic level sets. Hence its absolute mean is at most 6/4 or 10/4 by Parseval. By the product formula and triangle inequality the 11 group has mean at most 2(6+10)/4=8. Replacing 8.5 and 8.7 from the previous chord estimates by eight saves at least 64, exceeding both margins. This leaves **eight** of the original thirty constant-matrix rows.
