# A single triple with pure quadratic terms on the other four bits

Use [the single-triple notation](triple.md) in rank four of weight 1280. For H=abc and nonconstant quadratic class maps, we show that the pure quadratic part on the four remaining internal variables must vanish in both F and J.

## Coordinates, types and prices

On each cell of seven internal variables v=(a,b,c), u=(u₁,…,u₄) write each polynomial as

    δ(v)+B(u)+M(v)·u+Lᵥ·v+Lᵤ·u+C,

where δ is the indicator of zero. As in the single-triple reduction we remove pure v quadratic terms relative to δ by translating v. B is a homogeneous quadratic with polar of rank 2g. We identify the polar with its alternating matrix, and write U for its image in the dual of the u-space. The class (B,M) is affine in x with common linear part of rank d in J and F. The projection of this linear part onto B has rank e. The coefficients L=(Lᵥ,Lᵤ) have degree at most two in x, with L_F+L_J affine, and C has odd weight. Constant linear changes of u,v and a shear adding a fixed linear function of v to u are permitted. Restore the representation by removing pure v quadratic terms again. The two translations differ by a constant, so the stated degree and difference properties persist.

Put r=rank(M mod U). In the [check](check_tripmix.py), type numbers 0 through 7 are as follows. The cost ceiling after the origin is 5808, with each unit of weight in J or inactive F costing seven. Here m is the minimum cell weight over L,C. The active F bound uses p, a lower bound on the weight of the next parity P, and the peak bound of [the two-triple argument](elliptic_pair.md).

| Type | g | r | m | p | active cost |
|---:|---:|---:|---:|---:|---:|
|0|0|0|16|0|176|
|1|0|1|32|0|32|
|2|0|2|48|0|0|
|3|0|3|56|0|0|
|4|1|0|40|4|56|
|5|1|1|48|4|56|
|6|1|2|56|4|56|
|7|2|0|52|6|84|

The check tabulates weights after normalizing a single class by completing the g pairs and reducing the remaining mixed matrix. In type 0 the optimal L,C are zero. Changing L costs at least 32 weight units, or 48 if Lᵤ≠0. In type 1 put M=αβ, with α a linear form on v and β one on u. The optimal choices are

    Lᵤ=β,   Lᵥ=cα,   C=c.

For Lᵤ=0 the smaller weight over C is always 48. All other nonoptimal L give 64.

For type 4 complete the pair B=u₁u₂. When M=0 the optimal L have Lᵥ=0 and Lᵤ∈U, with C=q(Lᵤ) the product of the two coordinates in U. The nonoptimal weights minimized over C are 56,64, with 64 required outside U in the u part. For M=αβ with β∈U, completion gives instead

    Lᵥ=α(q(β)+⟨β,Lᵤ⟩),   Lᵤ∈U,   C=q(Lᵤ),                   (1)

where the brackets denote the polar pairing of q. At type 5 the optimal L form an affine three-space and the next possible weight is 56. At fixed B,M, affine L on three index bits all of whose values are optimal force even parity of the optimal constant at types 0,1,2,4,5,7. Indeed if L is not injective its values occur evenly. Otherwise this is the check on affine three-spaces of minimizing L. Such a check on a normalized representative suffices, since translating the internal coordinates changes the optimal constant only by an affine function of L and the linear correction by an affine bijection.

We use two other elementary facts. A quadratic vector on four bits that is nonzero has support of size four or at least six, and at size four is constant nonzero on a plane. This follows componentwise since each scalar support has even size and sum zero, and distinct affine planes intersect in at most two points. If the sign of F in all cells uses only five fixed internal coordinates then the sum of the J and inactive F weights is below 662 by the [shifted Fourier estimate](ellfact.md).

## Active-cell improvements

For g=0 the quartic of P is

    Ω + ∧²M + abc Lᵤ,                                            (2)

where Ω is common to all cells and ∧²M is the tensor of two-by-two minors, with two v and two u coordinates. In the pair expansion of the sign the contribution of δ times each mixed monomial to abc times one u coordinate occurs twice and cancels. Thus p≥8 when (2) is nonzero.

Let c(k) denote the following bounds for sixteen times the mean absolute signed character sum on k distinct index points, as in [the five-variable factor proof](ellfact.md).

    c(0),…,c(10) = 0,16,16,24,32,32,38,40,43,48,48.

The contribution of any one active cell to the total charge is at least

    12p + 32 E(18−sX),     s=(−1)^F,

with expectation inside that cell. For a type 1 cell, project the internal Fourier expansion of s to the two u frequencies Lᵤ+β and Lᵤ. These projections are s restricted to α(v)=1 and α(v)=0 respectively, extended by zero. The first consists of two coefficients of magnitude 1/2, the second of eight of magnitude 1/4, by summing the triple indicator on the two planes. Each contributes separately a nonnegative deficit, by restricting 18−sX to the corresponding plane. The first contributes at least 9−2·8/2=1, giving the baseline 32. For any k such cells with the same Lᵤ the second contributes in total at least 9k−c(k). Indeed for each of the eight frequencies the sum of the magnitudes of the normalized cell coefficients of X is at most c(k)/2.

Consequently if a,b,f,h count active cells of types 0,1,2,3, one may add to the table prices

    min(96(a+b), 96(b+f+h)+min_{0≤k≤b}(θ(k)−96k)),
    θ(k)=32 max(0,9k−c(k)).                                    (3)

If Ω has a nonzero component with two v and two u coordinates, all type 0,1 cells have p≥8. Otherwise types 2,3 have p≥8 and type 1 can avoid this only at a common Lᵤ. Use θ on the k cells avoiding the parity charge.

For g=1 with a fixed B the active price increases by at least 56 whenever the pair

    (M mod U, Lᵤ mod U)                                         (4)

differs from a fixed pair common to the cells with this B. To see this, take B=u₁u₂. The top of P is abc u₁u₂ by the sign expansion. In its quartic part, the coefficients on terms with uⱼ for j=3,4 times abc, or times u₁u₂ and one v coordinate, are fixed terms plus precisely the components of (4). This follows by the same pair expansion as (2), using also the product of B with a mixed term. If any such coefficient is nonzero, restrict the other radical bit to each of its two values. On each six-space the weight is even, and the sum of the support points is the unit vector in direction j by the quintic term. Weight two would make the support a line in this direction, giving independence from uⱼ and contradicting the quartic coefficient. Hence p≥8, giving the increase by 14p.

## Initial enumeration

Call a class low if B=0 and high otherwise. For either bit the low classes occur on no indices or on 16/2^e indices. Each individual class occurs 16/2^d times. Let j,f be 1 if J,F respectively attain B=0, and 0 otherwise. The check relaxes the high classes to type 4. For J use type 1 on the low indices allowing one class of type 0. For F allow at most one type 0, and use types 1 or 2 on the other low classes, since replacing type 3 by 2 is harmless in (3). Assign the [parallel counts](elliptic4.md) in all orders, applying (3). If e=1 and f=1 the low indices are a hyperplane and must contain two or four inactive indices. The case e=0, j=f=1 is covered by [the mixed-matrix comparison](mixed.md) and [the one-direction argument](triple_one.md). Only the following rows survive. The last column is the remaining allowance, with the J minimum as yet uncorrected for parity.

| d | e | j | f | allowance |
|---:|---:|---:|---:|---:|
|1|0|1|0|880|
|1|1|1|0|432|
|1|1|1|1|656|
|2|0|1|0|432|
|2|1|1|1|400|
|2|2|1|1|144|
|3|0|1|0|208|
|3|1|1|1|432|
|4|0|0|1|96|
|4|0|1|0|96|
|4|1|1|1|208|

We treat d≥2 first.

## Constant pure part with d≥2

When J is high throughout it costs at least 16·40·7. Hence F must attain the zero class as otherwise even six inactive weights 32 are too large. All J classes are type 4, since otherwise the projection M mod U is nonzero at eight or more indices, or the constant pure part has rank four. Thus the common mixed direction has image in U, and all F mixed matrices have image in U as well. The projection Lᵤ mod U must vanish on J by the charge for a nonoptimal correction. Hence it is affine on F. If nonzero there, it is nonzero on at least two inactive indices and adds at least 2·16·7, exceeding 96. This leaves five internal coordinates, impossible.

Suppose J is low throughout and F high. Then J must contain the zero class and all its other classes have rank one. Indeed omitting zero or introducing a rank-two or higher class adds at least 16·7·(16/2^d), more than the respective allowances. In a linear space of rank at most one the nonzero matrices share one factor, by considering sums.

If α is common and β varies linearly, the discrepancy (Lᵤ+β,Lᵥ mod α) is quadratic. Any nonzero discrepancy adds at least 4·16 in weight. Otherwise the optimal C is a linear coordinate of Lᵥ throughout, so odd parity requires a flip of weight cost at least 64. Both exceed 432 in cost units.

For common β and varying α we have d≤3. The optimal Lᵤ is β[α≠0]. In d=3 the indicator has degree three, forcing at least two departures by degree, more than the allowance. In d=2 any departure from that prescription occurs at least four times and is too costly. Some Lᵥ departure or wrong constant is necessary too. Indeed under optimality the sum of Lᵥ on each parallel plane is zero since it is zero on the zero-class plane and Lᵥ is quadratic. Thus C sums to zero on each plane. A departure with the specified Lᵤ costs at least 32 in weight, leaving at most 208 of the original 432.

Now the common high pure part of F must have rank two. If β lies outside U then (4) varies through four different projected matrices. At least six active cells therefore add 56 each. If β lies in U then the projected matrix is constant and must be zero, since otherwise all six inactive cells add at least 8·7. The projected linear term Lᵤ mod U is affine on F and any nonzero value costs at least 2·24·7 extra by the inactive indices. The five-coordinate bound again finishes.

## Variation of the pure part with d≥2

First suppose e=2. Then d=2, and J must have one zero class and three type 4 classes by the 144 allowance. The three nonzero pure forms, all of rank two, have the shape pq, pr, p(q+r) on three independent coordinates, up to linear terms. Indeed the supports of two decomposable alternating forms with decomposable sum meet in a line. The three mixed matrices can simultaneously be removed by a shear. For each v coordinate, the two corresponding rows lie in ⟨p,q⟩, ⟨p,r⟩ respectively and their sum lies in ⟨p,q+r⟩, so the rows have the form sp+tq and s'p+tr. Shear the coordinates p,q,r by t,s,s' times this v coordinate.

On the zero-class plane every correction is optimal by the allowance. Thus L is affine on each parallel plane, since the quadratic part in the plane directions is the same on all four. A departure from an affine set of optimal linear parts on another plane occurs at least twice if at all, impossible. Hence every correction is optimal. The linear parts of L along these four planes sum to zero, by degree at most two. In the u support bases just displayed, the second rows of the three linear parts are therefore identical, and the first rows sum to zero. The parity of C on each such plane is the determinant of its two rows by the product formula for q. These three determinants sum to zero, a contradiction.

Now let e=1. The low classes of each bit run over a coset of the same mixed direction K of dimension d−1. The high pure form is common. The following further F minima from the same calculation are useful. The column b assumes the F low image contains zero with b other classes of rank one, the rest relaxed to rank two. The last column drops zero.

| d | b=0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | no zero |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2|1840|1824| | | | | | |2016|
|3|1568|1808|1824|1824| | | | |1792|
|4|1792|1680|1792|1680|1808|1936|1968|1936|1792|

In d=2 the allowance 400 is smaller than the 448 for a missing zero or a higher rank in low J. The same conclusion holds in d=3. Indeed such a change costs at least 224 above the baseline 3808, leaving at most 1776 for F. So F would contain zero and K would have no rank-one member. This rules out J containing zero, since then all three nonzero K members would cost the increase. If low J misses zero, all four matrices must have rank one. Their pairwise differences all have rank two, so their four left factors are distinct nonzero vectors, and likewise their right factors. Each set spans dimension at least three. The sum of the four matrices is zero, so the two row spaces of the matrices of four factors are orthogonal in dimension four, impossible.

In d=4 the baseline J price is 3920. A missing zero or a higher rank adds 112 apiece, leaving room for only one such change. If low J contains zero and six rank-one members, then K has at least six rank-one members and F is unaffordable by the table. If low J is an affine eight-set of rank-one matrices, its directions also all have rank at most one. Otherwise a rank-two difference would pair all eight matrices into sums equal to it. All matrices would lie in the corresponding two-by-two block where there are just six ways to choose a rank-one matrix whose sum with a fixed invertible matrix has rank one. This count follows by taking the identity and writing the rank-one matrix as xyᵀ with x·y=1. Again F is unaffordable.

Rank four for the common nonzero pure part costs an extra 8·12·7 on J and is impossible. Thus in all three dimensions low J equals K and the nonzero elements have the form αβ, sharing a common factor. In d=3,4 the F minima are now at least 1792, leaving at most 208 and 96 respectively. Consequently every high J class is type 4, as a nonzero projection modulo U would cost at least 4·8·7. Thus all β lie in U. In d=4 this forces β fixed and α varying in three dimensions. Optimal Lᵤ on the low half would be β[α≠0], impossible by degree. A departure costs at least 112.

For d=2 write K=⟨αβ⟩. A nonzero high projection on J is either constant and nonzero, costing at least 8·8·7, or varies, costing at least 4·8·7. The latter requires β outside U. It forces at least one projected nonzero F class on the high half, and different values of (4) on the two high classes. If the F low image does not contain zero, 224 already exceeds the allowance above 3584+2016. Otherwise the low classes of F are 0,1. Checking the two count lists shows that the only assignment leaving 224 or more is (3,1,1,1), ordered by the low classes and then the high classes. Now at least three high active cells add 56 each by (4), and one high inactive cell adds at least 56. Together with 224 this exceeds 400. Thus all high J classes are type 4 here too.

In d=2,3 shear u to remove one high mixed matrix of J. The high matrices now run over K, and low J still runs over K as before since the shear does not affect the low mixed matrix. The pure pair can be written u₁u₂. Use coordinates z for K so that the mixed matrix is the same αβ for both values of the high-half indicator. Formula (1) applies to high optimal corrections.

### The parity contradiction in d=3

Write t for the last index bit, so each class is a pair differing in t. At most one linear correction can be nonoptimal since each departure costs at least 16 weight units. A wrong sign at any optimal value is too expensive. The zero pair is optimal. On the low half, a single departure at type 1 would have to cost exactly 16 and so change Lᵤ from β to zero. This would make the difference in Lᵤ along t nonzero at just one z, impossible by affineness. Therefore low J is optimal, and its Lᵤ is constant on each pair.

On the high half the difference of Lᵤ along t is now constant, say h, by affineness across both halves. The prescribed high Lᵥ has difference α⟨β,h⟩ along t by (1), affine in z since one factor is fixed. The actual difference is affine too, ruling out a single departure at a high cell. Here a single departure could only change Lᵥ as a change outside U costs 24, and the t difference of Lᵤ is in U by the entirely optimal pairs. Hence all corrections are optimal.

If α is fixed and β varies, the low C is a coordinate of Lᵥ and has even weight on three bits. On the high half the difference of C along t is q(h)+⟨Lᵤ(z,0),h⟩, using the high restriction. Its sum over z vanishes because the sum of Lᵤ(z,0) over z is the same on both halves and the low value is linear in z.

If β is fixed and α varies, the low t difference of Lᵥ is an affine function of z, zero at z=0, taking values in ⟨α(z)⟩. It is therefore εα(z) for a constant ε. Its linear part equals that on the high half, forcing ε=⟨β,h⟩. The low C has parity ε since exactly three α are nonzero. On the high half the same sum of Lᵤ over z now equals β, giving high parity ⟨β,h⟩ as well. Either way C is even.

### The parity contradiction in d=2

The sum ν of L on each of the four parallel planes is the same. We claim J requires at least 32 weight units over its minimum. Otherwise the zero plane is optimal so ν=0, and any linear departure on another plane occurs at least twice by affineness. All corrections must be optimal. Both low planes have even C parity. The linear parts along the two high planes of Lᵤ coincide since the two low Lᵤ are constant, and the four linear parts sum to zero. Thus q(Lᵤ) has the same parity on both high planes, a contradiction.

This leaves only F low classes 0,1 with counts (3,1,1,1) as above. The remaining allowance is at most 176. In fact ν=0. If nonzero, one departure on the zero plane costs at least 32 and leaves room for at most one more departure in a different plane. The common sum ν must have zero u component. A nonzero u component requires a departure costing at least 48 on the zero plane and another costing at least 16 on the type 1 plane, exceeding 400 in scaled units. At least one of the high planes is entirely optimal. On that plane (1) makes Lᵥ affine in Lᵤ, forcing νᵥ=0 as well. Now on the F plane of type 0 all three inactive corrections are optimal. The sum of L_F there is ν since L_J+L_F is affine. The remaining active peak is therefore at frequency zero, adding 224, impossible.

## One-dimensional images

There are two parallel index hyperplanes. One has four inactive points, which span it, and the other has two. The J low class must occur. If both J classes are low, F is high throughout and costs at least 2240. This forces J to have types 0,1. If J has a high class, F must also have at least one high class, and costs at least 2016 by (3) and the count lists. Hence J must have a zero class, and its other class can only be 4 or 5. Type 5 would give J cost 3584 with at most 208 left above the F minimum. All corrections in type 0 would be optimal, forcing affine L on type 5. A departure from the optimal affine three-space would occur at least four times at weight cost eight each, impossible. The optimal constants would have even parity, and a wrong constant alone costs 32 weight units, too much.

For J types 0,1 or 0,4 an extra 64 or 48 weight units, respectively, is required. Indeed if L is nonzero on the zero-class half there are at least two departures costing 32 each. Otherwise L is affine on the other half, so a departure from the affine optimal set occurs at least four times, costing sixteen each. If all L are optimal, C requires a wrong constant, giving the stated bounds.

The check now gives the following list. For J of types 0,1, F has a fixed nonzero B and the two projected mixed ranks differ by at most one. For J of types 0,4, normalize its nonzero pure pair and shear away its mixed term. When F has one low class and one high, the high pure part is this pair, and the two mixed matrices coincide, so the low rank drops by at most two after projection. If both F classes are high then their pure forms differ by rank two. These necessary tests suffice.

| J | F ordered by four then two inactive points | allowance |
|---|---|---:|
|01|44|432|
|01|45|320|
|01|54|208|
|01|55|96|
|04|04|288|
|04|14|288|
|04|15|176|
|04|24|96|
|04|41|32|
|04|42|320|
|04|44|96|
|04|52|96|

### J of types 0,1

In row 44 the mixed direction αβ of J has β∈U. The projection of Lᵤ outside U vanishes on J, since otherwise at least four departures cost 32 each in weight and J alone costs at least 7·512. Thus on F that projection is affine. If nonconstant, it costs at least 2·24·7 on inactive indices and at least 4·56 on active indices by (4), exceeding 432. A constant nonzero projection is even more expensive on inactive indices. A zero projection leaves five internal coordinates and J plus inactive F weights at least 448+240, impossible.

In rows 45 and 54 the projected matrices in (4) differ between the halves. At least four active cells therefore require an additional 56, excluding 54. This leaves 45 with at most 96 spare, just as for 55.

Here J can spend less than 78 weight units above its uncorrected baseline. Its L vanishes on the zero half. Otherwise exactly two departures at cost 32 each are affordable there, and they are equal since L sums to zero on a hyperplane. On the other half all L must be optimal. Their optimal C is a linear coordinate of Lᵥ, hence even on three bits. On the zero half the two equal departures also give identical minimizing constants, and a wrong constant is too expensive. This proves the assertion.

Now L is affine on both halves in each bit. In 45 the four inactive type 4 cells must have optimal corrections since one departure would cost 112. They force all four active type 4 cells into the affine set of minimizing corrections as well. At any such active cell the zero-frequency estimate gives an extra 176 over the table price. This estimate can be added to the increase in (4) with a deduction of eight whenever both were used on one cell, since 12p replaces 14p on the increase. The contradiction follows already from one cell. In 55 at most one of the four inactive corrections in the first half can be nonoptimal, at weight cost eight or more. Three optimal points force another optimal point on their affine plane, necessarily active. An active type 5 optimum costs an extra 104 by frequency zero, again impossible.

### J of types 0,4

Use the normalization with no J mixed term. We first show L_J vanishes on type 0. The overall allowance there and on type 4 together is less than 94 weight units above the uncorrected J minimum. A nonzero L on the zero half would therefore require precisely two equal departures at weight cost 32 each. They are in the v direction, and the resulting nonzero quadratic part on three bits forces a nonzero v component on the type 4 half too. This requires at least two more departures costing sixteen each, impossible. A wrong constant on the zero half would cost 96. Thus the linear corrections are affine on both halves in each bit.

If the type in one half is fixed and the correction linear in the internal variables is affine in the index there, the check gives these additional F lower bounds.

| Type | two inactive | four inactive |
|---:|---:|---:|
|0|1504|1824|
|1|640|1248|
|2|672|1344|
|3|784|1568|
|4|896|1344|
|5|1008|1568|
|6|1120|1792|
|7|1232|1792|

For rank h of the affine correction, split eight positions into 2^h groups of size 8/2^h. Assign the inactive points to these groups in all counts, with at most three per proper group. For each group with n inactive and k active points of common minimum weight b over the constant, use

    7nb + max(14pk, 12pk+(544−9b)k, 12pk+9(64−m)k−16c(k)).

The last term uses a shared peak frequency. Assign distinct L to the groups by dynamic programming, keeping the cheapest total for each multiset of filled inactive counts as the list of linear parts is scanned. The two half bounds can be added since the zero-frequency estimate is applied in aggregate.

The F allowance is 2336. Thus row 04 fails. In rows 41 and 44 there is at most 96 spare over the prices including (3), forcing all four inactive type 4 corrections to be optimal. As above this gives at least one active zero-frequency increase of 176. Similarly in 52 there is room for at most one type 5 departure on the four inactive points. Three optima force a fourth on an active point and the increase is 104.

Consider 14 and 15. The first half has allowance at most 1440 by the second half price. We show this is insufficient. For its type 1 terms write M=αβ and project the linear corrections modulo the direction of α, centering at an optimal L. A projected zero gives an optimal L and on an active cell its zero-frequency price is at least 256. A repeated active projection gives two equal available peaks because both frequencies in each coset modulo α are peaks. This costs 256 above the two baseline prices of 32.

If at least three inactive points are optimal then the affine projection is zero on at least one active point and takes some value on at least three active points. With all four inactive points optimal all the active points have zero projection too. With exactly three, the three equal nonzero projections give a common peak charging at least 3·288−384 on those three points alone. Both alternatives exceed 1440 including the inactive cost. With two inactive optima, the projection takes at most four values, so the four active points either repeat one or include zero. This costs at least 2·7(32+48)+4·32+224=1472. With at most one inactive optimum the only possibility within 1440 is exactly one optimum and three linear parts of weight 48. These three have Lᵤ=0, the optimum has Lᵤ=β. Thus among the active points there are three with Lᵤ=β and one with Lᵤ=0 by the affine triple sums. The three incur θ(3) in addition to their primary charges, while the fourth has a quarter coefficient at zero. This costs at least 7(32+3·48)+3·32+96+112=1536.

Finally consider 24 and 42. The shared mixed matrix on F has image in U since the high type is 4. On J the projection Lᵤ mod U vanishes since otherwise four departures in the high half cost 24 each, exceeding the available weight excess. On F the projection is therefore affine. If zero, only five internal variables occur, impossible. A nonzero projection costs at least two inactive departures, each at weight cost 16 in type 2 or 24 in type 4, so only 42 remains. Its allowance of 320 now permits at most one departure from optimality among the four inactive type 4 positions. Indeed two outside U alone cost 336, and any further departure after the two projected departures costs at least 112. Thus at least three are optimal and give an active optimum, adding 176 beyond the at least 224 already required. This finishes all nonconstant cases in which B is not identically zero in both maps.
