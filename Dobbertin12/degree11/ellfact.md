# Excluding the five-variable factor in rank four of weight 1280

Continue with [the seven-bit notation](elliptic4.md), the [active cell peak bound](elliptic_pair.md) and H=aQ with Q=z₁z₂+z₃z₄. The other two internal coordinates are y₁,y₂. We first show that neither J nor F has any quadratic term involving z and y, or both y coordinates, within any internal cell. We then exclude the remaining terms by comparing the frequencies on the two layers.

## Cell data and two finite filters

As in the two-triple argument remove quadratic terms in the span of the derivatives of H by affine translations of internal coordinates depending on x. The two translations differ by a constant. In the resulting representation of each bit the polynomial on one cell is

    aQ + B(z) + aV·y + zᵀDy + t y₁y₂ + L·(a,z,y) + C.

Use the five coefficients of z₁z₂,z₁z₃,z₂z₃,z₁z₄,z₂z₄ for B, in that order. Write λ=(D,t) and s=(B,V). The maps (s,λ) are affine in x, with common linear part of rank d. The projected linear part for λ has rank e. As before L has degree at most two in x, L_J+L_F is affine, and each C has odd weight.

Use the cost in [the peak argument](elliptic_pair.md), with ceiling 5808/7. The [check](check_ellfact.py) multiplies charges and allowances by seven. The inactive F and all J charges include the bit weight, whose minimum over L,C is m. An active cell has charge at least

    max(2p, (12p+max(0,320−9m))/7),

where p is any lower bound on the active next parity weight. This uses β=1−m/64 in the peak argument. At frequency zero one can replace 320−9m by 544−9b where b is the minimum weight at the given L over C. In combining this bound with 2p select just those zero frequencies for which the new bound is needed.

For λ nonzero the check gives m≥40, p≥4 by the seven-bit moment bound. When m=44 one has p≥8. At m=40 there are exactly two optimal linear corrections, and t=0 with D of rank one. Outside this λ type one has p≥6. Here a linear change preserving H can make zᵀDy=z₁y₁, followed if necessary by restoring the representation. Indeed the symplectic group of Q is transitive on nonzero linear forms, and changing Q by a linear term adds only terms in the removable subspace. In those coordinates the s giving m=40 form precisely the subspace with possible terms z₁z₂,z₁z₃,z₁z₄,ay₁. The two optimal corrections do not differ by a alone. These statements are also checked directly. For any nonzero λ with m=40 the linear corrections of cost at most 48 lie in an affine space of dimension at most three.

For λ=0 use the following table. The two ranks refer to the polar forms of B and B+Q, in either order. The p column gives the basic moment bound.

| Type | Ranks | V | m | p |
|---|---|---|---:|---:|
|0|0,4|zero|24|4|
|A|2,2|zero|32|0|
|B|2,4|zero|40|4|
|C|4,4|zero|48|0|
|V|0,4|nonzero|32|4|
|D|2,2|nonzero|48|0|
|E|2,4|nonzero|48|4|
|G|4,4|nonzero|56|0|

On fixing x and a, the quartic part of each next parity on six variables is Ω plus the divided square of the polar form of that section. Here Ω is common to all sections of both bits by [the parity argument](factor8.md). These six-variable parts are preserved by the translations used here. Thus when Ω=0 use p≥8 at C,G, and when Ω≠0 use p≥8 at A,D, since each of the two nonzero quartics costs at least four. Also when Ω≠0 add 48/7 to the inactive F or J charge at 0,V. On their zero-polar section the bit is either zero, forcing four next-parity ones off its support, or a nonzero affine function costing at least 32 on top of the other section's minimum 24.

The following details specify the finite filters in the check.

1. Each class occurs r=16/2^d times. When λ reaches zero it does so S=16/2^e times, otherwise take S=0 for that bit. For J charge 40 on 16−S indices, 32 on the others allowing up to r of these the lower type 0 charge. For F use the [index count lists](elliptic4.md). At each count n charge the minimum of n times the inactive plus (r−n) times the active charge over permitted types. Allow S/r classes at λ=0 with at most one of type 0, all others at λ≠0. For each possible location of type 0 assign the remaining zero-λ slots by sorting their differences from the nonzero-λ bound. The surviving possibilities have e=0, or e=1 and both λ maps reach zero.
2. If both maps reach zero, their s images there are parallel affine flats of dimension d−e in seven bits. Enumerate their common direction and both cosets. Each subspace is constructed by appending a vector larger than the previous span and least in its coset. This is exhaustive by removing the highest pivot. For the two λ-nonzero halves when e=1 use the same relaxed charges 40 and 8 throughout. For F, to minimize the total for a given count list, assign the largest n to the smallest difference between inactive and active charges, and so on.

## Nonconstant λ

After the filters Ω=0. The following table lists the λ-zero classes of J and F and the remaining allowance in sevenths. Each λ-nonzero half has eight cells.

| d | J | F with allowance in sevenths |
|---:|---|---|
|1|0|0 (48), A (304), D (208), V (112)|
|2|0A|0A (128), DV (48)|
|2|0V|AD (144)|
|3|0VVV|ADDD (96)|

The common nonzero λ must allow m=40. Otherwise J costs an extra 32 and F at least another 24, since each nonzero-λ cell then costs at least four more. Normalize its cross term to z₁y₁. In d=3 the two independent V directions on J force V to include y₂ in four cells of the other half, costing at least another 32, impossible. The assertion about V directions is unchanged by this normalization, since the transformation on y is invertible and the z transformation does not mix in y. For d=1,2 the other J half must have m=40 throughout, since any larger minimum there costs at least eight more on a whole class.

Suppose d=1. In the type 0 half of J the weights at L=0,a and C=0 are 24,40 respectively, and all other linear choices cost at least 56. Departing from L=0 at all requires at least two positions by degree two on three bits. The allowance forces exactly two departures to a. This gives a nonzero quadratic part in the a direction on the other half too. Modulo the difference of the two optimal corrections there, this quadratic part remains nonzero. Thus at least two cells there are nonoptimal, giving another sixteen and exceeding 304/7.

So J has L=C=0 on the type 0 half, and L is affine on the other half. All optimal corrections there would force even weight of C since L would take at most two values and each specifies its optimal constant. A wrong constant at an optimal L costs 48 extra. Any departure from the affine line of optimal L values occurs at least four times and costs at least eight each. Hence the F type must be A, with at most 80/7 left. The unique optimal L on that half of F is achieved at each inactive point because a deviation costs at least sixteen. The restriction of L_F to this half is affine whichever half of J corresponds. If there are four inactive points they span the hyperplane, since the inactive set contains no affine plane. Thus every active peak there has frequency zero, adding 32 per cell above the baseline. If there are two inactive points, the affine L repeats a value and takes at most four values on six active cells. Two equal peak frequencies add at least (32/7)(2·8−8) by the shared-frequency bound. Both alternatives are impossible.

For d=2 the type 0 class of J has four points forming a plane. One departure of L costs at least sixteen and two would exceed the allowance. The sum of L over any of the four parallel planes is the same by degree at most two. If exactly one departure occurs on type 0 it must be to a. Then the sum over each m=40 plane is a, impossible since all those corrections must be optimal and their two possible values do not differ by a. Thus L vanishes on the type 0 plane, so its restriction to each parallel plane is affine. A departure on A or V must now occur at least twice, impossible. In each m=40 plane all optimal L would give even C parity, since affine L with at most two values repeats each evenly. A wrong constant at optimal L is too costly on every plane. Hence one m=40 plane has at least two departures, costing sixteen.

With this charge included the only remaining F count lists, ordered as in the table and then the two nonzero-λ classes, are (3,1,1,1) for 0A and (2,0,2,2) for AD. This follows by substituting the two d=2 count lists in all orders. The allowance is now at most 32/7. On type 0 in the first case the three inactive points have optimal L, forcing the same on the active point by affineness. It incurs the extra zero-frequency charge. On A in the second case the two inactive points have optimal L, forcing the two remaining points to have equal peak frequencies. This too exceeds the allowance.

## Constant λ, nonzero somewhere

If λ_J≠0 the coarse filter forces d=4, λ_F=0 and Ω=0. The lower bounds 640 for J and 184 for F leave less than six. Thus all sixteen J classes have m=40, and F contains type 0. Normalize as before. The J direction is precisely the four-space of s described above. The F image therefore equals that four-space too. Eight of its points have V=0 and at least two of those are active. Each costs at least 32/7, a contradiction.

If λ_F≠0 and λ_J=0 then F costs at least 320, so J costs at most 509 5/7. For d≥1 the only possible J images before parity are 0A, 0V, 0VVV. Indeed 0 is necessary and for d≥1 even one class of cost 40 would raise the bound to at least 512. The sum of two distinct A classes has type B by the table representation, and A plus V has type D. On 0A the optimal L is affine, so any nonzero discrepancy costs at least 4·16, or a wrong constant alone costs at least 64. On 0V and 0VVV any component outside the a direction costs at least 4·24. Otherwise the required C=1 costs at least 64 over the unadjusted minima. All these lower bounds, ignoring any additional parity charges, already give J≥512.

For d=0 the J type is 0. If Ω≠0 its cost before the required C=1 is 16(24+48/7); at C=1 its cost for that cell is at least 56, impossible. With Ω=0 any L component outside the a direction costs at least 4·32, too much. Thus L_J takes values 0 or a. With L_J identically zero J costs at least 464. Otherwise it costs at least 384+4·16+48=496. Therefore F must have m=40, since m=44 costs at least 6·44+20·8 and m≥48 costs at least 6·48+20·4.

In the latter J case the slack above 496+320 is below fourteen. At least five of the six inactive L_F values must lie on the line of the two optimal corrections. Those five points span the whole index space, and modulo the direction of a and the direction of that line L_F is affine. Thus the ten active cells can choose their peaks from at most four frequencies. Two coincident peaks of magnitude 3/8 cost at least (32/7)(2·18·3/8−8)−16/7 extra, impossible.

Finally let L_J=0 so L_F is affine. If its rank is at most three use the zero-frequency bound. At a value with minimum weight b over constants the charge for n inactive and r−n active occurrences is at least

    nb + (r−n) max(8,(48+544−9b)/7).

Minimizing separately over b=40,48,56,64 for each n in the index count lists for ranks zero through three gives at least 400 in each case, impossible. If L_F has rank four, the six inactive values are distinct. At most two cost 40, and at least two lie outside the affine space of dimension at most three containing all corrections of cost at most 48. This uses again that any five inactive points span. Thus the extra cost is at least 2·8+2·16=48, more than the remaining allowance above 464+320. This proves λ_F=λ_J=0.

## Further reductions when both λ vanish

We now show Ω=0 and d≤1. A useful bound applies whenever V and the two y coefficients of L vanish throughout F. Then φ=T(−1)^F has Fourier support of size at most 512. Put D₀=256−(X−2φ)² and D₁=256−(Z−r)², with r here denoting (−1)^T. Parseval gives

    E(D₀+D₁) = 4E(φX)+2ρ−7/2 ≤ 2√(512·5/8)+1/2.

The right side times 2048, less the origin charge 256, divided by 112 is less than 662. Thus even just the sum of J and inactive F weights must be below 662. In particular, if the J baseline is at least 512 this is impossible except possibly where inactive type 0 occurs at least six times. The weaker statement with the actual count of type 0 will suffice below.

In the remaining arguments use these immediate cell facts. At type V only L=0,a are optimal, both at C=0, and every other L costs at least 56. At A the unique optimum has gap at least sixteen. At B the four optimal L are affinely independent. At E there are eight optimal L forming an affine three-space on which C has degree at most two. Indeed the optimum at E uses the section of polar rank two, and so fixes the y coefficient. The z coefficients run over the affine plane supporting the rank-two spectrum, and the constant depends quadratically on them and affinely, without cross terms, on the a coefficient. At D the y coefficient of an optimal L is either 0 or V. For a fixed such choice the z coefficients run over one of the two affine planes supporting the rank-two spectra. In either case varying just the a coefficient gives at most two values. These statements follow by summing the quadratic signs on a=0,1, or by the cell check.

For clarity the filters yield the following data when Ω≠0. Entries give J, the possible F types, and the largest remaining allowance rounded up in whole cost units.

| d | J | F | allowance |
|---:|---|---|---:|
|0|0|B,C,G|48|
|0|A|C|30|
|1|0A|BC|39|
|1|AA|AC,CC|30|
|2|0AAB|ABBC,BBCC|3|
|2|AAAA|0BBB,AACC|21|

For J made of 0,A alone the optimal L varies with at most two affine coordinates, so a discrepancy occurs at least four times. Each costs at least 16 on A and at least 16−48/7 on 0. Without a discrepancy the optimal C is even, and a wrong constant is unaffordable. At d=0 on 0, even four departures would require an extra sixteen for one to have C=1, or more for a wrong constant elsewhere. At d=1 on 0A, four departures are affordable only if all are on type 0 and equal to a, still forcing C=0 there. For 0AAB every correction must be optimal. The constant L on a type 0 plane forces affine L on every parallel plane. On B at most two distinct optimal values can then occur by affine independence, forcing even C. This proves Ω=0.

Here are the remaining d=3 rows with allowances in sevenths.

| J | F | allowance in sevenths |
|---|---|---:|
|0AAAABBB|0AAAABBB|304|
|0AAAABBB|DDDDEEEV|40|
|0ADDDVVV|0ADDDVVV|160|

In the last two rows improve the F count assignment. The four singleton classes are an affine plane, since the six inactive indices sum to zero. In the second row F is the translate of the first J image by its type V member, so the classes in order V,E,E,E form a plane and the remaining D classes form the other plane. In the third row the four classes 0,V,V,V form a plane, with types A,D,D,D on its complement. In the second row this follows since type B has even first coefficient in B(z) and A has odd first coefficient. In either row label the eight classes in binary order by

    V,E,E,E,D,D,D,D     or     0,V,V,V,A,D,D,D.

The labels on each plane may be chosen compatibly, since in the first list the second plane has uniform type, and in the second list one may fix the direction from 0 to A. Substituting nᵢ=2[i=b]+[ℓ(i+b)=1] for all eight b and seven nonzero linear ℓ in three bits gives F cost at least 288 and 240 respectively. The corresponding J costs 544 and 592 are too large.

In the first row L_J has no y component, since any nonzero one costs at least 4·24 extra. The y coefficients in L_F are affine and if nonzero cost at least 2·24 extra on inactive points. Both bounds exceed 304/7, so the Fourier bound below 662 excludes this row too.

## Two-dimensional images

For reference these are all d=2 rows for Ω=0, with allowances in sevenths listed after F.

| J | F with allowances in sevenths |
|---|---|
|0AAB|0AAB (480), AABB (304), DDEV (296)|
|0ADV|0ADV (240), ABDE (32), DDVV (112)|
|0BBB|AAAA (112)|
|0BEV|AADD (80)|
|0VVV|0VVV (400), ADDD (736), BEEE (40)|
|AAAA|0BBB (224), AAAA (560), DDDD (208)|
|AABB|0AAB (32)|
|AAEV|0BDD (0)|
|ADVV|ADVV (48)|

For 0BBB, AABB and AAAA the y coefficients of L_J must vanish by the cost 4·24. On AAAA a discrepancy from optimal L costs at least 4·16, because the reference vector depends on only two affine coordinates. With no such discrepancy, the required wrong constant also costs 64. Thus across all three rows there is no room for a nonzero y coefficient in L_F where the F image has no V component, and DDDD is excluded by the 64 charge. Apply the bound below 662 to the others.

On 0AAB at least 48 extra is necessary in J. Otherwise there are at most two departures of L from optimality, each costing at least sixteen. At least one of the three planes of type 0 or A has constant L, so all restrictions to planes are affine. If all three are constant, so is the fourth, because the linear part along a plane varies affinely with its label. Then mixed constants on one plane cost at least 128−2·40=48. Otherwise all departures are used by one 0 or A plane, with two occurrences of the same nonoptimal L. The B plane has at most two distinct optimal values by affine independence, so all linear values within each plane occur evenly. The required mixed constants on a repeated value still cost at least 48 in total above the minima of the two positions. This proves the lower bound. Thus only F of type 0AAB can remain, where again the y component vanishes by the allowances, so the bound below 662 applies.

In the rows 0BEV, AAEV and ADVV all corrections must be optimal. L is affine on each plane, and the four linear parts in the plane directions sum to zero since L is quadratic. For 0BEV and AAEV, the part on E therefore projects modulo the a direction to rank at most one, using the affine independence at B. The optimal C on E is affine on the plane because the z variation has rank at most one. For ADVV the part on D takes values in the a direction alone. In all cases the sum of the constant corrections is even, impossible.

For 0ADV the allowance is at most 240/7, so there are at most two departures by L. If neither 0 nor A has constant L, there must be one departure on each, to the same difference vector by the common sum over each plane. At V all optimal L lie in the a direction, so this vector must be a. But on A changing the optimal value by a costs 32, already too expensive together with the departure at 0. Thus L restricts affinely to every plane. We claim J costs at least 32 over its baseline. Otherwise the 0 and A planes are optimal, the V plane can take no nonoptimal L since an affine map leaves a line at least twice if at all, and the linear part on D is again confined to the a direction. All linear values occur evenly within each plane and any pair with mixed constants costs at least 128−2·48=32 extra.

Hence F must have types 0ADV. In order 0,A,D,V the only counts still possible are (2,2,0,2) and (3,1,1,1) by the two index lists. All inactive linear corrections are optimal. On the type 0 plane L_F is affine. With two inactive points the remaining two active peaks have the same frequency. With three inactive points the active peak has frequency zero. Either costs more than the remaining 16/7.

It remains to treat 0VVV. Its possible F images are as in the table. If L_J has a nonzero component outside the a direction, at least four departures at cost at least 24 each occur. The allowance forces exactly four, constituting an affine plane, with the projection outside a constant nonzero there. At least three departures cost exactly 24, hence have type V and y coefficient equal to V, by the two section spectra. The value of V is therefore constant throughout the plane. All four departures have this cost, since the z,y coefficients are fixed and the minimum over C is independent of the a coefficient there. On the type 0 plane L=0 by the remaining allowance, so L is affine on each plane. Even weight of the minimizing C follows because all linear values on each plane occur evenly, and even a wrong sign at weight 56 costs sixteen more. This contradiction shows that L_J is confined to the a direction. At least one C=1 costs at least 64 extra. Only F of type ADDD remains.

### The pair 0VVV and ADDD

On F the form B is constant, with B and B+Q of rank two, and V runs over all two-bit values. These rank-two forms have complementary supports since Q has rank four. Choose coordinates in their supports and absorb any resulting affine terms. On the two sections their quadratic polynomials become z₁z₂ and z₃z₄. Any extra a times a z-linear term is removed by a constant translation. In these coordinates the coefficients R=(u,v,y') of the two z pairs and y are affine in the index, since L_J was confined to the a direction. In the following frequency description suppress the frequency of a. For a given value b of V put

    S_b = {(u,0,0)} ∪ {(0,v,b)},

where u and v range independently over two-bit vectors. The projected spectrum of the cell sign has support R+S_b. For b≠0 both a frequencies occur at every projected point, at magnitude 1/4. For b=0 the two planes meet at R, giving a single peak of magnitude 1/2 and the other projected points again carry both a frequencies at magnitude 1/4. This follows by summing separately on a=0,1. Consequently each inactive D requires R∈S_b for optimality, and an optimal A requires R=0. Each active D with R∈S_b costs at least sixteen above baseline by the zero-frequency charge.

The allowance after the extra 64 for J, up to permutation of D, is 288/7 for inactive counts (3,1,1,1), 144/7 for (2,2,2,0), and zero for (1,3,1,1). Each nonoptimal inactive L costs at least sixteen. Write K for the common plane direction and h for the rank of R on K.

* For (3,1,1,1), if h=0, at least one D has an optimal inactive point and all three of its active points in S_b, impossible. If h=1 at least one A is nonoptimal and at least two D have optimal inactive points, each repeated at an active point. Again the charge is too large. Thus h=2, and two A departures costing sixteen apiece are necessary. The three inactive R values on A are zero and two distinct nonzero elements of S₀. They span R(K), a plane entirely at y'=0. In each D the y' component is therefore constant. The projection of R(K) onto the z pair constrained to zero in the corresponding layer of S_b must be injective. Otherwise an active D would repeat membership in that layer and cost another sixteen. Consequently the two nonzero A values must lie in the same z pair, and every D must constrain that same pair. Take the frequency of the active A peak. Its projected z pair is the remaining nonzero value there, and the other coordinates vanish. On each D exactly one active point has that same projected frequency in its support, because the constrained z pair takes every value and the unconstrained pair runs freely in that layer and the y projection of the frequency is zero. The four selected frequencies give a charge of at least (32/7)(18·5/4−16) by the shared-frequency bound, replacing the A baseline 32/7. This exceeds the remaining 64/7.
* For (2,2,2,0) the three inactive pairs determine three distinct nonzero directions of K, since no affine plane lies in the inactive set. If both A points are optimal, R vanishes on the A pair direction. In an entirely optimal inactive D pair, which must exist, the remaining two points then repeat the pair's R values. This costs 32. Otherwise one A departure costs sixteen and both D pairs are optimal. The y' differences on the three pairs sum to zero. On A this difference is zero since the departure costs sixteen, and the D differences lie in the two distinct lines generated by their b values. Thus they too vanish. Each pair difference in R is supported in just one z pair. R must have rank two on K, since in rank one either an optimal D pair has distinct images and repeats them on the active points, or both D pairs have zero difference, forcing zero rank. The three nonzero differences sum to zero and hence are all in the same z pair. Each optimal D pair varies in that pair, so the whole D plane remains in its layer of S_b. This is impossible.
* For (1,3,1,1) every active D would have zero unshifted cost, hence X=18(−1)^F there. On any given internal frequency the normalized cell coefficients of X are congruent modulo one over all index cells, being signed sums of the same coefficients from {0,±1/2}. Thus all active D supports must coincide since 18/4 is a half integer. Their projections to the y frequencies are pairs of different differences b, impossible.

This excludes all d≥2 images.

## One-dimensional images

These are the filtered pairs with d=1, again with allowances in sevenths.

| J | F with allowances in sevenths |
|---|---|
|0A|0A (752), AB (752), DE (432), DV (784)|
|0B|0B (48), AA (560), DD (208), EV (0)|
|0E|AD (80)|
|0V|0V (464), AD (976), BE (320), DD (656), EE (96), VV (528)|
|AA|0B (48), AA (560), DD (208), EV (0)|
|AV|0D (272), AE (192), AV (368), BD (208), DV (336)|
|BV|AD (80)|
|VV|0V (16), AD (528), DD (208), VV (80)|

First consider the rows other than 0V and VV.

* In 0E and BV every correction must be optimal. For 0E this forces affine L on the E half because L is constant on the other half. The optimal C has degree at most two in L, hence even parity on three bits. For BV, project L modulo the a direction. On V that projection vanishes, so on B it is affine. The four optimal B corrections project to four distinct vectors since their sum is the a vector and they form an affinely independent set. Thus each projected value on B occurs an even number of times, and uniquely specifies the optimal C. In both rows C has even weight.
* For AV the projection of L modulo a must coincide with the affine assignment given by the two optimal projected values. Otherwise it departs at least four times costing 64, too much. On A the only possible deviation now costs 32, and would occur at least twice. Odd parity would therefore cost at least 64 through a wrong constant.
* For 0B at least 32 extra is necessary. Otherwise L is identically zero on 0 since deviations occur at least twice there, and hence affine on B. If injective on B there are at least four nonoptimal values, impossible. If noninjective all values repeat evenly, so an opposite pair of constants costs at least 128−2·40=48. For AA at least 64 is necessary by the same discrepancy argument as for AAAA. In either row only F=AA can remain. The J correction has zero y component by the cost 4·24, and an affine nonzero F correction in y costs at least 2·32, too much. Apply the bound below 662.
* For 0A at least 64 extra is necessary. No y component is possible in L_J by the cost 4·32. On F=0A or AB a nonzero affine y component would cost another 2·24, too much, so the bound below 662 applies. This leaves DV. Its V type has four inactive points since the other count assignment costs more than the allowance.

For this last DV case, project L_F modulo the a direction and denote the result by R. Each active V cell has two peak frequencies with projection R, at magnitude 1/2. Thus a projected zero adds 32 by the zero-frequency estimate. Two equal projections allow equal peaks, adding at least 256/7 over the baseline. At an inactive V cell nonzero R costs at least 24 extra.

If L_J is optimal on both halves, R is affine. There is at most 48 left. With no inactive V deviations, R vanishes on that whole half, since the four inactive points there are affinely independent. With one deviation the three zeros force another zero on an active point. With two deviations R takes at most four values on that half since the two inactive zeros force a repetition. The four active points either repeat a value or use the zero value, impossible.

If L_J departs, the J surcharge is at least 96. Indeed six or more departures suffice and otherwise there are exactly four forming a plane, with the same discrepancy vector. A mixed plane meeting both halves costs at least 2·16+2·32, since in the a direction the A deviation costs 32 and in every other direction the 0 deviation costs at least 32. On a plane in a single half the same correction repeats four times, so the required odd parity costs at least 4·16+32 on A or 4·16+48 on 0, including the cost of a wrong constant. At most sixteen remains, forcing R zero at all four inactive V points of F. If the projection of the J discrepancy is affine on the two halves then R is zero on that whole half. Otherwise on the type 0 half of J there must be at least two projected departures, at cost at least 32 each. In this case six departures would cost at least 128, so there are exactly four, with one common discrepancy vector. Modulo this vector R is affine and zero on the four inactive points, so R takes at most two values on the half. Either result contradicts the peak estimates.

### J of type 0V or VV

If L_J is confined to the a direction, the obligatory C=1 costs at least 64. Otherwise there is an additional charge above the original baseline of at least 4·24. Thus for VV only AD remains and L_J is confined to a. For 0V the possibilities are 0V, VV, AD, DD. In the first two L_J must be confined to a, and there is less than twelve left after the 64 charge. Hence every inactive F correction is optimal, and its projection modulo a vanishes. That projection is affine so also vanishes at every active point. Any active V point gives the extra zero-frequency charge 32.

We are left with F=AD or DD. If the J projection outside a is nonzero, the only affordable pair is 0V/AD with four inactive A points. Indeed with two inactive A the allowance would be 688/7, and the argument just below gives a minimum J surcharge of 112. In the four-inactive case the allowance is 976/7. A nonzero J projection has support exactly four since six cost at least 144. It is constant on that plane. If the plane lies in type 0 its cost is at least 128. If it meets both halves, the cost is again at least 128. For a projected discrepancy with y coefficient zero the costs on 0,V are at least 32,32, and for nonzero y they are at least 40,24. On a plane contained in V the cost is at least 128 unless each linear departure costs 24. In the latter case either L_J is nonzero on the 0 half, costing at least another 2·16, or the V restriction is affine in L, so that a wrong constant costs at least sixteen more. This gives the stated minimum 112.

For a departure plane meeting both halves, all four inactive A points must have the optimal correction. On that half R, the projection of L_F, is affine modulo one direction. Hence the four active A peaks have at most four possible frequencies, including zero among the possibilities if the optimum is used as reference. A repetition adds at least 256/7, and a peak at zero adds 32, both too much. For a departure plane within one half R is affine on each half. At most one of the four inactive A points can have a projected deviation. The active A points then use at most two projected values, one the optimal projection, giving the same contradiction.

It remains to check the cases with L_J confined to a. Now J costs at least 512 and R is affine. Use exactly the coordinates and projected spectra S_b of the ADDD case above. For DD the two V values are distinct and nonzero. Represent the two values by 0,1 or 2,1 after a linear change of y, where 1,2 denote independent two-bit vectors. Use [check_layers.py](check_layers.py) for the following finite comparison.

Any assignments of the two-bit u,v,y' on the six inactive points having zero sum extend uniquely to affine maps, since any five span. Their values on active points are sums on triples of inactive points, taking one triple from each complementary pair. Indeed any two distinct noncomplementary triples have distinct sums by affine independence of every four, and these sums cannot be inactive. In enumerating the six values, one may sort by V, then y', then u because every permutation of the six extends affinely. One may independently rename the three nonzero values of u and v, as their linear groups realize every permutation and preserve the layer description. To see why the sorting and renaming are compatible take a lexicographically least tuple of successive triples (V,y',u) under these actions, then rename v in order of first appearance.

At inactive points charge 32 if b=0 and R=0, otherwise 48 when R belongs to S_b and 64 when it does not. At active A charge 32/7. Whenever R belongs to S_b at an active point, except at an A peak with R=0, charge at least sixteen in total by the quarter coefficient at zero frequency. Set these points aside.

For each projected frequency w on the remaining active points let P count A peaks, L count A nonpeaks of magnitude 1/4 and D count D occurrences of magnitude 1/4. Write c(n) for an upper bound on sixteen times the mean absolute signed character sum on n distinct indices. The values in the check for n=0 through 10 are

    0,16,16,24,32,32,38,40,43,48,48.

These follow from mean square n and the secant between successive integers of parity n bracketing √n, rounded upwards. When w is nonzero, assign all the nonpeaks to the more frequent a coordinate among the peak frequencies. By the shared-frequency estimate the additional charge, in sevenths, is at least

    16(16P+7L+9D − max_{0≤t≤P/2}(c(t)+c(P−t+L+D))).

For w=0 only peaks remain. Use instead the maximum of 2t+c(P−t) over 0≤t≤P by the zero-frequency estimate. Take the strongest single projected frequency bound. For AD with four or two inactive A points the initial cost comparison leaves respectively 1882 or 698 assignments in the check, and setting aside the zero-frequency charges leaves 128 or 6. No assignment survives the projected frequency comparison. For DD there are 1477 assignments at the first stage and none after the zero-frequency charges. This completes the exclusion of d=1.

## Constant images

At d=0 the filters leave J=0 with F from 0,A,B,D,E,V, or J=A,V with F from A,D,V. The second possibility has J cost at least 576. For A use the unique optimum and the four-departure bound, and for V use the cost of a nonzero projection outside a or a wrong constant. Only F=A remains. A nonzero y projection in L_J costs at least 4·24 above the original 512, impossible. Hence the y projection of L_F is affine, and any nonzero one would cost 2·32 over the F baseline. The bound below 662 excludes this case.

Let J=0 denote the zero **class** throughout the remainder, so its cell polynomial is aQ+L_J·(a,z,y)+C_J. Its total charge is at least 464. If L_J is zero this follows from an incorrect constant alone. If L_J is confined to a but nonzero the cost is at least 384+4·16+48. With nonzero projection outside a the cost is at least 384+144. Indeed if the projection occurs four times it is constant on a plane. A nonzero y part costs 4·40 extra. Otherwise the four z discrepancies cost at least 4·32 extra. An a coefficient off the plane adds sixteen. If there is none then the a coefficient is constant on the plane by minimum distance, and the required wrong sign costs at least sixteen. More than four projected discrepancies would already cost 6·32.

In fact one may always charge an extra 16/7 above 464 in this case. Since Z has normalized Fourier coefficients 0,±1/2 and ρ is a multiple of 1/8, the sum of D₁=256−(Z−r)² is a multiple of 512. It is at least 112·464, which is 256 short of a multiple of 512. This rounding is independent of the slack used in the zero-frequency argument.

Type E on F is now too expensive. On type 0 there is no room for a departure from the optimal L_F at any inactive cell, nor for nonzero L_J. Thus L_F vanishes, giving the extra peak charge at zero. On B any nonzero y projection is affine since the J projection outside a is unaffordable, and costs at least 2·24, exceeding the allowance over 464+320. The bound below 662 now excludes B. On V there is also no room for a J projection outside a. At most two inactive F cells can depart from optimality. Thus R, the projection of L_F outside a, is affine and vanishes at four affinely independent points, so takes at most two values. At least four active cells can choose the same peak frequency, since each V cell offers both a frequencies. Their additional charge above the baseline is at least (32/7)(4·8−16), exceeding the remaining allowance over 464+6·32+10·80/7.

The last F possibilities are A and D. Use the same R and the same two-layer spectra as for ADDD. All charges below are multiplied by seven, so the ceiling is 5808.

### Two additional bounds at D

At D the two-bit V is constant, say 1. Each active sign spectrum consists of both a frequencies above R+S₁, each at magnitude 1/4. Write δᵢ for the mean of 18−(−1)^F X on an active cell i. One may charge 32δᵢ, before using any zero-frequency improvement. Define

    s(n)=16(9n−c(n))

for n≥2 and s(0)=s(1)=0, with c as in the previous comparison. On four affinely independent indices one can use c(4)=24 since the signed character sum has the absolute distribution of a sum of four independent signs. As before a set of n active cells sharing a projected frequency costs at least s(n). At projected frequency zero one can use 112n instead, via the zero-frequency bound.

A stronger bound applies to n cells sharing an entire layer of the spectrum at fixed a, that is, the same projected four frequencies from one of the two planes. It gives 2s(n) using only that section of those cells. Indeed on sections indexed by (x,a) each of these four coefficients of the sign has magnitude 1/2. For each projected frequency the sum of magnitudes of the normalized six-bit X coefficients on the n sections is at most c(n), by the same character sum argument now with 32 index frequencies. The sum of signed deficits over the four coefficients is therefore at least 4(9n−c(n)). On each section this sum equals twice its mean of 18−(−1)^F X by the four-term Fourier expansion of the sign. The section has half the weight of a whole cell, giving the claimed charge 2s(n). In particular such charges may be summed separately over all distinct layers in both sections.

A second bound is that 32∑δᵢ is at least 112. Indeed the normalized internal X coefficients are half integers with fixed fractional parts over all cells. If δᵢ<1/2, each coefficient is within less than 1/2 of the corresponding sign coefficient times 18, so equals it exactly. All such cells must have the same projected spectrum, hence the same R. The set S₁ has no translation period since its two layers are planes with complementary z directions. If four cells have the same R the preceding layer bound gives at least 128. Otherwise at least seven cells have δᵢ≥1/2.

A nonzero J projection outside a is thus impossible on D. The allowance over J cost 528 and inactive F cost 6·48 is just 96. Therefore R is affine on D.

### Final finite comparison

Use [check_constant.py](check_constant.py). When R is affine use the same six-point enumeration as for the one-dimensional case. The cost reserved for J is 7·464+16.

For type A one can assume that R has a nonzero y part. Otherwise use the earlier Fourier bound with an improvement. The spectrum of φ is supported on at most 512 frequencies and is integral in units of 1/64 by the two-layer description. Its integer numerators k have sum of squares 2560. Applying 5|k|≤k²+6 yields Fourier absolute sum at most 17.6, so E(D₀+D₁)≤35.7, insufficient even for weights 464+6·32 and the origin. For nonzero y part the projected-frequency comparison of the preceding section applies unchanged. It excludes all affine maps.

For D, after charging the inactive weights, write L for the remaining allowance. The check first applies the two bounds just proved and the zero-frequency charge. It also uses a full spectral bound. For each projected frequency w let n_w count the active cells whose projected spectra contain it. Each of the two a frequencies contributes at most c(n_w)/64 to the Fourier absolute sum of φ. Hence the cost 32∑δᵢ is at least

    5760 − 8∑_w c(n_w).

The check then uses the largest sum of charges on disjoint subsets of the ten active cells. Allowed charges are s(n) on any subset sharing a frequency, 112n on any subset sharing frequency zero, and 2s(n) on a complete group sharing a layer. For a pool of available cells this maximum is found recursively by taking one such subset and the maximum on the remaining pool, or zero. If the ceiling is attained leaving two cells unused, those two must have δᵢ=0 and hence equal R. It suffices to compare identical lists of subsets and allowances once, since equal R values are exactly equal membership patterns in the projected spectra. No affine map survives.

Finally consider F=A with nonaffine R. If L_J has zero y component, the y projection of R is affine. It cannot vanish identically by the Fourier bound, so at least two of the inactive cells cost 32 above their minima. With the requisite J cost 528 these charges and the active baseline give

    7(528+6·32+2·32)+10·32 = 5808.

But 112·528 is again 256 short of a multiple of 512, impossible. If L_J has a nonzero y component, its projection outside a must be constant nonzero on an affine plane and zero elsewhere. Indeed six projected departures would cost at least 6·32+4·8 over 384, exceeding the allowance. The four departures cost at least 4·40, giving J cost at least 544. Thus R differs from an affine map by a fixed vector h times a plane indicator π. Its y component in h may be taken to be 1.

The remaining allowance beyond the A baseline is 336 in sevenfold units. On the six inactive points any nonzero R costs 112 extra for membership in S₀ and 224 otherwise. Enumerate the 140 planes, and h with arbitrary four z bits. The xor of the six R values is h if π meets the inactive set oddly and zero otherwise. In the odd case exactly one nonzero y value is necessary, with at most one further nonzero R value. In the even case there can be at most three nonzero R values and all must belong to S₀, since a value outside S₀ and at most one inside cannot sum to zero. The inactive data determine the affine map R+hπ. Applying the same projected-frequency bound to R itself excludes all 555840 cases tested. This completes the exclusion of H=a(bc+de).
