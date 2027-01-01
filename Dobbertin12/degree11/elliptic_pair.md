# Further restrictions on H=abc+def in rank four of weight 1280

Keep [the seven-bit notation](elliptic4.md). Write the internal coordinates as u,v (two triples) and y (one bit), and δ for a triple's zero indicator. We show that the common cubic consisting of two disjoint triples cannot have constant quadratic quotient maps, and that the two quotient images must be distinct.

Translate u,v by affine functions of x to remove within-block quadratic terms relative to δ(u)+δ(v). This gives each of J,F the form

    δ(u)+δ(v)+uᵀBv+y(g·u+h·v)+L·(u,v,y)+C.

The quadratic class q=(B,g,h) is affine in x, the linear vector L has degree at most two and the constant C has odd weight in x. The two translations differ by a constant because the original quadratic coefficients within each block differ by constants. Consequently L_J+L_F is affine and q_J+q_F is constant. Write d for the dimension of the common direction.

## A cost from the internal Walsh peak

Let β be the magnitude of any normalized Fourier coefficient of (−1)^F in one active cell (index in A₁). Let ξ denote the internal frequency used. In this cell set Y=(−1)^F X. The allowed Y are −14,−6,2,10,18, so

    324−X² ≥ 4(18−Y)+192P.

As in [the seven-bit calculation](elliptic4.md), every cell has p≥2 for this cubic. Thus in addition to the J and inactive F weights, we charge at least 24/7 per active cell from 192P in units of 112. The remaining charge in those units is at least (32/7) times the mean of 18−Y. For any internal frequency this mean is at least 18β−|X̂_x(ξ)|, with the hat denoting the normalized transform in w. One has |X̂_x(ξ)|≤8 as this is a sum of sixteen coefficients bounded by 1/2. For a group of l active cells selecting the same ξ the sum of these absolute values is at most 8√l by Parseval, and at most 8,12 for l=2,3 since the mean absolute character sum of two or three distinct index points with signs is 1 or 3/2.

For ξ=0 one may use a bound of one per cell in aggregate, drawing on the unused part of the upper bound ρ≤2. In detail the right side of (2) before division by 112 includes slack (4−2ρ)·2048. In units of 4·128 this gives 4(4−2ρ). Every nonzero full Fourier coefficient of X at internal frequency zero loses at least one such unit, because the corresponding Z coefficient vanishes and the transform of r there has magnitude 1/4. If N is the signed sum on the l selected indices at a given index frequency, the net contribution to the bound on the sum of |X̂_x(0)| is therefore at most (|N|−2)₊/2 ≤ N²/16. Sum over the sixteen index frequencies to obtain l by Parseval. These estimates apply to any subset of cells chosen in advance, giving in particular a charge of (32/7) max(0,18β−1) for each selected zero-frequency cell. When applying this last bound we select only cells with positive contribution. The total budget for all charges is less than 830.

## Small quadratic classes

Write m for the minimum weight in a class and call a linear vector optimal if it attains m with one of the two constants. The [check](check_pair.py) tabulates the following facts. They can also be seen by summing over the two triples.

* At q=0 one has m=28 with unique optimal L=0, C=0. Every other linear correction has minimum weight 52,60 or 64. Thus in an active cell, β=9/16 is available at the frequency L. Including P, such a cell costs at least 92/7.
* At q given by a single rank-one cross term α(u)β(v) the minimum is 36, uniquely with L=α+β and C=1. Any other correction costs at least eight extra. In the active case a normalized magnitude 7/16 is available at the frequency L+α+β.
* In all other classes m≥40. With g or h nonzero one also has p≥4. With g=h=0 and rank B≥2, m≥44.
* For each constant class with g=h=0 and B of rank 1,2,3, if L ranges over an affine map of x, the total cost of inactive F and the zero-frequency contributions of active F is at least 280 before the P charges. Here is the comparison. At a given L let b be the smaller weight from the two constant choices. If L occurs at n inactive indices among r equal values, charge

      nb + (r−n)(32/7) max(0,18(1−b/64)−1).

  For r=2,4,8,16 minimize separately over allowed b for each count n in the previous index table, disregarding the requirement of distinct values. For r=1 use the six smallest b over all 128 linear vectors. The claimed bound follows.

## Constant classes

Suppose d=0. The F cost including P is always at least 216+240/7. Indeed the zero class alone gives at least 168+920/7, and all others have m≥36. Any nonzero J class costs at least 16·36+8 (the rank-one case needs a discrepancy by odd weight of C). Hence J has zero class.

If L_J=0, J costs at least 16·28+72=520 by odd weight of C. Then L_F is affine. For q_F=0 the same zero-frequency comparison as in the last bullet gives at least 280 before P. For g,h not both zero, F costs at least 6·40+20·4 in the original bound (2). For the remaining classes use the last bullet. All possibilities exceed the budget.

If L_J is nonzero its support has size at least four, giving J cost at least 16·28+4·24=544. Thus the only F option is m=36. In fact J can spend at most 829.72−(216+240/7)<580. A support larger than four would have at least six points by evenness, impossible. Thus L_J is constant nonzero on an affine plane and zero elsewhere (each nonzero component has minimum degree-two weight). A one in C outside that plane adds 72, impossible. On the plane both signs must occur by the odd parity, so J costs at least 16·28+2·24+72=568 (one complementary pair has combined weight 128). Consequently at most one of the six inactive F indices can have a nonoptimal linear vector, as two would cost at least sixteen more.

Choose five inactive indices with optimal linear vectors. Two lie in the same coset of the direction of the above plane. Add these two indices and any third of the five. The result belongs to A₁ since no affine plane lies in A₀. The four values of L_J sum to zero by the shared coset, hence the four values of L_F also sum to zero. Therefore the active cell has the optimal linear vector as well, making the zero-frequency contribution at least (32/7)(18·7/16−1)>31 extra. This contradicts the remaining budget.

## Equal quadratic class images

Suppose d≥1 and the images agree. If neither map attains zero, the total minimum is 16·36+6·36+240/7, leaving less than four units. Thus every class has m=36. All J cells must have their optimal corrections, contradicting the odd parity of C. If both attain zero, they take values in the same linear space. In the remainder we show that every nonzero value must have m=36 and then derive a contradiction.

Let n be the number of inactive F cells with zero class, and r=16/2^d the multiplicity of each class. A baseline including the peak charge above for active zero classes is

    B=(16·36−8r)+(6·36−8n)+240/7+(68/7)(r−n).

Any class with m≥40 adds at least 4r for J and four per inactive occurrence for F. If its g,h are not both zero it also adds at least 24/7 per active occurrence. Any class with m≥44 adds at least 8r for J. More explicitly, if g or h is not identically zero then these are nonzero on at least eight indices in each map, adding at least 32+8·24/7. Otherwise if any rank B≥2 occurs, a nonzero two-by-two minor is nonzero on at least four indices of each map by the quadratic minimum weight, adding at least 32 for J. The finite comparisons below use the actual class multiplicities.

The following are the upper allowances 829 5/7−B rounded upwards to the nearest integer. The exact budget is 829 5/7.

| d | n=0 | n=1 | n=2 | n=3 | n=4 |
|---|---:|---:|---:|---:|---:|
|1|–|–|26|–|61|
|2|negative|15|32|50|–|
|3|0|18|36|–|–|
|4|2|20|–|–|–|

Thus nonzero g or h is impossible, even for d=1,n=4 where the addition is at least 32+4·4+4·24/7>61. In d=1 a rank B≥2 adds 8·8, impossible. In d=3 such rank adds at least 32, leaving under four units. Thus every J correction must be optimal. For each rank, all optimal corrections have the same constant by the check, hence C has even weight since every class repeats twice. In d=2 a rank B≥2 adds at least 32. The n=2 case would require exact optimality and the same parity contradiction. When n=3 the other three classes have one inactive index each, so the increase is at least 32+8=40. At most one J correction could be nonoptimal. In the three classes of rank zero or one the optimal linear vectors are fixed, with at most one exception. In fact on any such class L_J is constant. Its quadratic part on the common two-dimensional direction vanishes since at least one entire class is constant, so a single exceptional value is impossible. Now the fourth class also has constant L_J, because its linear coefficients on the common direction are affine functions of the class coordinates and vanish on the other three. Some class must have mixed constants since C has odd weight. This costs at least 128−2·44=40 above that class minimum, impossible.

All nonzero B now have rank one. They share a common factor since the sum of any two nonzero distinct members has rank one. Thus d≤3, and swapping the two triples if necessary the cross terms are α(u)β(v) with fixed α and varying β. The optimal vector at any class is

    L*(β)=β+α[β≠0].

The optimal constant is [β≠0]. Set D_J=L_J+L*(β_J) and D_F=L_F+L*(β_F). Let h be the dimension of the span W of all D_J values. The sum z of the number of nonzero D_J values counted with multiplicities and the number of nonzero D_F values on A₀ satisfies 8z≤829 5/7−B, since these departures add at least eight each. The projection of D_F modulo W is affine. Indeed the components β_J,β_F differ by constants, and any nonaffine part of L*(β_J)+L*(β_F) must be in the α direction and requires d=3. In that case α lies in W since the cubic part of D_J is α times a nonzero cubic.

We show that the values of D_F span at most three dimensions. A nonzero affine vector on A₀ with span dimension j has at least j+1 nonzero values there, counted with multiplicity. This follows from the spanning property of A₀ and the fact its six elements sum to zero, so the six image values have sum zero. For d≤2, D_J is quadratic. If h>0 it has at least 8(1−2^(−h)) nonzero positions by counting scalar combinations. Since z≤7 we have h≤3. For h=1,2,3 respectively there are at most 3,1,0 nonzero positions left for the projection of D_F, proving the assertion. For h=0 an incorrect constant in J is inevitable by odd weight, costing at least 56 above B and leaving room for no nonzero D_F values on A₀. In d=3 we have z≤4. Half of the scalar combinations in an h-component basis have degree three and the remaining nonzero combinations have degree at most two. This gives at least 2+4(1−2^(1−h)) nonzero D_J positions. Hence h=1 or 2 with at most two or zero positions left respectively, as needed.

The selected internal peak frequencies of F on the ten active cells are exactly D_F. Two cells must therefore select the same frequency. The shared-frequency estimate at the beginning adds at least

    (32/7)(2·(63/8)−8) = 248/7

above B. Indeed zero-class cells supply at least eight each after allowing for the 68/7 already included in B, and the rank-one cells supply 63/8 each. This exhausts the remaining allowance even in d=1,2 where the necessary J corrections cost at least 32, and in d=3 where they cost at least sixteen. This excludes equal images and finishes the proof.
