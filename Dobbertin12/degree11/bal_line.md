# The common varying line with both free pair coefficients zero

Use the [balanced matrix comparison](balvar8.md) at rank eight and weight 1024, with both uv coefficients zero and one-dimensional variation. We give a necessary condition, leaving a finite list of projection data. Actual functions realizing the data remain unclassified.

Use an affine coordinate t of the eight index bits x, and write

    T=q+z,     F=A+uP+vR,      P=U+tz,    R=V+cz.

Here A has degree at most four on (x,z) and fourth part C=Γ(q). The functions U,V have degree at most two on x, and c is constant. Write J in the same form with its own labels. Its t coefficient can have its origin shifted by one. Write c' for its analogue of c and S for its analogue of R. Corresponding labels in J and F differ by affine functions.

**Result.** If the F matrix attains zero, so does the J matrix. In these coordinates c=c'=0, and either R=0 or R has weight 64 on x and is the indicator of a six-flat contained in one t half. In particular the two residual free polars are dependent. For arbitrary c,c' only ten rows of the comparison have independent residual free polars. [Additional arguments](bal_line_end.md) eliminate all ten. Thus the residual free polars must be dependent and 223 projected rows remain, distributed as 95, 100, 0, 28 in the order below.

The [verifier](check_bal_line.cpp) prints 233 projected rows in total. The first number is 2c'+c. The next three numbers give the residual rank types of V,U,V+U on the common seven-dimensional direction of the two halves. A type ik means half-rank i and half-rank k after adding the restricted polar Q of q. Leading zeros may be suppressed. The final three entries give the [nine-bit types and counts](balzero9.md) of R,P,P+R in that order. The comparison forgets several other parameters, including the z polar of the constant term. The counts are not counts of equivalence classes.

| c' | c | Projected rows | Independent residual free polars |
|---|---|---:|---:|
|0|0|95|0|
|0|1|105|5|
|1|0|0|0|
|1|1|33|5|

## Inputs and exact counts on the halves

Use [the earlier verifier](check_balvar8.cpp) at d=1,r=3. Its local masks are in v,u,z order. Retain the local j and f prices, the extra j charge and the active parity count. Use units of 1/504 and ceiling 3128·18. Interchange P and P+R to order their residual types, then their global rows in case of a tie. This is a change of free basis. Shifts in the two t origins are immaterial because the comparisons for J and F are applied separately.

For a projection on nine bits let p,n count the ones on T=0,1 respectively. Use the [global rank, weight and sum tests](balzero9.md). For R the two global half-ranks are the corresponding residual half-ranks or one more, since the polar has no z term. If c=0 then p=n and otherwise p+n=256. For P and P+R the two global half-ranks each increase by one from the residual ranks, by eliminating the pair with z. The zero and one halves of the z coefficient of each such projection have respective inactive counts

    (p+n−128)/2,    (p−n+128)/2.

Indeed the active count on the first half is unchanged and on the second it complements the inactive count. Thus we know both individual counts for these two projections. Split the inactive count of R in all possible ways across the halves. On each half all three restrictions are quadratic. Require their permitted weights, the weight triangles and perimeter, and multiplicativity of nonzero normalized biases in the case of rank additivity.

## Testing F

Compute the actual inactive and active zero-label counts sᵢ and tᵢ on each half i by subtracting half the sum of the three corresponding weights from 128. Use the [class prices](balvar8.md) with these exact counts. Retain (128−sᵢ)/4 and write Eᵢ for the additional inactive error bound. When sᵢ=128 the inactive exponent has top Γ(Q)+QH with H the residual z polar. We take its weight at least 16 for H of type 03,30,13,31, at least 12 if both half-ranks are at least two, and at least eight otherwise. Divide by two to get Eᵢ. For sᵢ<128 set Eᵢ=0.

These bounds follow from the [six-space argument](balvar8.md). For the bound twelve, one can choose a six-space retaining rank six of Q and ranks at least four for H,H+Q. Indeed rank six can drop by at most two, and for each rank-four form it suffices to avoid the at most sixteen normals vanishing on its radical. That leaves a choice among the 64 normals nonzero on the radical of Q. The six-bit dual then has rank at least four. The bound eight follows by degree since the top is nonzero upon multiplication by Q.

On each half use the better of Eᵢ and the restricted replacement, called Aᵢ in the verifier. On a zero-matrix half also allow the direct zero-label test in Aᵢ. Let Bᵢ additionally permit the full replacement. Take the best of the following combinations.

* B₀+B₁.
* On either nonzero matrix half use Aᵢ, the active zero-label test on tᵢ, and B on the other half.
* Use the active zero-label test on t₀+t₁. Include A on each nonzero matrix half and E on any zero half.

The active zero-label test uses the [chord bound](balzero9.md). For either individual half, multiplying its graph indicator by the affine selector of the half still gives degree at most seven on x, so its cardinality is even. The common residue modulo four of the signed Walsh magnitudes also needs zero xor. In fact on a single half the two label conditions are quadratic in seven variables, hence their zero-set indicator has degree at most four there. Thus the xor vanishes. The restricted replacements on a nonzero matrix half use disjoint active labels from the active zero-label test. Sums across disjoint halves use the simultaneous squared-norm bound of the balanced comparison.

For c=0 with R nonconstant affine use at least sixteen active parity points by the [hyperplane argument](nlinear1024.md). At fixed u the v coefficient of X is 4R plus eight times a cubic or lower word modulo sixteen. Substituting z=1+q gives a q multiple in fourth degree. The constant of F for that u contributes C plus another q multiple. Thus on R=1 the active parity difference has a fourth part with no linear factor before restriction, giving at least eight points for each u. For c=0 and residual types 12,21,30 take at least twelve active parity points. On the first half the mixed coefficient has top VU. Here Q=V+U splits into one pair and two pairs. The six-bit dual of VU has rank four, so each of two parallel six-spaces contributes at least six by the Gram bound. Use the maximum with the earlier parity count.

## Testing J

Include the global sum of the minimum weights of the three free projections divided by eight, counting nonzero labels twice. For c'=1 the S weight on nine bits is exactly 256. For c'=0 use the following additional estimates. Refer to the halves by J's own zero and paired matrices, respectively.

On the zero half one can freeze two internal variables and use any scalar label of polar Q. This costs at least 30. Its weight contributes at least 28 and the product of its zero indicator with the constant has nonzero sixth part QΓ(Q), contributing at least two. For a single polar of rank two we use 22. At the minimum label weight 32 one has three avoiding hyperplanes on which the constant retains a nonzero fourth part, with at least four points on each. Counting twice gives six beyond sixteen. Higher label weights already suffice. For two labels with both ranks and the rank of the sum all two, use at least 28. If all three weights are minimal their union has size 48 and misses a hyperplane. Indeed the two rank-two forms share a factor, and the two supports intersect by their weights, so both have the same value of that factor. The avoiding hyperplane adds at least four beyond 24. If one weight increases, the sum bound alone gives at least 32. These tests may freeze unused internal bits since that changes the labels by constants and leaves the fourth part unchanged.

On the paired half the price is

    32 + wt(S)/4 + wt(D on S=0)/2,

where D is the discrepancy from completing the u,z pair. Use the original bounds when S has zero polar. If S has rank two and one of the paired polars modulo S vanishes, the restriction of D to S=0 agrees there with a quartic of top Γ(Q). In fact after choosing a basis modulo S one paired label is affine, so its product with the other has degree at most three. At weight 32 the three avoiding hyperplanes give at least six discrepancy points as above, hence price 43. At type 13 improve this to 44. If a defining covector of the support is nonzero on the radical of Q, one avoiding hyperplane retains rank six and contributes eight in place of four. Otherwise the two defining covectors form an isotropic plane on the six-dimensional quotient since adding the rank-two form preserves rank six. On the three avoiding five-flats Q has rank two. Thus Γ(Q) restricts to zero and each nonzero discrepancy there weighs at least four. At least two of the three flats must contribute, since any two form an avoiding hyperplane. These arguments give at least eight discrepancies. Higher weights of S suffice directly.

If instead a paired label and its sum with the rank-two S both have rank two, their polars share a linear factor. In the minimum S case the avoiding hyperplane on that factor makes the paired label affine. The discrepancy has weight at least four there, giving class price at least 42.

Finally split the total S weight on x between the two halves, requiring at least 128−128/2ⁱ for the global half-rank i. The zero-half price is at least half its S weight. If i=1 with zero residual rank, the two affine restrictions have distinct slopes. Either the paired half contributes at least 48 from a nonzero S, or on the zero half S is nonconstant and contributes 32 plus at least four on its zero hyperplane. Increase four to eight if any other label has rank at least four on the half, because on that hyperplane its rank is at least two. For i=2 with residual rank two, either the paired half costs at least 48 or the zero half costs at least 32. These are consequences of the same weight test.

One final lower bound is j≥63 if R has zero polar and P has rank two globally. A nonzero affine S already costs 64, so take S=0. The u label then either weighs at least 256 on nine bits or has support the intersection of one t half with z equal to an affine word. In the latter case it contributes 32 to j. On its complement choose a full graph z equal to the opposite affine word. The constant of J there has eight-bit top C and hence weight at least 46. The remainder is the other graph over the opposite t half. Its weight is at least sixteen by two rank-six sections. Thus j≥32+(46+16)/2.

## Last comparison and coverage

For any fixed three global rows take the least j lower bound among the residual data still permitted. Apply the [simultaneous four-mask test](balzero9.md) with this j floor, including the same inactive nonzero-label count and global chord bound on the active zero label. This is a separate comparison. In particular the extra charges on inactive zero labels in this test are not added to the replacement prices above. The second comparison is monotone in j since the possible loss on the odd half is at most twice the parity price per unit of j. In the program the two comparisons must both fit.

The verifier checks the claimed counts and asserts the restriction for c=0. In that case R is zero or has global half-rank one, weight 64 on x and zero residual polar. For a rank-two minimum word this says its factor plane contains the slope of t. Hence its supporting flat lies in a t half, as claimed.

    g++ -O3 -std=c++17 check_bal_line.cpp -o line
    ./line
