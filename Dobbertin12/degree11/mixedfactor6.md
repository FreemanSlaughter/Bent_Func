# Nonconstant quotient maps for the five-variable factor at weight 1152

Use the [weight conventions](ellconst6.md), with j,f counting weights divided by 32. Write the internal bits as z,w₁,…,w₄ with common cubic zR(w) and R=w₁w₂+w₃w₄. We exclude all nonconstant quotient maps except for F consisting entirely of type A, which is considered separately.

## Matrices and prices

As in [the balanced factor proof](z4.md), let d be the common dimension of the affine images of the internal w matrices modulo R. The images of J and F are parallel d-flats. Name a coset by the ranks on its two z layers.

| Type | Ranks | J or inactive F price in sixteenths | Active F parity price in sixteenths at κ=0,1 |
|---|---|---:|---|
| 0 | 0,4 | 3 | 1,1 |
| A | 2,2 | 4 | 0,2 |
| B | 2,4 | 5 | 1,1 |
| C | 4,4 | 6 | 2,0 |

The last column counts active P=(X−2(−1)^F)/8 modulo two. On sixteen w points its parity is κ plus the indicator of rank four, from the coefficient of order four of X/8 modulo two and the divided square in the sign lift. The bit κ is common to all cells by divisibility in order five. Each odd layer contributes at least one P point, costing 224 in the original energy or 1/16 in weight units. The full ceiling in these units is 361/14.

Use the same affine normalizations as in the balanced proof. Translate z by an affine map of x to take a linear section for the quotient, using the zero matrix at z=0 in type 0. Translate w by an affine map of x to cancel the terms zwᵢ by nonsingularity of R. Thus each function on the two layers has a common linear vector W(x) of degree at most two in w-coefficients, meaning its four coefficients are quadratic or lower in x. The two constants B₀(x),B₁(x) both retain the quartic top C given by the divided square of T. These changes for F and J may be made separately. Their shifts differ by constants, since the original quadratic coefficients on internal bits differ by constants. In particular W for J and W for F retain identical homogeneous quadratic parts. Translations on a cell preserve its weights, its mean sign and the layer parity bounds.

The [check](check_mixedfactor6.py) enumerates all subspaces of the five-dimensional quotient, using the five pair positions other than w₃w₄. Translates give the two lists of types. For J use the baseline from the table, strengthened to 17 for 0A or 0B and to 18 for all A by the J arguments of [z4.md](z4.md). These use only the leading quartic on x, with no occurrence of T in the J price. For F take each possible sorted list of active counts in parallel classes, computed by [check_index6.py](check_index6.py). Allow all assignments to types by pairing largest counts with smallest differences between active and inactive cost. Both κ values are checked. For positive d and F other than all A the surviving rows are precisely the following. Every row has κ=0.

| d | J | F | J lower | F including parity |
|---:|---|---|---:|---:|
| 1 | 0A | 0A | 17 | 7 |
| 1 | AB | 0A | 18 | 7 |
| 2 | 0AAB | 0AAB | 16 | 7.75 |
| 2 | 0AAB | AABB | 16 | 9 |
| 2 | AABB | 0AAB | 18 | 7.75 |
| 3 | 0AAAABBB | 0AAAABBB | 17 | 8.25 |

For F with a zero class the table price is exactly 9−n/8, where n counts inactive indices in the zero class. This follows by summing the active and inactive entries, since the numbers of types 0,A,B in each such row are 1, 2^(d−1), 2^(d−1)−1.

## Departures and zero frequency

Within each type 0 class charge at least 1/4 above baseline on every J or inactive F index where W is nonzero, by the rank-zero layer. In type A the two polar images are complementary. Each layer has an affine coset of its polar image as the set of linear corrections allowing the minimum after choice of the constant. The two cosets have a unique common point. Each departure from it costs at least 1/8 on J, since at least one layer becomes balanced. At an optimal linear correction a wrong constant costs 1/4 on a rank-two layer, 1/8 on a rank-four layer and 1/2 at rank zero.

On a type 0 active index with W=0 the magnitude at internal frequency zero is at least (1−1/4)/2=3/8. Use the [zero-frequency bound](ellconst6.md) on all such cells, reducing the already counted P price from 224 to 192. After this reduction each such index adds at least

    (18·3/8−2)/28 − 1/112 = 9/56.                               (1)

On the common class direction of dimension 6−d, write V for the span of the quadratic parts of W. It is the same for both functions and all classes. If V vanishes then W is affine on each class, and its slopes vary affinely in the class parameters. We use the six-bit support bound for each Bᵢ, unchanged by any added polynomial of degree at most three. In particular on a hyperplane the restriction of C is nonzero since the restriction of the nondegenerate quadratic has rank four. The degree-four minimum on a five-dimensional hyperplane is two.

## Dimension one

The zero class of F has n=12 or 16 inactive indices. The rank of T on this five-space is four. If V vanishes, the extra cost for F exceeds the allowance even at j=17. For W identically zero use (1). For a nonconstant affine W with one independent linear part, its zeros lie in a hyperplane meeting the inactive set in at most eight or ten points respectively, by the quadratic Walsh sums. If this zero set is nonempty it has sixteen points. Thus for n=12 the extra is at least 4/4+8·9/56, and for n=16 at least 6/4+6·9/56. For at least two independent linear parts the zeros number at most eight, giving at least 8/4 extra for n=16. For n=12 an affine three-flat contains at most six inactive points. Indeed the inactive set is the inverse image of the elliptic six-point set on four bits. A two-flat in that quotient has at most three by the absence of an inactive plane, and a three-flat has at most four by the Walsh bound. This gives at least 6/4 extra. An empty zero set costs n/4.

Suppose V is nonzero. A J class A costs at least 8/8 extra by the degree-two minimum on five bits. Thus the AB row fails. For J of type 0A, consider first V of dimension one with its generator of rank two. The J price is at least 17.75. Indeed the departures on the two classes number at least eight each. If either exceeds eight, it is at least sixteen since the scalar quadratic has rank two and any nonzero affine combination likewise has at least sixteen ones. Then j≥18. Otherwise on each class the departure vector is a fixed vector times a quadratic bit. On the zero class the preferred rank-four constant therefore has degree at most two, costing at least 2/8 in mismatches by the hyperplane bound. On class A, if both layers become balanced at a departure then this occurs eight times, giving j≥18. Otherwise one layer is always at its optimal linear correction. Its preferred constant likewise has degree at most two and costs at least 2/4 extra. Thus j≥17.75 as claimed.

On the zero class of F, if a nonzero scalar combination of W is affine, the inactive count adds at least 4/4 for n=12 or 6/4 for n=16. Otherwise W is a fixed vector times a scalar quadratic of rank two. Its distance to T on this class is at least eight since their polar ranks differ. Each discrepancy costs at least 9/56 by (1) and the inactive charge. All these prices exceed the allowance at j≥17.75.

If V has dimension at least two, the two J departure counts are each at least twelve by summing three nonzero quadratic weights. Thus j≥14+12/4+12/8=18.5. This leaves only n=16 possible. At least one component of W on the zero class of F is nonzero on the inactive set, since among quadratics on the five-bit balanced rank-four form only 0,T vanish there. This follows by substituting the sum of two pairs for the fifth coordinate. Multiplying the sum of pairs by a nonzero linear form produces a nonzero cubic part. The nonzero count is even by multiplying the component by 1+T and summing on five bits. This adds at least 2/4, impossible.

Finally a single rank-four generator gives the same lower bound j≥18.5. Both J departure counts must equal twelve, since increasing either to sixteen adds at least 1/2. With only one generator and no nonzero affine combination the departures again have fixed vector direction. The type A class then either pays twice for each departure, or has an always optimal linear correction on one layer, giving at least 2/4 constant surcharge as before. This finishes d=1.

## Dimension two

For J of types 0AAB one has j≥17.75. If V is nonzero, each class has at least four departures in types 0 and A, giving j≥16+4/4+2·4/8=18. Otherwise a departure on the zero class costs at least 8/4, and departures on both A classes cost at least 2·8/8. If just one A class has departures and the zero class has none, the other A and zero classes together form a hyperplane. On these two classes the preferred constants of each layer are fixed per class, so their values there extend by an affine function. The mismatch prices are at least 2/4 and 2/8, in addition to the 8/8 already charged. This gives 17.75. If none of these three classes has departures, W is constant per class also on the fourth, since its slopes vanish on three classes. On the last class a nonoptimal rank-two correction would alone cost 16/8. Otherwise all preferred constants are fixed per class and extend in the two class coordinates with degree at most two. Each layer thus has at least eight mismatches costing at least 1/8 each. This establishes the bound.

Consequently F=AABB fails. For F=0AAB we have n≤10. If n≤8 then j≥18 suffices. With V zero the only additional bound needed at n≤8 is a positive charge exceeding 1/28 when n=8, since at n≤6 even j=17.75 suffices. In fact W cannot vanish at all eight inactive points while nonzero on all active ones. Such a zero set would be an affine hyperplane although the restriction of T has rank at least two. Either extra charge is greater than 1/28.

For n=10 the class restriction of T has rank four and the ten inactive points span the class affinely. Thus V=0 forces at least two inactive departures or W identically zero on that class, adding at least 1/2 or 6·9/56. For V nonzero the row with J=AABB already pays at least four departures on each A class above 18. In the other row j≥18 leaves less than 1/16. Hence the four departures required on the J zero class must be exact. Their vector is a fixed direction times a single quadratic, since two independent components have union at least six. The preferred constant on the rank-four layer there has degree at most two, whereas C restricts to the nonzero quartic on this class direction. At least one mismatch costs 1/8, impossible.

## Dimension three

The allowance above the table is less than 0.54. If V is nonzero then at least two departures on the zero class and on each of the four A classes already cost 2/4+4·2/8. For V=0 a departure on the zero class costs at least one. On the four A classes one may have a nonconstant W on at most one class, since a constant nonoptimal value costs at least one and two nonconstant classes also cost one. If W is constant on all four then the slopes vanish on at least five of eight classes, hence everywhere. A nonoptimal rank-two linear correction on a B class costs at least one. Otherwise each preferred constant interpolates with degree at most three in the class bits. This gives at least eight mismatches on each layer, impossible. If one A class has a varying W, the slopes vanish on the other three A classes and the zero class. These four must lie on a common hyperplane of class parameters since a slope varies. Their union is an index hyperplane on which the preferred constants are fixed per class and extend by a polynomial of degree at most two. This gives at least two mismatches per layer in addition to 4/8 for the varying class. Thus no row survives.
