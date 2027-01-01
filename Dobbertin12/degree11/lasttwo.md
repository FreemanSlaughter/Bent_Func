# The last two rank-two cubics

Use [the cost inequality](fullsupport.md) and [w≥512](overlap448.md). In ID 1 the common cubic is abc, with v=(a,b,c) and six unused bits u. In ID 2 it is tQ(z) with Q=z₁z₂+z₃z₄, v=(t,z) and four unused bits u. Use the [normal forms](lowdim.md), with pure u half-rank g and residual mixed rank r. In an odd or inactive cell with bit f, R denotes (Y−4f)/8 modulo two, where Y is Z minus the sign of T on the odd side and X in the inactive cell. Each R one outside f costs 192. The separate origin charge is disjoint since X vanishes there.

## Eight-dimensional sections

Use all seven nonzero linear forms ℓ on v in ID 1, and just ℓ=t in ID 2. The restrictions to ℓ=0,1 are quadratic. Record their polar half-ranks k≤l and whether their divided squares coincide. The quartic part of the active parity P, or of R on the other side, is K+C(B) for B the polar form of the quadratic and C its divided square. K comes from the order-four coefficients of X/8 or Z/8 modulo two. It is common to both sections and all cells by [the lifting calculation](factor8.md). The cell reductions preserve these directions and the types of K, including the z-space on t=0.

| K type | k=0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 0, zero | 0 | 0 | 16 | 32 | 46 |
| 1, nonzero decomposable | 16 | 16 | 0 | 24 | 34 |
| 2, none of the other types | 24 | 24 | 16 | 16 | 16 |
| 3, rank-six divided square | 32 | 32 | 24 | 0 | 16 |
| 4, rank-eight divided square | 46 | 46 | 34 | 16 | 0 |

These lower bounds for weights with top K+C(B) follow from [the quartic bounds](quadraticcells.md). Nonzero quartics cost at least 16, at least 24 for nondecomposable tops. Two decomposable tops have a sum represented with weight at most 30 by intersecting two affine four-flats. This proves the 24 against rank six. For 34 translate a weight-16 representative against one of weight m. The average sum weight is 16+7m/8 and must be at least 46. The rank-six and rank-eight squares have distinct support dimensions by contraction in paired coordinates.

For an active cell add the two entries, taking at least 16 if the squares differ. Also use the moment bound on p=wt(P). The degree-six part vanishes and the fifth-degree part is divisible by every chosen ℓ, by the monomial-pair formula in [cubic9.md](cubic9.md). Below 32 the only possible positive weights are 16,24,28,30 by the Kasami–Tokura theorem cited in [zero.md](../spectral/zero.md). Every linear factor of the degree-five top then gives an affine factor of P. Indeed in the two-product form the common factors are all the factors of the top, since the residual sum of two disjoint products of degree at least two has no linear factor as an exterior form. The same holds for the residual nonsimple quadratic in the other form. The minimum case is a flat. Thus one section at ℓ vanishes when p<32. In particular two positive table entries imply p≥32. A zero degree-five top allows only zero or at least 32. A nonzero decomposable degree-five top allows 16 or at least 32. The checker verifies the support dimension in the latter cases.

With L the unnormalized Walsh absolute sum of the exponent sign, the active cost is at least

    max(e,224p,192p+4(9216−2L)),

where e is the [individual energy estimate](lowdim.md). The last term uses the normalized cell coefficient bound two.

## Charges in the other five cells

Charge 112 per one, using the section minima 0,64,96,112,120. Take maxima of alternative estimates.

1. At half-rank zero charge at least 192 times the first entry in the row of K. A nonzero affine bit costs at least 112·128. With nine-bit minimum m and a zero-rank section, also take the lesser of 112m plus this parity charge and the cost of 128 points plus the minimum on the opposite section.
2. At half-rank one, a minimum bit is a codimension-two flat. For K of type 3 or 4, each pairwise union of the three complementary flats gives a hyperplane where the rank defining K drops by at most two. The three bounds, divided by two, give at least 12 or 24 extra parity points respectively. A nonminimal bit already costs 112·128 or more.
3. If K=0 and k≥3, the degree-six term of (1+f)R is B∧C(B), the nonzero sum of products of three distinct pairs. This gives at least four extra points.
4. In ID 1, when every K is nonzero, a cell of minimum weight 64 or 128 attaining that weight adds at least 16 parity points. It vanishes on a hyperplane of one of the chosen directions. For 64 translate the triple. For minimum 128 the normal form is a(bc+u₁) up to affine terms after a change in v. To attain 128 the affine section must vanish since the other costs at least 64 and a nonzero affine section costs at least 128. Higher weights cover the same added charge by the gap of at least 64. For a weight-64 J when every K has type 3 use 32+12 extra points by the first two rules.
5. In ID 2 distinguish the volume form on z. If K is this volume and the polar map on t=0 restricted to u is nonzero, a half-rank-two square cannot equal K on either section. Its support would have to be the z-space. If K is nonzero and not this volume, a cell of minimum weight 128 with both half-ranks one costs at least eight extra points at the minimum. The two rank-one pairs together span z since they sum to Q. To have R vanish off a codimension-two flat its top must be divisible by the defining pair, by factoring the two indicators. This is impossible on both sections together. Nonvanishing off the flat gives at least eight by restriction to a complementary hyperplane. Higher weights in this profile pay more. A weight-96 cell with ranks 0,2 has a zero section, giving at least 16 extra points whenever K is nonzero.

## Which estimates must hold together

In ID 1 use these exhaustive branches, numbered from zero.

* 0. No K vanishes, some K has type 3 and not all have type 3. Use the least estimates over directions for that chosen direction. Profile 10 has ranks 3,3 in every direction, so p<32 would force every K to have type 3 by a vanishing P section.
* 1. No K vanishes and some K has type 4. Use the least estimates for that direction.
* 2. Every K has type 1. Take the largest estimates over the seven directions in each cell.
* 3. Every K has type 1 or 2 and at least one has type 2. Neither opposite square can equal that K. Use p≥32 for active profiles with e≤8000 and only individual estimates for the others.
* 4. Every K has type 3. Take the largest estimates over directions.
* 5. Some K vanishes. Use the least estimates for a zero direction.

In ID 2 branches 0 through 4 are the table rows, with branch 1 reserved for the volume of the z-space. Branch 5 covers any other nonzero decomposable K.

## Two active cells cannot both have zero P in the special profile

The special profile is number 6 in ID 1 and number 18 in ID 2. Its minimum weight is 224 and its sign has Walsh magnitudes 64 on a coset of a six-space and zero elsewhere.

* In ID 1 it is abc plus three mixed products of a,b,c with independent linear forms on u, up to affine terms and translations. Sum first in u. The six-space is spanned by v and these three forms.
* In ID 2 the form is tQ(z)+B(z)+tV(u) for nonzero V, up to the same changes. B and B+Q both have rank four. Sum first in u, which selects one value of t, then use the quadratic Walsh formula in z. The six-space is spanned by t,z,V.

Compare in common original coordinates. In ID 1 pure v quadratic terms are absorbed by v translations. In ID 2 this profile has no pure u form or z-u mixed part, and t-z terms are absorbed by z translations. Translations do not change the order-four coefficients of X/8 modulo two. Consequently if P is zero, the common four-form in nine bits must equal the degree-four part of the sum of all products of two different monomials of the exponent, by expanding the sign modulo eight.

In ID 1 its part of bidegree (2,2) in v,u records the three pairwise exterior products of the independent forms. These determine the individual forms by intersections of their two-dimensional spans over the binary field. The part of bidegree (3,1) then determines the linear correction on u. Thus two such cells have identical spectral supports. In ID 2 the terms in t, two z coordinates and one u coordinate give the tensor

    V ⊗ (B+Q) + Lᵤ ⊗ Q,

where Lᵤ is the linear correction on u. Modulo Q this determines V and the class of B, since the tensor is nonzero and the field is binary. The full tensor then determines Lᵤ modulo V. Again the spectral supports coincide.

For two active cells with identical supports of this kind, the sum of the absolute normalized cell coefficients of X at one internal frequency is at most two. Indeed the two signed sums over the four index frequencies agree on two terms and disagree on two, and whole coefficients have magnitude at most 1/2. Thus the sum of the two correlations with their signs, unnormalized in the cell, is at most 64·64·2=8192. The two energies total at least 4(2·18·512−8192)=40960. The third costs at least 3584 by [upper11.md](upper11.md). With w+h≥512+64 this exceeds 106240.

For this special profile p is zero or at least 32 and E≥4096+192p. Therefore for c occurrences among active cells charge an extra 6144 max(0,c−1) when the individual bound used is 4096. This surcharge is used only in ID 1 branch 2 and ID 2 branch 1.

## Finite comparison

[check_last.py](check_last.py) takes the [normal forms](check_lowdim.py) and records the tuple of minimum weight, rounded p bound, individual energy bound, Walsh absolute sum, sorted section data and the following distances from zero. Profiles are distinct tuples sorted lexicographically with zero-based numbering. The script prints the data and exact unions of possible weights for the 12 and 40 profiles.

The eight correction classes modulo contractions are an affine function on the three bits specifying index and side. Thus any four forming an affine plane sum to zero. We require that each of the following subadditive quantities at one point be at most the sum on the other three.

* g, the half-rank on u, and 2g+r, the rank of the map from u into all dual coordinates.
* g+r, the minimum half-rank when arbitrary pure v forms can be added. Completing the g pairs leaves r independent mixed pairs. The remaining pure v terms can all be removed under this minimization.
* The minimum half-rank modulo contractions of the cubic.
* In ID 2 also the minimum half-rank on t=0 modulo Q and the rank of the map from u into the dual of t=0. The latter is independent of the choice modulo Q.

These are ranks or minima of ranks modulo linear subspaces, which proves the inequalities. They are invariant under the normalizations. [check_last.cpp](check_last.cpp) orders the four J profiles, runs through all compatible ordered F profiles and tests all fourteen planes. Ordering J is harmless because every permutation of four points is affine and its linear part just permutes the three active F indices. Use the lower bounds above, first relaxing the J sum to the larger of the sum of the charges and 112·512. The Python check then enforces the special-profile surcharge, attainable weights and the stated extra charges with the actual weights.

In ID 2 the odd profiles still present after the first cost checks belong to {0,1,4}. They have only z quadratic corrections modulo contractions. The sum τ of the two coefficients on the pairs of Q is well defined modulo Q. It is 1 on profile 1 and 0 on 0,4, so profile 1 occurs evenly often. These values are checked on all representatives, and u shears cannot alter them because there is no u part. The same holds for the z coefficients with only t-u mixed terms.

The final list consists of the following rows. Every J cell has profile 1 and weight 128. Allow permutations of active entries. There are ten ordered rows.

| ID | Branch | Inactive F | Active F |
|---|---:|---:|---|
| 1 | 5 | 1 | 6,6,6 |
| 1 | 5 | 2 | 7,7,7 |
| 2 | 0 or 1 | 2 | 18,18,18 |
| 2 | 1 | 6 or 8 | 18,18,18 |
| 2 | 1 | 2 | 8,18,18 |
| 2 | 1 | 13 | 26,26,26 |

## Why the list is impossible

**ID 1.** The pure u matrices in J are zero. In F they are equal. Restrict all mixed matrices to the radical of this common F matrix. In the first row the ranks in F are 1,3,3,3. In the second they are 0,2,2,2. Each J matrix has rank at most one on this radical. Each pair of J matrices sums to the sum of F₀ and an active matrix, so has sum of rank at least two. Write the four projected J matrices as products of column and row vectors. All four left factors are distinct and nonzero and so are all four right factors. Each list has span of dimension at least three. Yet the matrices sum to zero, so the two arrays listing their factors as columns have mutually orthogonal row spaces in dimension four. This is impossible.

**ID 2, rows containing 18.** The J values of τ are all one. Thus the F values must all agree. Profiles 2,6,8,18 have τ respectively 0,1,0,1. Only 6 followed by three 18s can remain. Since the inactive minimum is 192,

    112(512+192)+3(4096+192·32) > 106240.

One active cell must have P=0. Each other one has p≥32. The budget excludes even one of them having p≥48, since 112(512+192)+3·4096+192(32+48)>106240. Thus each has weight exactly 32 and decomposable degree-four top by the quartic weight gap.

All F cells have the same nonzero V since the J mixed terms vanish. Compare a weight-32 cell with the zero-P cell using the tensor above. If the two u-linear terms differ outside the span of V, restrict to V=0. The quartic difference there is t times a three-form consisting of Q times a nonzero unused linear form plus a cubic on z. There is no pure z quartic since both B have rank four and the same divided square. Contract first along t and then along an unused vector pairing to one with the linear difference. The result is Q of rank four. A twice contracted decomposable four-form is decomposable or zero, a contradiction. Thus the supports coincide and the two-cell correlation bound applies.

**ID 2, last row.** Here K is the z volume. Profile 26 has g=r=1, with section half-ranks 2 and 3. The rank-three section costs at least 24 parity points. In the rank-two section the square is a volume whose support meets z in dimension at most two. Indeed the nonzero pure u pair alone projects its supporting space onto at least two independent u coordinates. Its sum with K is nondecomposable, since contractions of two four-space volumes meeting in dimension at most two take values in disjoint third exterior powers, giving support dimension at least six. This section too costs at least 24. Now 112(512+192)+3·224·48>106240. This finishes both classes.
