# Weight 1152, mixed classes of rank two or with no zero in either image

Use [the triple notation](simple.md), [the four class types](fixed6.md) and γ identically zero on both sides. We handle every varying case with a type C present or with neither side attaining zero. Let d be the rank of the common linear part of the N maps. The types 0,A,C have mixed ranks 0,1,2. On A the matrix is αβᵀ with β a nonzero two-bit vector. Attaining the cell minimum 1/4 requires H=β, L in the span of α and the correct constant. When H=0 the cost is at least 3/8, while H neither zero nor β costs 1/2. At H=0 the magnitude at frequency zero is 1/4, so an active cell adds at least 5/56. On zero classes the latter bound also holds at H=0.

## Coarse test

Let W(N) denote the three two-by-two minors. On an active cell the quartic terms of P differ from (H_F,W(N_F)) by a fixed five-bit vector (K,D). Indeed in the product expansion of the sign, the v triple with H_F supplies the first two terms, and pairs of disjoint mixed monomials supply the other three. The product of δ with any mixed term vanishes, and no higher-degree term survives. Thus each mismatch costs at least 3/28, in addition to any common-frequency charges.

If z,c count the zero and C cells of J, and Z,U count the corresponding inactive F cells, let V count active C cells of F. With f the F cost including active charges,

    j≥16−z/8+c/8,    f≥7−Z/8+U/8+(3/28)min(V,36−V).

The first bound uses the cell minima. The second uses those plus the observation that W(N) is nonzero exactly on C. For J with a zero class the [triple estimates](z2.md) give j≥16.5 and for d≥2 they give j≥17. For the latter, two independent component polars with at least one mixed suffice. A single mixed component carrying two independent x directions has rank at least four and in the minimum rank-four case the 0AAA argument of z2.md applies. With no zero class we have j≥18. In fact any C occurrence gives at least sixteen such cells by the degree of a minor. Otherwise the affine image consists entirely of rank-one matrices. We also justify the latter bound directly below.

The [check](check_mixed6.py) enumerates parallel affine images in the six-space of matrices. For each direction it lists all pairs of type patterns on its cosets. It uses the exact inactive class counts for d=1,2,3 from [the half-space proof](gamma6.md) and allows arbitrary counts in 0,…,64/2^d per class above that. Only these cases survive.

| J | F |
|---|---|
| 0C | 0C or AA |
| AA | AA |
| AC | 0A |
| 0AAC | 0AAC or AAAC |
| 0ACC | AAAA |
| AAAA | AAAA |
| AAAC | 0AAC |
| AACC | 0AAA |
| 0AAAAACC | 0AAAAACC |

When J is AC or AACC, j≥20. The bounds in gamma6.md for classes 0A and 0AAA of F then apply directly and exclude those rows.

## All-A images

A scalar projection of the right factors β of any all-A varying F image is either constant throughout or affine nonconstant for at least one projection. Indeed for d=1 this is immediate. For d=2 the only possibilities are a common β, or three distinct β with multiplicities 2,1,1 as checked over the six-space. Project by the functional annihilating the repeated value. When the projection varies, f≥7+8·3/28. Indeed an inactive cell failing H_F=β costs at least 1/8 extra, and an active cell failing H_F=K costs at least 3/28 extra. The projected target is a genuine cubic on all six bits since T has rank six. This proves the bound by minimum distance.

When J consists of A classes with the right factors constant or affine and the left factors α also affine or constant, we claim j≥18.75. This covers all d=1 cases and all constant right factors. Choose a linear functional equal to one on all α (in the varying case their affine image avoids zero). Write L₀ for this component of L_J. If H_J differs from β then mismatches cost at least 1/8 each, so j<18.75 would require a single weight-16 quadratic discrepancy, supported on an affine four-flat. Off this flat the quartic B_J+L₀ has at least three ones, each costing at least 1/4 by the sign test. This gives j≥18.75. When H_J=β identically let W=L_J+αL₀. Each nonzero W costs 1/4 extra. With W=0 each B_J+L₀ mismatch costs 1/2. If two independent components of W occur, their union has at least twelve points by the cubic minimum. If at most one scalar W occurs, the combined cost is at least one quarter the sum of weights of B_J+L₀ and B_J+L₀+W, hence at least four. In particular when j≤18+11/14 we need the single weight-16 discrepancy above.

For d=2 with three different right factors, the left factors also have three distinct values and at least two remain after discarding any one class. The check confirms these statements as well as the absence of larger all-A images. Here j≥18 as needed. Indeed H_J=β throughout, or else the quadratic discrepancy costs 16/8 by interpolation of β on the two class bits. If j<18 then at most seven cells have L_J outside the span of α, since each such cell costs 1/4 extra. On each sixteen-point class this discrepancy occurs at least four times if nonempty. Therefore L_J lies in the required span on three whole classes and the common quadratic part on their four-dimensional direction is zero, since it would have to be in two distinct lines. Now the linear label is affine on every class so there are no departures anywhere. The scalar multiplier of α is affine per class, so interpolates to a cubic or lower on the six bits. Its discrepancy from B_J costs at least 8/2, a contradiction.

Thus when both images contain only A classes and β varies in F we have j+f≥18+7+6/7. If β is constant in F, the common direction consists of zero and type A only, with the same β on all nonzero matrices there. For d=2 the J all-A exceptional plane is therefore impossible (its direction is 0ACC). Thus j≥18.75. With the remaining allowance under 0.04, H_F must be constant on the inactive side and constant on the active side. Its polar components are therefore zero or that of T, contradicting the required rank-two discrepancy of H_J.

The all-A argument for F also removes 0ACC against AAAA, since its direction precludes constant β. Likewise it removes 0C against AA once j≥18 is shown for 0C. Normalize this J to N zero on one half, v₁u₁+v₂u₂ on the other. Its baseline is 16. If excess is below two, L_J and H_J must vanish on the zero half, since any departure costs at least 8/4. There B_J contributes at least 2·3/4 by its nonzero quartic restriction. On the C half L_J,H_J are therefore affine. Summing the sign over u forces (v₁,v₂)=H_J. To attain magnitude 1/4 requires L₃=[H_J=0]. A failure costs at least 8/8 if present since this discrepancy is quadratic. Else the optimal constant is L₁H₁+L₂H₂+[H_J=0], so a discrepancy costs at least 2/4. Hence j≥18. This also removes 0C against 0C by the table estimate for f.

## Two-dimensional images with a rank-two matrix

In 0AAC the two A classes have independent left factors and independent right factors, since their sum has rank two. Write the mixed term t₁v₁u₁+t₂v₂u₂ with independent affine t₁,t₂.

If F has types AAAC paired with J of types 0AAC, the test leaves only equality with four inactive cells of type C. Thus every A cell must satisfy H_F=β if inactive and H_F=K if active, since the wedge target must be zero (there are at most twelve active C cells). Some two of the three A classes have different β, as their differences include a rank-two matrix. On the five-flat formed by this pair of classes the prescribed label has a cubic component, impossible by the rank-four restriction of T.

Suppose F has types 0AAC. If J is AAAC, the budget and j≥18 allow (Z,U)=(10,6) or (8,4). Indeed the lower bound for f is 7−Z/8+U/8+3(16−U)/28. At (8,4) we have exact equality. The wedge target D must be zero since the twelve active C cells are fewer than the other 24. The target K cannot be zero since this would cost at least 5/56 on each active non-C cell. Taking its first coordinate nonzero by symmetry, the first coordinate of H_F must equal T on the five-flat t₁=0. An inactive failure would cost at least 1/4 extra there and an active failure adds 3/28 beyond the C charge. But every A class of J must have H_J constant at its required right factor. Thus its polar vanishes on the common four-dimensional direction, where that of T has rank two, a contradiction.

At (10,6) at most 3/14 extra is available. The restriction of T on every four-flat of the partition has rank four by its counts. In any class of type A in J every cell must attain the minimum except possibly one departure in H_J (an off-span L_J at optimal H_J costs 1/4). Such a single departure is impossible by degree. With optimal H_J and L_J in the required span the optimal constant is quadratic on the class, whereas B_J retains quartic by rank four. Hence at least one constant mismatch costs 1/2.

If J also has types 0AAC, j≥17 and thus the wedge target D must be zero. Otherwise the active non-C cells alone add at least 24·3/28, since the inactive C count is at least four. If K=0, every active non-C cell pays at least 5/56 by the zero-frequency or mismatch estimate. If K≠0 choose a nonzero coordinate of K, say the first. On the five-flat t₁=0 the first component of H_F costs at least 1/4 extra where it is one on the inactive side and at least 3/28 where zero on the active side. These cells are disjoint from the C mismatch charge. If this component has nonzero polar on that direction, then on the corresponding parallel five-flat of J it has at least eight ones and each costs 1/4 extra (the J mixed term can have constant shifts of t₁,t₂). Thus j≥16+2. If it has rank four then also j≥16+3, enough immediately. In rank two the component differs from T on at least eight points by the quadratic minimum, giving a further 8·3/28. If it is affine, the rank-four restriction of T forces at least twelve discrepancies, so the total is at least 17+53/7+9/7>361/14.

## The three-dimensional image

It remains that both images have five type-A, two type-C and one zero matrix. Here j≥17, f≥8+1/28 and the allowance is at most 3/4. The maps λ↦Nλ for the three choices of nonzero u direction λ have kernel sizes, in the three class bits, summing to eight (three for zero and one per rank-one matrix). Hence the sizes are 4,2,2.

On J restrict to the five-flat given by the four classes killing the first such direction. The pattern there is 0AAA and the [half-space argument](gamma6.md) gives a surcharge of at least 1/2. If D≠0, the active non-C mismatch charge already suffices in the budget, or can be compared directly with the sharper formula 7−Z/8+U/8+3(36−V)/28. Here V=16−U≤16. As before K=0 adds at least 5/56 per active non-C cell if D=0. Thus take K≠0 and D=0. Among the two directions λ with kernel size two choose one pairing nontrivially with K. On the corresponding four-flat of J the scalar H_J·λ must be zero. Otherwise four departures costing at least 1/4 would already be impossible. On the parallel four-flat of F, H_F·λ is therefore affine. It should equal T, with each discrepancy costing at least 3/28 in addition to the C mismatch charge. Since T retains rank at least two there must be at least four discrepancies. This and the J surcharge exceed the allowance.
