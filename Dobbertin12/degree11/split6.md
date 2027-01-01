# The split six-coordinate cubic in the rank-two case

Suppose the common nine-variable cubic from [quadraticcells.md](quadraticcells.md) is the sum of two disjoint triple products after a linear coordinate change. Then **512 ≤ w=wt(J) ≤ 640**. The result uses [check_split6.cpp](check_split6.cpp).

Use index bits x,y and three internal triples a,b,u. Write δ(a) for the indicator of a=0. It is convenient to use

    H=δ(a)+δ(b)

as representative of the cubic part. By [six.md](six.md), on each fixed u section of each cell the weight of J is at least 14, and equality requires a translate of H. In particular w≥448.

To see the gap until 512, normalize J by shifting a and b by affine forms of the index to remove the three pure a and three pure b quadratic terms beyond H. If any remaining quadratic coefficient in the nine internal bits is nonzero on some cell, it occurs on at least two cells since it is affine in x,y. Every such cell has weight at least 144 by the classification below. Otherwise each cell is H plus an affine correction. Any excess over 112 then costs at least 96 by the Walsh spectrum of H, with magnitudes 288,96,32,0 on nine bits. Thus below 512 only w=448 is possible. In that case J=H in the normalized coordinates.

## Quadratic corrections in one cell

For H plus a quadratic polynomial on the nine bits, there is a linear change preserving the two triple products to leading order, followed by a translation, giving one of the following forms up to affine terms.

* Use a parameter g=0 or 1. For g=1 include the term u₂u₃. Only the first 3−2g coordinates of u participate in subsequent cross terms.
* Pick i≥j≥0 and d≥0 with i+j+d≤3−2g. Pair the first i coordinates of u with the first i of a, the next j with the first j of b, and the next d with the d sums a_{i+s}+b_{j+s} for 1≤s≤d.
* Add k paired products a_{i+d+s} b_{j+d+s}, 1≤s≤k≤3−i−d, allowing k=0.

Indeed put the pure u form in standard coordinates and complete its possible pair, clearing all cross terms on that pair. The remaining u cross terms span a subspace of the direct sum of the two triples of dual coordinates. Choose bases of its intersections with the two factors and then a basis of the remaining graph, using its projections on both sides. This gives i,j,d, interchanging triples if needed. By adding linear forms of b or of a to the remaining u coordinates we can remove every a-b cross term involving a coordinate among the first i+d of a or first j+d of b. Each such addition may also create pure quadratic terms within one triple. Put the residual a-b matrix in rank normal form to obtain k. Finally translations in a and b absorb all pure quadratic terms within the two triples, since the three quadratic coefficients of each translated indicator record its shift. The changes on the triples use only independent linear substitutions, interchange and translations. Hence when applied simultaneously to all cells they preserve a J of the form H up to translating its centers.

There are 37 choices. Taking the Walsh transforms on the nine bits gives the cell minima 112 for the zero quadratic correction and at least 144 for each other choice. In this reduction a nonzero residual quadratic correction after removing pure triple terms cannot become zero, since it must have either a pure u form, a u cross term or a nonzero a-b matrix in their absence.

## Vanishing flats

Now assume w=448. Use the notation of [minimum11.md](minimum11.md), renaming the two parity counts A and B to avoid confusion with coordinates. Thus h=wt(F₀), D is the support of F in the zero cell, A counts P ones off D and B counts R ones off the support of J. With d₀,d₁ the two mean shifted defects, we have

    128(d₀+d₁) ≥ 7·448+7h+12(A+B)+16.                       (1)

Since F+J is quadratic, normalize F by the preceding classification once on the zero cell. Affine coordinate changes here may move the distinguished zero of X, but keep it in the zero cell with F=0. All counts, Fourier absolute sums and the extra cost of this zero are unchanged. Consequently throughout the space

    F=f(a,b,u) + λ₀·(a,b,u) + (xλ₁+yλ₂)·(a,b,u) + q(x,y),

where f is one of the 37 representatives and q is quadratic or lower. Let m be the minimum weight of f plus an affine function, so h≥m. The active P bits have the product of all six a,b coordinates as degree-six part, by [upper11.md](upper11.md). Therefore A≥24.

For each pair of nonzero linear forms α,β on the two triples, J vanishes on the nine-flat α(a)=β(b)=1 with coordinates measured from the respective centers of J. Let B_{αβ} count R ones there. Each such flat lies wholly outside the support of J, and each point occurs in at most 4·4=16 of the 49 flats. Consequently

    ∑ B_{αβ} ≤ 16 B.

Fix this pair and use the four parallel nine-flats with arbitrary right sides. On each, F is quadratic since fixing one linear coordinate in each triple reduces both cubic terms. Let 2j and 2k be the polar ranks of F and F+T there. Translate the odd spectrum to align the vanishing flat with the chosen flat, using the signed normalization from [weight768.md](weight768.md). As in the averaging argument of [minimum11.md](minimum11.md), the two bits P_new+R_new and P_new+R_new+1_D on the chosen flat have quartic parts equal to the divided squares of these two polar forms in some order. Indeed J_new=0 there, F_new differs from F by a polynomial in x,y of degree at most two, and its possible xy term only exchanges the two ranks. The bound on nine bits for half-rank j=0,…,4 is

    W(j)=0,0,32,64,92,

by [quadraticcells.md](quadraticcells.md).

The ordinary half-sum of the two weights on that flat is at least (W(j)+W(k))/2. On D it counts one half per point. Elsewhere the common value is P plus the translated R, with addition modulo two. For uniform translating vectors aligning the prescribed flats, R has probability B_{αβ}/512 of being one at each point. Summing the four expected half-sums and then averaging over the 49 pairs gives, with C=A+h/2,

    L := ∑_{196 flats}(W(j)+W(k))/98
        ≤ C + (1024−C) ∑ B_{αβ}/(256·49)
        ≤ C + (1024−C) B/784.

Here C<1024 by (1) and the upper bound below. Set c=24+m/2. Since C≥c,

    C+B ≥ c + 784 max(0,L−c) / max(784,1024−c).

Substituting in (1) gives a lower bound for 128(d₀+d₁) of 7·448+m+16 plus twelve times this last expression.

## Upper bounds and finite comparison

The unshifted sum in [upper11.md](upper11.md) has mean at most 52. On each active cell it exceeds the shifted sum by 4(18−(−1)^F X)≥0 and on the zero cell they agree. Thus 128(d₀+d₁)≤6656. Also d₁≤52 and |ρ|≤1. By [largecells11.md](largecells11.md) the number of nonzero normalized coefficients of X is at most 1024+4(52+1+2)=1244. Consequently

    128(d₀+d₁) ≤ S/8 − 256,

where S is the sum of the largest 1244 absolute unnormalized Walsh coefficients of φ=T(−1)^F.

The checker enumerates only the span of λ₁,λ₂. A basis change of the index bits permutes the three active cells and preserves T. There are 1+511+511·510/6=43,947 subspaces of dimension at most two. For each frequency v the three input magnitudes are those of f at v,v+λ₁,v+λ₂, up to a common frequency translation which absorbs λ₀ and the remaining active shift. The four magnitudes after the two index bits are the absolute sums of these three with all sign choices up to common sign. This determines S without knowing q.

For each flat first compute the half-rank r of f on its seven internal bits by enumerating the radical via second differences. Let e be the dimension of the span of the restrictions of λ₁,λ₂ to this radical. The two half-ranks needed for L are r+e and r+max(1,e). Indeed eliminating the nonsingular pairs leaves e pairs between the radical and the index bits. Only if e=0 can the remaining pair of index bits change the rank, and then adding T toggles it.

In every entry the lower bound strictly exceeds at least one of the upper bounds. All comparisons use integers after clearing denominators. This excludes w=448.

## An upper bound valid for every J in this orbit

Return to arbitrary w. On each individual nine-bit cell of F or J encode the u-dependent quadratic terms by the pair (Γ,D), where Γ is a two-form on u and D maps the three u bits to linear forms on v=(a,b). Both are affine in the index. Their linear parts agree between F and J. The same holds for the a-b cross matrix. We write r=rank D only on cells with Γ=0. For each of the three active F cells let E be the sum of 324−X² on that cell. The unshifted identity gives

    112(w+h) + ∑ E ≤ 52·2048 − 256 = 106240.                  (2)

We use the following lower bounds, obtained in energy() in the checker. The weight bounds apply to any F or J cell. When Γ=0 the displayed rank is i+j+d in the representative above.

| Type | Cell weight at least | E at least |
|---|---:|---:|
| Γ=0, r=0 | 112 | 8960 |
| Γ=0, r=1 | 160 | 8704 |
| Γ=0, r=2 | 192 | 5632 |
| Γ=0, r=3 | 224 | 4928 |
| Γ≠0 | 184 | 6272 |

### Justification of the energy check

Normalize each cell separately by the 37 representatives. The change of coordinates does not affect the following bounds. With f the cell sign, Y=fX and P=(X−2f)/8 modulo two on the cell, we have

    E ≥ 224 wt(P),      E ≥ 192 wt(P) + 4 ∑(18−Y).

These follow from [upper11.md](upper11.md) and the identity 324−X²=256−(X−2f)²+4(18−Y). The terms of P of degrees five and six come from disjoint or overlapping pairs of distinct monomials of the Boolean exponent of f whose union has that size. This follows by expanding the sign modulo eight, since the terms of X of order at least five vanish modulo sixteen.

If Γ≠0, the second derivative in u₂,u₃ has leading cubic part H in v. Thus wt(P)≥28 since every one of that derivative on the seven-bit quotient requires at least one P point and each fixed u₁ slice has weight at least fourteen.

If Γ=0, each fixed u section of P has odd weight because of the full product in v. Its support has fixed vector sum c independent of u since the coefficients of degree five in v are independent of u. Center the support at c. The Gram matrix of its six centered coordinate evaluations is alternating, and its rank plus one is a lower bound for the number of points, by adjoining the constant evaluation vector. This matrix equals a fixed alternating matrix plus

    diag(skew(D_a u), skew(D_b u)),

where D_a,D_b are the two triples of components of D. Here skew(s) has upper entries (s₃,s₂,s₁). Indeed pair moments on the section come from complementary degree-four and higher terms in v. The only variation is from multiplying a triple monomial in one block by a cross term in the other block and u. The complementary indices lie in the latter block. Thus gram() minimizes the sum of the eight bounds over all 32768 possibilities for the fixed matrix. In particular r=3 on just one block gives at least 22 points.

To estimate ∑(18−Y), the unnormalized Fourier coefficients of X on a cell have magnitude at most 1024, since each normalized coefficient is a signed sum of four whole-space coefficients. For thresholds t=64,80,…,288 choose the frequencies where the unnormalized Walsh magnitude of f is at least t. Write G for the sum of their characters multiplied by the respective Walsh signs. Since 18−Y≥0,

    max(fG) ∑(18−Y) ≥ ∑ G(18f−X) ≥ ∑_{selected ξ} (18 |W_f(ξ)|−1024).

Use positive right sides only. Affine corrections to the exponent simply translate frequencies and possibly change sign, so max(fG) is also invariant. This proves the estimates used in the checker, with downward rounding.

We will also use these finer entries from the same check.

* If Γ=0 and r=0, an a-b cross matrix of rank at most one gives E≥13670.
* All Γ=0, r=1 weights are multiples of 16. Weight 160 requires (i,j,d,k)=(1,0,0,0) up to interchange.
* Weight 192 at Γ=0, r=2 requires (1,1,0,0). The two types (1,1,0,0) and (2,0,0,0) both give E≥9728.

### Combining the four cells

Suppose w≥648. Then (2) gives w≤704 and h≤160 by the allowed cell weights (for weight below 176 these are 112,144,160). The zero cell of F has Γ=0. The four Γ values of J cannot all be nonzero by the weight bound.

First suppose some F cell has Γ≠0. Either Γ for J is nowhere zero, already impossible, or both maps have exactly two nonzero values counted with multiplicity. In the latter case (2) with two energies at least 6272 gives h<160 and hence D=0 in the zero cell of F. Denote by r the rank for the active F cell with Γ=0. If r≤1 then w≤640 by (2). For r≥2 the two Γ=0 cells of J have ranks summing to at least r, since their index difference is precisely the active index in question. For r=3 this gives w≥2·184+336=704, impossible by (2). For r=2 it gives w≥2·184+304=672 while (2) gives at most 672. Equality requires Γ=0 cells of weights 112 and 192. Here h=112 so the active F cell with Γ=0 has the same residual quadratic part, modulo pure a,b terms, as the weight-192 cell of J. Indeed all residual quadratic coefficients are affine in the index with identical linear parts and vanish on a weight-112 cell. Hence its E is at least 9728, impossible.

We are left with Γ identically zero for both maps. Let r_i,t_i be the four ranks for F,J in index order. For each nonzero index difference l, the matrix D_i+D_{i+l} is the same for all i and both functions. Thus the intervals

    [|r_i−r_{i+l}|, r_i+r_{i+l}],     [|t_i−t_{i+l}|, t_i+t_{i+l}]

must have a common point. In check_ranks() test the 4⁸ possible ranks by this condition, by (2) with the tabulated bounds, and by the sum of the four J weight bounds. We may sort the J ranks since translating their indices preserves all difference tests and the three nonzero F indices can be permuted by a common linear substitution. Rounding down to multiples of eight leaves the following necessary conditions.

| r₀ | Sorted t | Upper bound on w |
|---:|---|---:|
|0|0022 or 0122|656|
|0|1111 or 1112|680|
|1|1111|656|

In the last row w=656 since the rank-one weights are multiples of 16. Then (2) forces all three active ranks to be three. Every pair of J matrices must therefore have rank-two sum. This is impossible for four rank-one matrices summing to zero. Write each as a column times a row. All rows are distinct nonzero binary three-vectors, so they span dimension three. The matrix of four columns annihilates the matrix of four rows, hence the columns span at most one dimension, contradicting the rank-two sums.

In the first two rows h=112, since h≥144 lowers the upper bounds by at least 32, and the only possible w=648 in the second row would contradict divisibility by 16 for 1111 or the minimum 672 for 1112. Thus every active F residual quadratic is the sum of the J residual quadratics on either pair at that index difference.

* For 0022 the two rank-zero J cells together have at most 48 excess beyond their minima. Thus at most one can have a nonzero a-b matrix, and its rank is at most one. Their sum gives E≥13670. The other two active ranks are two, so (2) fails.
* For 0122 the four J cells must attain their minima. The pair of weights 112 and 160 therefore gives the type (1,0,0,0), with E≥13568 by the check. The other two active ranks are two, again impossible.
* For 1111 or 1112, (2) forces at least two active ranks to be two since all active ranks are at most two. In 1111 they cannot all be two by the four-matrix argument above. Thus w≤656 by (2), so at least three J cells have weight 160. In 1112 the minimum is 672 and the three rank-one cells again have weight 160. The three pair differences of these three cells include an active rank-two index. For such a pair the two rank-one cross terms have independent u factors. Since each cell has type (1,0,0,0), shift each of these independent u coordinates by a linear form of a,b to clear its own a-b terms simultaneously. The sum then gives a rank-two active cell of type (2,0,0,0) or (1,1,0,0). This gives E≥9728, with the other two energies at least 5632 each. Equation (2) now yields w≤648, impossible by divisibility by 16 for 1111 and the minimum 672 for 1112.

All cases are impossible, proving the upper bound.
