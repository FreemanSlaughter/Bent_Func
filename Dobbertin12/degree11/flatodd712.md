# A uniform exclusion for eleven auxiliary weights

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** In the [degree-nine problem](../spectral/cubic.md), at weights 792, 808, …, 952 every nine-flat carries at least 96 points of the residue T. In particular the minimum hyperplane weight m is at least 288. This eliminates the entire nine-flat family of weight 64, even when the containing hyperplanes are heavier. It does not eliminate all residues at these weights.

A zero nine-flat is impossible by divisibility. On nine bits the [small-weight description](nine648.md) gives 64 and 96 as the first two positive weights. Below m = 256 use the [disjoint-triples exclusion](nine680.md). For m ≥ 256 suppose a nine-flat carries weight 64. The [joint classification](lowodd712.md) gives a normal form with 158 choices of pure and mixed matrices, eight possible slopes and 135 attained cubic parts up to linear equivalence. This classification also forces such a flat when 256 ≤ m < 288.

We prove two bounds. First **b ≥ 34** by one linear calculation per normal form, independent of its affine corrections. Then the even defect D is at least 374. For each of the 135 cubic parts we rule out every quadratic completion of the phase at this threshold. A rank argument on partially known symmetric matrices allows the phase test to work directly on all 44 free coefficients without computing any stabilizer.

## Even correction

Let A be the cubic part and write S for its divided square and W for its third divided power. Use β for a lower bound on the weight of any word agreeing with (1+T)B in degrees eight and nine. Its even correction satisfies b ≥ 16 + β by the [inactive-flat theorem](ff704.md).

By the [integer expansion](b21_672.md), in degrees above seven the product (1+T)B equals the sum of all triple products of distinct monomials of T. Indeed multiplying the pair sum by T cancels repeated terms in pairs and counts every distinct triple three times. Its ninth part is W. Its eighth part comes from the cubic terms alone and from the exterior product of S with the quadratic part of T.

In the coordinates of the joint classification we have

    A = X + s(P+xᵀMy) + tR + stθ,     X = x₁x₂x₃,

where θ is a linear form in the x coordinates. The translation used there to eliminate the st times y slope leaves the restriction to label 00 equal to δ(x). Thus the only pure core pairs in T are the three internal x pairs. Terms st or s xᵢ or t xᵢ have zero exterior product with S. Indeed every term of S contains a label and those with only one label contain X. Only the twelve possible terms s yᵢ and t yᵢ remain variable in the eighth part.

Let r be the rank of the affine evaluation Gram matrix on the support of the word defining β. It is the rank of the two-form dual to W. Let h be the rank of the pairing of affine against quadratic-or-lower evaluations. Both pairings follow by extracting complementary coefficients since the products have degree at most three. The affine evaluations span a space of dimension at least h with radical of dimension at least h−r. Its ambient nonsingular coordinate space therefore has dimension at least 2h−r.

Restrict the quadratic columns to the radical of the first pairing on the twelve formal affine coefficients. The rank there is h−r. With the basis from the [checker](check_flatodd712.py), the following table holds, including normal forms that need not occur at the designated weights.

| r | Rank of the fixed rows | Number of variable rows | Forms | Lower bound on h |
|---:|---:|---:|---:|---:|
| 4 | 5 | 2 | 184 | 11 |
| 4 | 6 | 2 | 928 | 11 |
| 6 | 6 | 0 | 152 | 12 |

For fixed rank five, the checker verifies that no nonzero combination of the two variable rows can lie in the fixed span. This is one binary linear system per combination. For fixed rank six and two variable rows, it tests that the two cannot simultaneously lie in the span by stacking the equations with the same twelve unknowns. This proves β ≥ 18 in every case.

## Phase bound and symmetric matrix test

Since D is even and D ≥ 1 + 7w/16 + 3b/4 we have D ≥ 374. Let c be the weight of the odd correction C. For odd phase spectrum the [signed comparisons](upper712.md) give

    7D + 6c ≤ 3312      (r = 4),
    161D + 132c ≤ 78592 (r = 6).

For even phase spectrum the second-digit weight p is at least 768 or 896 respectively by the [quadratic digit](nineup.md). Then 3c ≤ e ≤ 1920 − 7D/2 − p/4. In all cases c ≤ 138 by evenness.

The [support moments](moment688.md) give

    c ≥ rank G(3,3) + 2(1 + rank G(2,4) − rank G(2,3)).

Use J for the block on pairs against triples and j for its rank. Write H for the triple-against-triple block restricted on both sides to ker J. Then rank G(3,3) = 2j + rank H by eliminating the paired rows and columns. The second rank difference is the rank of the pairing of linear forms and pair combinations in the left kernel of J against fourth-degree monomials. This rank is at least eleven since multiplication of linear forms by S has rank eleven, checked for every part. Both residual matrices are affine functions of the quadratic coefficients of the phase. Every translation adds a contraction of A to the quadratic part. The eleven contractions are independent, so a complement has dimension 44. Affine terms do not affect the ranks or the sorted absolute spectrum.

**Partial rank lemma.** Suppose a symmetric matrix has its first k rows fixed. If their full row rank is a and the leading k by k rank is d then every symmetric completion has rank at least **2a−d**. Indeed after eliminating a nonsingular d by d principal block of the restricted pairing in a suitable basis, the first k−d remaining indices pair to zero among themselves and have residual row rank a−d. Pairing them with a complementary selection of columns contributes at least twice that rank.

The [phase checker](flatodd712.cpp) chooses an order of the 44 directions. At a node with t directions still unknown it fixes the rows of H annihilated by all t coefficient matrices. The spaces are nested. One change of basis puts all of them first in their respective dimensions and acts on both rows and columns. The checker verifies that the change is invertible and that the required rows of each coefficient matrix vanish. As the rows are inserted with leftmost pivots, the number of pivots in the first k columns is d. The lemma gives the bound for every descendant. For the other pairing a fixed 64-column projection is used as in the [phase screen](screen_full704.cpp). Project further modulo the span of all rows coming from unknown directions. The rank of what remains and the independent bound eleven are both lower bounds.

Prune when the result exceeds 138. Only indices 3 and 27 in the 135-part list reach the final comparison, with 16 and 240 masks respectively. At each surviving leaf recompute the [full moment bound](moment688.cpp) for c and sum the 1211 largest absolute Walsh coefficients of the phase sign. This sum divided by 32, less 128 + 4·374, bounds e from above by the [phase comparison](phase576.md). The bound decreases at every larger even D since adjoining one more coefficient contributes less than eight after division by 32. This follows directly by Parseval, as the 1212th largest magnitude is at most 2048/√1212. In every case this bound for e is below 3c.

## Consequence without any section hypothesis

For each of the 135 cubic parts, **D ≥ 374 is impossible for any residue having that cubic part up to a linear change**. The phase test uses no further information about T. Consequently these cubic parts are excluded at every weight w ≥ 840, including multiples of sixteen and cases with no nine-flat of weight 64. Indeed the [affine Gram bound](upper968.md) alone gives b ≥ r+2 ≥ 6, so D ≥ 1 + 7·840/16 + 3·6/4 = 373, which rounds to 374.

There is a coordinate test for membership in the 135-part list. Suppose A restricts to a product of three independent linear forms on a nine-dimensional subspace. Call these coordinates x and complete them with six y coordinates. In the two complementary directions s and t, let P and R be the pure y polar forms of the corresponding quadratic coefficients. If an odd number of P, R, P+R have rank six, A belongs to the list. Indeed the same linear reductions of the cubic part as in the [joint classification](lowodd712.md) apply without any hypothesis on the lower terms. The classification checker verifies that all 1,264 reduced parts are represented. Conversely each listed part meets this test in the displayed coordinates.

## Reproduction

Run `bash verify_lowodd712.sh` for the classification and `bash verify_flatodd712.sh` for this theorem using GNU C++17, Python 3.11 or later and NumPy 2. The [transcript](flatodd712_checks.txt) gives the cubic-part number from the [135-part list](lowodd712_alltops.txt), r, j, visited nodes, number of completions covered and number that required an individual spectral test.
