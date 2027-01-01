# The remaining pure cubic at 544, switched u=448 and n=528

Continue [the pure cubic reduction](volume448.md) with v nonzero. **The decomposable cubic is impossible.** Together with [the case n=496](pure448.md) this removes the pure y cubic in H for both biased weights at u=448. The argument does not assume that H itself vanishes.

We retain Cases 1 and 2, the affine tests and the transform bound of [the u=512 proof](pure512.md). In particular s=v·y, M=s+m, m=L+β, R=Q, and b denotes the remaining five coordinates of y. Write C for the nonzero decomposable pure cubic on y common to H and D. Both wt H and wt V belong to {128,192}. In units of 32 the bounds are

    E = 6d + 7(k+B) − 6i,
    E + 6 wt V ≤ 1704,       32E + 192W + Δ ≤ 31360,       Δ ≥ 1536.

Here k and i count F₀ and F₀D on M=Q=0, while B counts K on M=1,Q=0. When wt V=128, W≥48 by the affine-flat argument at 496, giving E≤644. When wt V=192 we have E≤552. In particular d≤107 or d≤92 respectively.

## Case 1. The cubic on ker v is nonzero

In the five b variables all sections have the cubic of parallel affine planes. Fix three independent defining forms and let S be the span of their three pair products, taking polar parts. Write U for the product of the three forms, a plane indicator. On s=m the b polar of D+U is affine in e modulo S. Indeed the coefficient of s in the y cubic contributes only pair products in S since C is decomposable. If wt V=192 then B≥6 by the parity argument at 528, so d≤85. A nonzero polar family modulo S would force at least eight sections above the plane minimum, hence d≥96 by the weight gap in the proof at 512. If wt V=128 then H indicates an affine 7-flat projecting onto all e, and the b polars of H+U belong to S throughout. Thus those of D+U are constant modulo S. A nonzero constant would require d≥128.

Consequently on both s levels we can write

    D = Uₚ(b) + r(e,s)·b + c(e,s),

where Uₚ denotes the product after adding three affine bits p(e,s) to the defining forms. Indeed the polar changes in S correspond bijectively and linearly to these three bits. The b slope r is quadratic or lower in (e,s). A nonzero r(e,m) gives a section of weight at least 12 since an affine perturbation of weight 16 meets a plane in at most four places.

When wt V=128 the affine-flat description of H gives a representation in which r is affine in (e,s), and c equals δ plus a quadratic or lower word. To see this, start with H as the product of the three defining forms shifted by affine bits in (e,s). Absorb the constant polar of D+H in S by constant shifts inside the product. The change is quadratic or lower, leaving δ plus a quadratic with no b pairs. Thus nonzero r(e,m) somewhere would cost at least 64+6·8=112 in d. Instead r(e,m) vanishes and c(e,m) has odd weight by δ. Every one complements a plane, adding 24 to d. Exactly one is possible, so d=88.

When wt V=192 the section slope r(e,m) has degree at most three on e. If it vanishes everywhere, then r(e,s)=h(s+m) for a constant vector h. Indeed a quadratic vanishing on s=m has the form (s+m) times an affine bit of e, whose linear part must vanish since multiplication by the polar part of L is injective on linear forms in degree three. We claim this forces H to be an affine 7-flat. In the six y variables the products Uₚ are indicators of parallel 3-flats. Relative to their three defining forms the y polar of H+Uₚ is constant, since D+H equals δ plus a quadratic. If it lies outside the three pair products, every H section weighs at least 16. Indeed a 3-flat indicator plus a quadratic of weight below 24 can only have a nontrivial perturbation of weight 16, a 4-flat. Its intersection with the 3-flat has size at most four unless it contains it, and containment would correspond to a pair product in the indicated span. This contradicts wt H≤192. After constant shifts absorbing the polar, H is the product plus an affine y perturbation. Its b slope is affine in e plus a multiple of m. A nonzero b slope would cost at least six increments of 16 above 128. Its s slope has degree at most two, so if nonzero it occurs on at least four labels. Each such label costs 32 since the defining forms are independent on b and each s level cuts the 3-flat in exactly four points. This would require weight at least 128+4·24>192. The remaining e-only perturbation is cubic or lower, so if present it complements at least two 3-flats, adding at least 96. This proves the claim. The previous affine-flat argument then forces d≥88, impossible. Thus r(e,m) is nonzero at least twice. Since d≤85 it is nonzero exactly twice, each section there having weight at least 12. All other sections indicate planes.

## Case 2. The cubic is s times a rank-two polar P

Write Tₑ for the b polar of D on s=m, so T=mP plus an affine family. In this case kₑ≥1−m and Bₑ≥m by the odd weight on s=0. A label with nonzero T costs at least 49+6m units of E, and every other label at least seven.

We first show T=λP, where λ is L plus an affine bit. For wt V=128 this follows from the affine-flat model for H. Its defining forms span s and the two factors of P, so the b polars of H belong to the span of P. If the constant change of b polar in D+H lies outside the span, d≥128.

For wt V=192 suppose T varies outside this span. A scalar projection nonzero on P gives a word t=L plus an affine bit. A projection vanishing on P gives a nonzero affine bit a. The union of their supports has size at least ten by the four-bit quadratic weights. Eleven nonzero labels would cost at least 11·49+5·7>552. So the support is precisely the ten-point union. At least three of these ten satisfy m=1, as checked over the 32 possible t and 32 affine a. Consequently

    E ≥ 10·49 + 6·7 + 3·6 = 550.

The excess of k over its minimum 1−m, summed over all labels, is at most two. This follows label by label from the same bounds, using 7k−6i≥k for nonzero T, and 6d−6i≥0 for zero T. Thus on both m levels the minimum for k is attained somewhere. In the representation F₀=A+g+aₑ on Q=0,s=m, the checker verifies that only g=0 and the b polar of Q permit both minima. Add Q if necessary to use g=0. Now a nonzero affine correction in any section exceeds the allowed excess of two. All constants therefore vanish, contradicting their odd sum.

Hence T=λP in all cases. Choose a rank-two representative P(b), the product of two independent b forms, and write

    D on s=m = λ P(b) + rₑ·b + cₑ.

We do not assume any parity for the sum of the constants cₑ. A label with λ=0 and r nonzero costs 16 in d. At λ=1 a slope outside the two factors gives weight 16. A slope inside gives an affine 3-flat of weight eight or its complement of weight 24.

### The shape of H and the W cost

On each fixed s level the b polar of H belongs to the span of P. Otherwise both levels have nonzero polar on every label, costing at least 256 in H. Thus on each label the polar is zero at s=t(e) and P at s=1+t(e), where t is affine. The two b slopes can be written as u(e) at s=t and u(e)+h(e) on the other level, with u quadratic or lower and h affine. Write J₂ for the two-dimensional span of the factors of P.

If u is nonzero somewhere, at least four labels cost at least 24 instead of eight. Thus wt H=192 with exactly four such labels forming an affine plane, by the four-bit quadratic minimum. All other labels have weight eight. Every section on the P level has weight eight, so u+h takes values in J₂. On the twelve labels with u=0, therefore, h belongs to J₂. Since h is affine, h and hence u belong to J₂ everywhere. Each exceptional section contains a 4-flat from its affine level of weight 16.

Suppose u vanishes and h takes values in J₂. Absorb h by shifting the two factors of P by affine bits of e, forming a weight-eight representative. This changes the constant term by at most a quadratic in e. The two level constants relative to the zero and weight-eight templates differ by a quadratic or lower word in e, since the s difference of H is quadratic or lower. When both constants flip the cost increases by 48, and when just one flips it increases by 16 or 32. At weight 192 the total increase is 64. The difference cannot vanish identically since 48 does not divide 64. Thus its support must have size four, again an affine plane. At these four places the weight-eight section is complemented and contains a 4-flat.

For wt H=192 in these two cases we have **W≥55**. By [Kasami–Tokura](../spectral/zero.md), V of weight 192 in RM(4,11) is a rank-four quadratic of weight 192 on an affine 9-flat, zero elsewhere. The projection forgetting z is injective on this flat since otherwise its z difference would have weight at most 128. Hence z on the support of V is affine in (e,y). At least one of the four exceptional labels lies outside L, since the six labels in L form an affine circuit. On the ten outside labels the base cost is four each, and each exceptional label costs at least 16 since A has just eight points. On an exceptional label in L, cancellation of all W would force A+Q to be affine on a 4-flat. The polar of Q there has rank at least two. A rank-four quadratic has weight at least six there, whereas A meets a 4-flat in at most five points. A rank-two quadratic with at most five ones must indicate a plane, which A cannot contain. Thus each such label costs at least one. This gives W≥40+12+3.

There is one more possibility, where u=0 and h takes values outside J₂ somewhere. This happens on at least eight labels, where the P-level section is balanced of weight 16. Thus wt H=192, exactly eight labels have weight 16 and the others have weight eight. The image of h modulo J₂ has the form a(e)w for one nonconstant affine bit a and a fixed nonzero vector w, because its zero fiber has size eight. At least four of the eight labels lie outside L. At each of those the weight-16 section is supported on a single s level meeting A in at most six points. The other outside labels cost at least four. Thus **W≥4·10+6·4=64**.

For wt H=128 we have **W≥48** even if wt V=192. The case wt V=128 was proved at 496. Otherwise the 9-flat just described contains the z direction and projects to an 8-flat. The support of H is a 7-flat inside it. Above the other 7-flat the pairs with both V entries one form a set of 32 core points, since wt V=192. The ten labels outside L already contribute at least 50 unless the fibers of H are a single fixed 3-flat meeting four points of A, by the argument at 496. In that last situation the other 7-flat has a fixed parallel 3-flat on each label, disjoint from the first one, meeting at most one point of A. Thus at most ten of those 32 pairs contribute zero to W, and all others contribute at least one beyond the base 40.

### Reducing to exceptional labels

If wt V=128 the stronger description from the affine 7-flat for H applies. One may write the H sections as (s+t) times a product of the two b factors shifted by affine bits of e. Absorb the polar change in D+H by toggling t by a constant. This replaces H by another such product differing by a quadratic. On s=m this gives D as λ times a translated product plus an affine b perturbation with slope affine in (e,m) and constant δ plus a polynomial of degree at most three in e. Off λ a nonzero slope would occur at least four times when wt λ=6, or twice when wt λ=10, forcing d≥112. Indeed there m is affine in e, and a hyperplane intersects the ten- or six-point set in at least four or two places respectively. Thus this slope is a constant vector times λ. If outside the two factors, at wt λ=6 this would give E≥6·96+6+10·7>644, and at wt λ=10 it forces d≥160. Absorb the slope by fixed shifts of the two factors. The change of constant on s=m is λ times an affine bit, preserving odd parity. The translated product must therefore be complemented on an odd set of labels. Each complement adds 16 to d inside λ and 32 outside. Only a single complement is possible. At wt λ=6 three inside would already require E≥6·96+6+10·7, and larger charges exceed the budget. At wt λ=10 it must be inside.

If wt V=192 and h takes values in J₂, the shape of H proved above implies that the image of r modulo J₂ is affine in (e,m). A nonzero such component would cost at least six increments of eight beyond 48, exceeding d≤92. Each label now has base weight eight on λ and zero outside, or an excess of 16 or 32. At wt λ=10 no excess fits. At wt λ=6 we allow no excess, one excess of 16, two of 16, or one of 32. Both zero excess and a single excess of 16 outside λ force wt H=192. In fact for wt H=128 the affine-flat argument above proves that at least one complement is required and that a nonzero extra slope off λ forces at least four discrepancies on those labels.

Finally suppose h takes values outside J₂. Here u=0 and wt V=wt H=192. On s=m the slope of H is (m+t)h, and λ differs from m+t by a constant since D+H+δ is quadratic. Thus the image of r modulo J₂ is λa(e)w plus an affine function of (e,λ). Off λ a nonzero image anywhere would cost at least four increments of 16 for wt λ=6, or two such increments for wt λ=10, both impossible. Hence the affine remainder is a constant vector times λ. For wt λ=10 at least four labels in λ would still have a nonzero image, giving d≥80+4·8=112. At wt λ=6 the image on λ is nonzero at two, four or six labels, by the hyperplane intersections of its six-point support. Six would give d≥96. Each nonzero image costs eight beyond the base 48. Other excesses are 16 or 32, so either exactly two labels in λ have an excess of eight with no other excess, or the total excess is 32 spread over at most four labels. This last case is covered by allowing any four exceptional labels.

## Finite checks

Run `python3 check_decomp448.py` with NumPy 2 or later. The [checker](check_decomp448.py) uses the [same affine slope, parity and symmetry reductions](pure512.md) with α=0. Translation normalizes m to L or its complement. The three v representatives meet A in 6,2,4 points respectively. For each common b polar g one can identify g and g plus the b polar of Q by adding Q to F₀, which preserves the tests, changing the sign in Δ globally. For all transforms one uses p=232 and the exponent A+g+aₑ+L on Q=1,s=m.

In Case 1 enumerate all 155 plane directions. On ordinary labels use 7k−6o, where o is the maximum overlap with any of the eight planes. The contribution 7B always uses the minimum on the opposite level over any of these planes and any affine correction to A+g. For one complement subtract 6·88, leaving 116 units and charging at least k on the exception. For two slope exceptions subtract 6·80, leaving 72 units. Charge k+6 max(0,k−12) on each exception, valid even at larger weight since i≤d there.

Only g equivalent to zero passes these local bounds. With g=0 the best slope on each ordinary row is uniquely zero, and the cost of six minus the number of exceptions times the least change exceeds the spare budget. Thus all slopes vanish. Three constant flips are unaffordable. For the single flip take the cheapest price on each m level and test Δ at every point of that level. There are 560, 560 and 704 transform tests respectively for the one-complement case and none for the two-exception case. All exceed the budget.

In Case 2 enumerate all 155 rank-two polars and all λ and exception patterns. After subtracting the base 6d, use 7k on ordinary λ=0 labels and 7k−6o inside λ, now taking the largest overlap with one of four 3-flats. Charge k on exceptional labels, adding six times the smallest such overlap for a known complement inside λ when wt V=128. In the two-exception row a single excess of 32 is covered by relaxing an extra ordinary label. Always charge 7B using the minimum for A+g+(1+λ)P plus an affine correction on the opposite level. The table gives the numbers of transforms after local screening, slope compatibility and odd parity of the constants of F₀+A+g on Q=0, s=m. This parity follows from the single fourth term δ in F₀ after substitution, as at 512. The last two rows allow h outside J₂. The numerical allowances include Δ only through its lower bound 1536 at wt V=128. At wt V=192 they use E≤552 alone, testing the other budget afterwards.

| wt V | wt λ | Exceptions | Units left | v hits 6 | v hits 2 | v hits 4 |
|---:|---:|---|---:|---:|---:|---:|
| 128 | 6 | outside | 164 | 600 | 600 | 80 |
| 128 | 6 | inside | 260 | 9360 | 9360 | 1758 |
| 128 | 10 | inside | 68 | 0 | 0 | 0 |
| 192 | 10 | none | 72 | 0 | 0 | 0 |
| 192 | 6 | two | 72 | 0 | 0 | 0 |
| 192 | 6 | one | 168 | 960 | 960 | 128 |
| 192 | 6 | none | 264 | 960 | 960 | 128 |
| 192 | 6 | two inside, excess eight each | 168 | 1800 | 1800 | 240 |
| 192 | 6 | four allowed | 72 | 0 | 0 | 0 |

For clarity, the slope pruning uses the common unique best slope off λ. At wt λ=10 two deviations there cost too much. At wt λ=6 five deviations cost too much. A nonzero affine discrepancy on the ten labels must then occur exactly four times and have a single nonzero value, since its six zeros force an affine hyperplane of zeros. Try every such affine discrepancy and every additional vector times λ. Enumerate both constants on each label within the remaining allowance, retaining odd sums.

With wt V=128 every transform exceeds the available budget. With wt V=192 and no excess at wt λ=6 the maximum permitted W is respectively 51, 51 and 54, contradicting W≥55. Consider the row with one excess of 16. The maximum permitted W when this is inside λ is respectively 44, 44 and 47, contradicting W≥48. When outside λ the maxima are 40, 40 and 54, contradicting W≥55. Finally the row with two excesses of eight forces W at most 44, 44 and 47 respectively, contradicting W≥64. This completes the exclusion.
