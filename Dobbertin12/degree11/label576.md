# The 28-label case at 548 and u=512

For biased t use the [uniform penalty notation](delta548.md). If M is independent of y translate to M=L or 1+L. Here we exclude **M=1+L**. The 28 labels on L=1 are called inner and the 36 labels on L=0 outer. Write o=111111 for the exceptional outer label. The inner α-one count is 16 at n=496 and 12 at n=528.

We use the paired counts k,p,d,i,W as in [the label proof at 544](labels_next.md). Here F₀ is counted in k on the inner labels at Q=α, K in p on the outer labels at Q=α, d counts D on the inner labels and i denotes the overlap of d and k. Use

    K=F₀+M+D+LR,   D+H+δ+Lα and K+A+H quadratic or lower.
    E=6(d−i)+7(k+p),      E≥6d+k+7p.

The [paired costs](switch532.md) with the one possible exception in Z*, the [Δ bound](delta548.md) and the [sparse Z estimate](pure448.md) give

    32(E+6W)+Δ ≤ 32·596 or 32·748,      E+6W ≤ 516 or 668,
    E+6 wt V ≤ 1304 or 1496.

In the second estimate Z* has fourteen half coefficients and one possible difference of magnitude 24, adding 512 in original units. W covers at least every H one away from y=0 on each outer label except o. For every fixed y, D has fourth part σ₄(e) in e, so its inner and outer weights are both odd by multiplication by L or 1+L. In particular d≥16.

## Section tables

The [integer checker](check_label548.py) gives the following data.

* On four bits the least weights of A plus a fixed quadratic polar and an affine adjustment, on Q=0 and Q=1 separately, are (1,0),(0,1),(1,2),(0,3) with multiplicities 2,20,30,12. Thus k≥12. Each miss costs at least two by parity.
* For a quadratic in e with fixed polar apart from zero or the polar of L, the pair of minimum weights on outer and inner labels dominates (6,6) or (8,4). For the two exceptions the minima are zero, achieved only by zero on the relevant level. An affine hyperplane meets the inner set in 12 or 16 labels. On an intersection of 20 outer labels and an affine hyperplane, a quadratic restriction has weight zero or at least two. If zero then on the hyperplane the quadratic is zero or L. For this last test, permute coordinates of the hyperplane normal and consider both offsets. The 64 polars permitting a zero restriction are accounted for by products of the defining affine bit with linear forms, plus either zero or L. These yield all 64 since the polar of L has rank six.
* The minimum weight of δ plus a quadratic or lower word on the inner labels is three.

## Removing the cubic

Suppose H and hence D have a pure y cubic. Then d≥56 and W≥35 by the minimum weight two. Weight V of at least 192 is impossible since 6·56+12+6·192>1496. Thus V indicates an affine 7-flat by the quartic minimum and gap, and the projection forgetting z is injective as H is nonzero. Its image is H. The fibers on the 64 labels are parallel two-point lines, with shifts affine in e.

Consequently d≤76, and some inner D section has weight two. Its line is parallel to the H lines by equality of cubic parts. Absorb the fixed difference of their y polars by a common translation of the H lines. Indeed translating a product of three affine defining forms by a fixed vector changes it by a quadratic or lower word in e,y. We are left with a perturbation of these lines by an affine y word with slope affine in e and constant δ plus a quadratic or lower word on the inner labels. A nonzero slope costs at least six in place of two at twelve or more labels. Otherwise at least three lines are complemented, giving d≥56+36=92. Both are impossible.

## The y polars

The y polars of D and H are affine in e and differ by a constant. A nonzero constant polar would force d≥112 or W≥35·3, impossible. For nonconstant polars let h,j count their nonzero occurrences on inner and outer labels respectively. We have h≥12,j≥16 and

    d≥4h,    W≥3(j−1).

The bounds force n=528. If the image dimension is at least two then j≥24, since the zero fiber is contained in a four-flat meeting the outer set at most twelve times by polar rank at least two. This is impossible. Thus both families take zero and the same nonzero polar P, necessarily of rank two since rank four costs at least six points per section in d. Write the D polar as θP for a nonconstant affine bit θ.

If wt V=128, then as above H is an affine 7-flat and its fibers are parallel y planes on a hyperplane of labels. Write it as its support bit times the product of two y forms shifted by affine label bits. The support bit equals θ or 1+θ. Replace it by θ, changing H by a quadratic or lower word. On inner labels D is now this product times θ plus a y-affine perturbation with slope affine in e and constant δ plus a quadratic. We have d≤66. A nonzero perturbing slope somewhere on the inner θ=0 labels would occur at least four times there, since two independent hyperplanes intersect in a four-flat containing at least four inner labels. The slope therefore equals θ times a constant vector. A vector outside the two factors costs eight in place of four on at least twelve labels. Otherwise absorb it by fixed shifts within the product, preserving the form of the constant. At least three complements add at least 24 to the base 48, again too much.

For wt V≥192 we have E≤344, hence d≤55, h=12 and p≤6. All inner θ=0 sections of D vanish. On the outer labels the polar of K+A is g+θP, with g the polar of F₀+A+LQ. If θ and α are independent, each θ value sees at least four outer labels of each α value, so p≥8 by the table. Thus θ=α by the count of twelve inner ones. We need zero minimum on both outer levels, forcing g of type (0,1) or (0,3) and g+P of type (1,0). In particular k on the inner α=1 level is at least twelve. On inner α=0 it is at most six since those positions have no overlap. There the optimum in the table is unique, so at most three slopes of F₀+A+LQ can differ from its preferred slope. This affine slope map is constant on the entire α=0 hyperplane by the four-flat bound, hence constant also on α=1.

On the twenty outer α=1 labels the minimum is zero and any nonoptimal slope costs at least four since the minimizing word vanishes on Q=1 and affine hyperplanes meet that level in at least four points. At most one K slope could differ. Its components are quadratic or lower in e, so the intersection test above makes the slope constant on all inner α=1 labels as well. Thus D has constant slope there relative to P. If its weight can attain four, then it is four or twelve, and otherwise eight. Since d≤55 all twelve D sections agree exactly, contradicting the odd inner weight for each y.

## Affine sections

All k,p counts now use the same y polar after removing A and restricting to Q=α. Hence k+p≥32. Let h count nonconstant D sections on inner labels, and j nonconstant H sections on outer labels. These two slope maps differ by an affine map and have degree at most two. If h or j is positive the pair (h,j) dominates (4,8),(6,6),(12,0) or (0,16) by the table applied to a nonzero component. We have

    E+6W ≥ 48h + 42 max(0,j−1) + 7(32−h).

Indeed a nonconstant D section costs at least 48. On the remaining labels and all outer labels one may charge seven times the minima from a dominated pair (1,0) or (0,1). A constant-one D section more than covers this. Each lower bound exceeds 668.

The H slope now vanishes outside L and so is L times a vector. If nonzero then wt V≥wt H≥224, impossible since E≥224. Therefore H depends only on e. The D slope is affine and vanishes on the spanning inner set, hence vanishes identically. Let I be the set of inner labels where D=1, with odd size r=d/16. Since 96r+7(32−r)≤668, we have r=1 or 3.

Write K=A+g(y)+l(e)·y+c(e), where g is a homogeneous quadratic and l affine. The bound k+p≤95 leaves only types (1,0) and (0,1). On each α level the preferred slopes are unique for (0,1), and a nonzero discrepancy occupies at least 32 labels in total, costing at least 64 extra, impossible. For (1,0) any discrepancy at α=1 costs at least four on at least sixteen labels, again impossible. The slope is then constant on α=0 as well, necessarily minimizing there. Fix the optimal constant for each of these two slopes on its own level. The actual constant of K differs by a label word G, with G+H quadratic or lower. Thus

    k+p ≥ 32+4 wt(G+[e in I]),

since the corrections in k differ from K by D and every complemented minimum costs at least four extra. For x the size of the intersection of G with I, we have i≤x+10(r−x), hence

    E ≥ 224+28 wt G+64r−2x.

In particular wt G≥16 is impossible. If H is zero then G=0 by the quadratic minimum. Otherwise wt H is eight or twelve by the cubic minimum and gap, since 16 wt H≤wt V and 6 wt V≤1496−224. Thus G is nonzero of weight at least eight, giving E≥448+62r. This also eliminates wt H=12 by the second bound.

Suppose H indicates an affine three-flat. This flat has at least two outer labels since L=1 contains no affine three-flat. Indeed a constant three-flat for L must have maximal isotropic direction, and the sum of the sign of L comes entirely from that coset, with positive sign. Let j count the outer labels in H. On each of the 8−j inner labels in H the contribution to W is the weight of V₀+B, since exactly one z value has J=0. At all other inner labels it is the weight of V₀. Their y fourth part before adding B is common to all labels. As B has y fourth part one this gives at least 8−j in W. Including outer labels gives W≥15j+8−j−14[o in H].

For r=3 this exceeds the allowance 668−634 in units of six. For r=1 we have W≤26, forcing j=2 and o in H. Let x₀ be the other outer label in H. The vector sum of the inner support of δ is o by expansion, and that of the inner support of H is o+x₀ since all eight points sum to zero. The inner support of any quadratic or lower word has zero vector sum by multiplication by L and one coordinate. As D+H+δ+Lα is quadratic or lower, the unique point of I would equal x₀, a contradiction.

## Final signs

We have H=G=0, and r=3 from the minimum weight of δ plus a quadratic on the inner labels. The word P=D+(1+L)α differs from δ by a quadratic of e. The [table checker](check_label548.py) verifies that up to permutations of the five forms (y,parity y) and adding R to K, the two optimal words on α=0,1 are represented by the three records (g,l₀,l₁)=(0,0,0),(0,17,0),(1,19,0). Here 1 as quadratic mask means y₁y₂, and bit 16 in an affine mask denotes the constant. These operations preserve the counts and absolute transforms. Adding R to K changes its sign only by a global minus on the even test.

The [last checker](check_label576.cpp) takes all 112 choices of P attaining inner weight three and the 126 nonconstant affine α. At M=0,R=1 the sign exponent is K+P+1. At M=1,R=0 it is K+P+1+α. Global and affine modulations may be dropped separately, so K+P suffices on both channels. Of 42336 comparisons, 21168 pass the even inequality for Δ. For each, the [odd penalty](switch532.md) with coefficient 36−8K exceeds the remaining allowance. This proves the exclusion.
