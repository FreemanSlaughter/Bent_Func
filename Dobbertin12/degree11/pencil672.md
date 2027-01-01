# Weight 672 in degree nine with a zero nine-flat

Let T be the eleven-bit cubic residue in the [degree-nine reduction](phase576.md), nonconstant on every hyperplane. Suppose it has weight 672 and vanishes on an affine nine-flat. **There are exactly 41 affine classes.** **The phase tests exclude 24 classes.** They exclude all five with minimum hyperplane weight 128, all 14 with minimum 192 and period quotient of dimension at most nine, and all three with minimum 224 and period quotient of dimension at most nine. They also exclude P13 and P26 on ten essential coordinates, and reduce P10 to two phase records. Every remaining class here has at most one independent period. The zero-flat hypothesis is essential to this list.

Run [verify_pencil672.sh](verify_pencil672.sh) from this directory with NumPy 2 and a C++17 compiler. The proof uses the [weight-656 classification](pencil656lo.md), the [coupled-direction argument](medium656lo.md) and the [seven-cut argument](small640.md). A further test below uses exterior multiplication to recover a short list of possible volumes from a pair of low-weight words.

## Classification

A minimum hyperplane weight m below 224 is 128 or 192 by [Kasami–Tokura](cubicfactor.md), and the minimum section contains a zero nine-flat. For a zero nine-flat z=u=0 let g₁,g₂,g₃ be the restrictions on its other translates indexed by z+2u. These nine-bit words are quadratic or lower and their sum is affine, by expanding T in z,u. Each weighs at least m and their weights sum to 672. Thus m≤224, and even at 224 a minimum section can be taken through the given zero flat.

### Minimum 128

Put T=x₁x₂x₃+uG on three x bits, one u bit and seven y bits, with G quadratic or lower. As in [the 656 normal form](small656lo.md), pair off the pure y polar of G into t pairs. Translate the paired coordinates by affine functions of x to remove mixed and linear terms in them. The remaining y coefficients are affine in x. Their simultaneous zero set V is nonempty since the sign sum on u=1 is −64. If the coefficients have rank k, put them into x₁,…,xₖ and zeros. Any affine change of x on u=1 is available, by using an independent translation on u=0 to preserve the triple indicator. On u=1 the resulting x-only term h is a triple plus a quadratic or lower. Summation over y gives

    2^(7−t) Σ_{x∈V} (−1)^h(x) = −64,     k≤min(3,7−2t).

For t=1 this requires a point, for t=2 the negative set has size 5, 3 or 2 on the whole space, a plane or a line, respectively. For t=3 the whole space would require even weight, excluded by the cubic coefficient, leaving the entire plane as negative set. There is no other t. In each case the restriction is unique up to affine change, since three distinct points in the three-space are affinely independent. The difference of two such x terms agreeing on V is a quadratic or lower in the ideal of x₁,…,xₖ. It can be absorbed by affine shifts of their y partners. Thus the five classes A13, A20, A21, A22, A31 have the form

    T=x₁x₂x₃+u(1+Σ y_{2i−1}y_{2i}+Σ xᵢy_{2t+i}+L),

where the sums have t and k terms, respectively. Use L=x₁x₂+x₁x₃+x₂x₃ for A20 and x₂x₃ for A21, with L=0 otherwise. The [checker](check_small672.py) verifies the weight, minimum and pairwise distinct Walsh/autocorrelation signatures.

### Minima 192 and 224

The first label has weight m. By the quadratic weight formula the possible ordered triples, after interchanging the last two, are

| Weights | Polar ranks |
|---|---|
|192,192,288|4,4,6|
|192,224,256|4,6,2 or 4 or 6 or 8|
|192,240,240|4,8,8|
|224,224,224|6,6,6|

Here is the complete enumeration in [pencil672.py](pencil672.py). Write P,Q for the first two polars, of ranks p,q. Their covector images intersect in a space S of dimension s, with p+q−s≤9. The inverse alternating forms on these images restrict to two alternating forms on S. This pair suffices up to changes of ambient basis. Indeed an isometry on S extends separately in each symplectic space by Witt extension. The two extensions agree on the intersection and hence define the required change of basis on the sum.

Normalize the first restriction to r/2 pairs and a radical. For the second take every alternating matrix, skipping only orbits of explicitly checked basis changes preserving the first. Complete each restriction to the desired symplectic dimension by pairing its radical with new axes and adding disjoint pairs. Invert to get the polars. The third polar is P+Q. Independent translations on the three nonzero labels are available by adding an affine function of z,u to the nine coordinates. For a nonbalanced quadratic all words of the specified weight and polar are translates, since their differences in linear terms lie in the polar image. For a balanced third label enumerate slopes modulo the image of P+Q, testing balance directly. Outside the combined images one additional covector suffices by change of basis fixing their sum. Either constant is possible by translation along a radical direction.

This gives 67 records before merging. Check the actual minimum by Walsh sums, discard the already treated minimum 128, and descend to the quotient by all periods. The checker verifies that the nonzero Walsh support spans the retained coordinates, so all periods have been removed. Equivalences descend to and lift from these quotients. [Search](check_high640.py) tries images of a basis from the Walsh support, requiring an invertible linear relabelling of the spectrum up to a sign character. The values on the basis determine that character. Each partial basis must respect the signed values on its span. The initial signatures and color refinements use absolute Walsh values and transforms of their level indicators, invariant under the same relabelling or its dual. These tests preserve every equivalence, and a successful full match gives an affine equivalence by inversion. The [list of representatives](pencil672_checks.txt) has 29 classes P00–P28 of minimum 192 and seven P29–P35 of minimum 224. Each integer in the last field is the bit mask of a monomial, with z,u in the two low positions.

## Phase cover and bounds

Use [the usual notation](phase576.md), writing D for the even-side defect to distinguish it from section weights dᵢ. Here

    D=294+3b/4+j/2+z₀ ≥ 295+3b/4,
    144 ≤ e=3c+4z₁ ≤ S(1024+D/2)/32−128−4D,

where S is the sum of the largest indicated absolute Walsh values of q. Scan even D from 296 through 698. The bound decreases by Parseval since the tail magnitudes are at most 64, and Cauchy–Schwarz excludes 698 and beyond. The [phase generator](phase656lo_gen.cpp) applies this test first at 296. It uses the [two-stage cover](phase608.md) with the first projection onto products avoiding x,u for A, or z,u for P. On P10 and P13 the first projection additionally avoids bit 4 (zero-based). On P26 it omits products within bits 2 through 5. In P the optional [affine symmetries](p672extra.json) come from signed Walsh matching. The driver verifies their linear parts are involutions and the generator checks the affine maps on every input. Completeness does not require the full symmetry group.

On any zero flat use the [joint costs](phase576.md) for the inactive B weight A there and the four C weights dᵢ summing to c. The fourth parts of these five words are K and K+Gᵢ, where Gᵢ=Γ(Pᵢ) for the phase polars. In the cost table it suffices to cap A at 124 and each dᵢ at 128, since all comparisons involving a capped weight then hold. Retain only records with an allowed A≤b. If the phase has 1024 magnitudes 64 and the rest zero then

    3(b+c)+4z₁ ≤ 740,    b+c ≤ 246.

If it also omits a free bit, [the pair moment](typeii512.md) gives 30b+9e≤8408−40(294−224)=5608, hence b+c≤207. The [filter](filter672.cpp) uses these costs for P.

## Elimination at minimum 128

Use the seven cuts by u and a nonzero linear functional on x, choosing label zero to omit the active triple at u=0. Their A values sum to 4b₀, where b=b₀+β splits by u. Thus the seven lower bounds must sum to at most 4b. Of the [cover records](small672_checks.txt), 416, 2, 1, 0, 0 pass in the displayed model order. For all 419 the checker verifies the spectrum above, every restricted phase rank six, a free direction h with Δₕq=u, and pure y phase rank two on both levels.

On each cut the contraction of K along h is shared by all five words. If it vanishes, call the cut stationary. By [the stationary identities](small640.md) with ε=0, the quadratic derivative polars Fᵢ of the C words sum to the pair X on the remaining two x bits. A nonzero polar costs weight at least 64. If the B derivative polar E₀ on the zero flat vanishes and only one Fᵢ is nonzero, it equals X. Then on each u=1 label both the B derivative polar and its sum with the residue polar have rank six. Counting derivative ones on inactive points as in that note gives β≥(1024−544)/4−256/8=88.

* A=0 forces all dᵢ≥64. Thus A≥32 everywhere and b₀≥56. If A=32, the mean comparison forces all dᵢ≥48, giving b+c≥248.
* Now A≥48 everywhere, b₀≥84 and c≤162. If A<64 on a cut, every dᵢ is positive. A nonstationary cut excludes dᵢ=32 by [invariance](class0.md), so c≥192. On a stationary cut E₀=0 and exactly one Fᵢ is nonzero, since two would give c≥192. But then β≥88 and c≥160, again impossible.
* Hence b₀≥112 and c≤134. If all C sections on all cuts were positive, each u level would weigh between 64 and 70. The weight gap forces each split to be 32 and 32. Thus every x fiber weighs eight by Walsh inversion. On each x plane the word is an affine five-flat indicator, so the fibers are cosets of a common three-space and their offsets modulo this space are affine on every plane, hence affine globally. This would make each level an affine six-flat indicator, of degree four. But the [sign expansion](small640.md) gives fifth part x₁x₂x₃R, with R the pure y polar of rank two.
* A zero C section costs z₁≥8, hence c≤122. Every cut must now be stationary since nonzero contraction would require four positive weights. Both levels have positive C weight by the fifth part, so c≥64+32 by the polar sum. Hence b≤150 and some A≤4b/7<88. This cut has a zero C section, giving K=Gᵢ. By [rigidity](last448.md) E₀=0. Only one Fᵢ is nonzero, forcing β≥88 against b₀≥112 and c≥96.

This excludes all five A classes.

## Further eliminations at minima 192 and 224

The [second checker](check_medium672.py) splits its surviving phase records into two groups. In both, all four phase polars have rank at least six. In the first the spectrum consists of 1024 magnitudes 64 and zeros. In the second the spectrum either has that form or has 16 magnitudes 128 and 960 magnitudes 64, the latter giving an even tighter bound. Write β=b−A.

### Coupled direction

Here a linear combination h of free bits satisfies Δₕq=λ for a nonzero label form λ. T ignores h. Use the [stationary and moving tests at 656](medium656lo.md), with the actual residue weights and ranks. Specifically, for the nonzero label j where λ vanishes, put nᵢ=(512−wt gᵢ)/2 and let wᵢ be the half-rank of the polar Zᵢ of gᵢ.

If K contracts to zero along h, the derivative polars Eᵢ,Fᵢ of B,C satisfy Eᵢ+Fᵢ=L+λ(i)Pᵢ and ΣFᵢ=Zⱼ. A=0 forces all dᵢ≥64. Otherwise the function `stationary` scans all half-ranks of E₀ and Fᵢ, charging the quadratic minima on eight bits, the inactive derivative bounds Uᵢ of the cited argument and 4z₁≥32 for a vanishing C section. There can be at most one zero since the three Zᵢ are nonzero, so all Pᵢ and hence all Gᵢ are distinct. Every minimum of 3(A+β+c)+4z₁ obtained this way exceeds 740.

If the contraction is nonzero, the derivatives of B on the three nonzero labels have a shared nonzero cubic part on the eight-bit quotient. Since T ignores all free bits, any one of them may be removed to identify this quotient. Stack the evaluation matrices on the inactive sets, with 56 shared cubic columns and three independent blocks of 37 lower columns. Adding the cubic columns increases the rank by 56. Thus one derivative is nonzero on its inactive set, and its product with 1+gᵢ has degree at most five there on eight variables. This gives β≥8, so A+c≤238.

For a fourth part J let rₖ(J) be its exterior multiplication rank on k-forms. If all r₁(Gᵢ+Gⱼ)≥6 for distinct indices, the [moving tests](medium656lo.md) suffice immediately. A=32 forces all dᵢ≥64, A=48 forces all dᵢ≥56, and A=56 or 60 forces all dᵢ≥48. At A≥64 two dᵢ cannot equal 32 since their volumes would share the three factors of the nonzero contraction, making their sum a volume or zero. Thus A+c≥64+32+3·48=240. Where the rank condition fails, `moving` applies all seven tests from the cited note with the same reduced allowance, including the projection comparison against a partner of weight 32. No weights remain.

### Recovering a volume from low weights

This test does not need a coupled direction. Here all Pᵢ have rank six, with images Wᵢ, and all pair differences Dᵢⱼ=Gᵢ+Gⱼ have r₁≥8. Write L(J) for the [pairing bound](phase576.md), zero for J=0 and otherwise 2(1+r₁(J)+r₂(J)) rounded upwards to an allowed weight. Put M=246, reduced to 207 when the pair moment applies. We have A+c≤M.

A=0 would again force c≥256. If A=32 then K is a volume, and dᵢ≥48 by the mean comparison. At least three weights dᵢ must be below 64, since 32+2·64+2·48>246. Thus the factor space of K lies in a triple intersection of the Wᵢ by [projection along a factor](medium656lo.md). Enumerate every four-space in such intersections and apply

    32 + Σ max(48,L(K+Gᵢ)) > M.

If a C section vanishes, K=Gᵢ, A≥64 and z₁≥8, reducing the allowance by at least ten in either spectrum bound, including the pair moment. The checker excludes this by 64+Σⱼ L(Gᵢ+Gⱼ)+10>M.

Suppose A≥48 and all dᵢ positive. If all are at least 48 the only possibility by the gap and budget is five weights 48. By [Kasami–Tokura](class0.md) each top then has two independent factors times a rank-four form, supported on a six-space. For each i, K and K+Gᵢ have disjoint factor planes contained in Wᵢ. Indeed Γ(Pᵢ) has no factor, and reducing modulo a factor outside Wᵢ would leave this factorless form equal to a form with a factor. In a basis adapted to both planes inside Wᵢ no monomial involving an outside axis can cancel between K and K+Gᵢ, since it would also contain all four plane axes. Hence K is supported on Wᵢ for every i. This would make all four Wᵢ identical, which is checked to fail.

Thus some dᵢ=32, with volume V=K+Gᵢ, and there is another dⱼ≤48 since 48+32+3·56>246. Put D=Dᵢⱼ. Then L(D)≤32+48−32·48/256=74 by the mean comparison. The fourth part V+D has at least two independent linear factors. Since multiplication by D has kernel dimension at most one, some such factor n satisfies

    n∧D=n∧V≠0.

This five-form is a volume with factor space precisely the span of n and the four factors of V. Enumerate all 511 possibilities for n. Keep a nonzero n∧D only if its multiplication kernel on linear forms has dimension five. Each complement of n in that kernel yields a possible V, and the 16 complements suffice. For each set K=V+Gᵢ. The checker tests each choice for exclusion by either L(K+Gⱼ)>48 or

    max(48,L(K)) + Σₖ max(32,L(K+Gₖ)) > M.

To strengthen the two searches over K, charge inactive B weight on each nonzero label using [the sixth part](nine640high.md). The product (1+gᵢ)Bᵢ has sixth part Zᵢ∧(K+Γ(Zᵢ)). When this is nonzero, add eight to the left side of the bound, by the nine-variable minimum for degree six. When the budget scan already gives b<48, the search starting at A≥48 can be omitted.

These tests leave two P10 records. Their core quadratic masks and single coupling covectors in generator notation are (830736384,16) and (4320397312,17). In both records the obstruction occurs at A=32 with all four individual floors 48. These are candidates for further exclusion, without any claim of realizability.

## Coverage

The [phase counts](medium672_checks.txt) have two summary lines per class. The first gives the index, cover size, count after the preliminary spectral test and count after the nine-flat filter. After any residual records, the final line gives the index, cubic rank increase, stationary minimum over all j, number excluded by the coupled test, number excluded by the volume test and number left. These are counts of records in a cover. Equivalent phases may repeat.

| Class | Cover | Preliminary | Nine-flat | Stationary minimum | Coupled | Volume |
|---|---:|---:|---:|---:|---:|---:|
| P00 | 27644 | 20578 | 198 | 848 | 181 | 17 |
| P01 | 55748 | 38584 | 365 | 848 | 365 | 0 |
| P09 | 118346 | 94078 | 492 | 848 | 478 | 14 |
| P10 | 336135 | 291263 | 344 | 848 | 312 | 30 |
| P11 | 179411 | 127496 | 932 | 800 | 854 | 78 |
| P12 | 160439 | 118508 | 873 | 800 | 826 | 47 |
| P13 | 327815 | 291398 | 799 | 800 | 463 | 336 |
| P14 | 443765 | 332826 | 1117 | 848 | 1097 | 20 |
| P16 | 208808 | 145881 | 982 | 800 | 982 | 0 |
| P17 | 63493 | 42148 | 235 | 800 | 235 | 0 |
| P18 | 20612 | 15370 | 117 | 848 | 117 | 0 |
| P19 | 202036 | 141700 | 925 | 800 | 925 | 0 |
| P20 | 40924 | 30824 | 373 | 800 | 373 | 0 |
| P21 | 15361 | 11492 | 44 | 848 | 44 | 0 |
| P22 | 14201 | 9471 | 167 | 752 | 167 | 0 |
| P23 | 13957 | 10080 | 210 | 752 | 210 | 0 |
| P26 | 341686 | 335166 | 107 | 848 | 107 | 0 |
| P33 | 18692 | 14930 | 36 | 960 | 33 | 3 |
| P34 | 402249 | 316728 | 813 | 960 | 813 | 0 |
| P35 | 19313 | 12894 | 23 | 960 | 23 | 0 |

**In total 24 of 41 classes are excluded** in this calculation. The remaining classes here are P02, P03, P04, P05, P06, P07, P08, P10, P15, P24, P25, P27, P28, P29, P30, P31, P32. Cubics with no zero nine-flat lie outside the classification.
