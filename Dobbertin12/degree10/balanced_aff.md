# Balanced rank-two parity with an affine odd phase

Suppose the four odd phases are quadratic or lower in the [balanced setting](balanced_two.md) and one is affine. The only surviving possibilities here are

    (u,r)=(0333,3000) or (0444,4000),     D=0.

Here u and r list the odd and even polar half-ranks. In particular all three nonaffine odd polars coincide and the common fourth part vanishes. We have U₁=0 and R₁=M=ΣUᵢ=ΣRᵢ. Thus R₂+R₃+R₄=0.

## The residual table

With the same rank constraints and cost entries as in [the two-large-rank proof](balanced_two.md) the [checker](check_balanced_aff.py) leaves the following rows, in units of further cost rounded down. No rank-eight divided square remains as D.

| u | r | D zero | Volume | Rank-six square | Other |
|---|---|---:|---:|---:|---:|
|0333|2111|—|—|—|7|
|0333|3000|65|29|53|53|
|0333|3011|—|—|1|13|
|0334|3111,4110|—|—|—|3,16|
|0344|3011,3111,4111|—|—|—|34,14,7|
|0444|3111|—|—|—|25|
|0444|4000|57|6|—|78|
|0444|4011,4111|—|—|—|38,18|

When a zero-polar even slice occurs it has T=0. Otherwise the nonzero affine charge of 112 in place of its table cost already exceeds the room. If r ends in 111 those three nonzero rank-two polars are distinct by the sum identity. At least two must incur an extra twelve each since D other has at most two linear factors.

For D other, every pair consisting of an odd correction of rank-eight phase and any word of fourth part D has weight sum at least 112, and below 124 only the pairs (32,80),(32,88),(56,64) in either order are possible. This follows by adjoining one unused bit in the [ten-variable comparison](../degree11/cubicflat.md). Each such pair costs at least 24 beyond the table charge on weights 32 and 48. Pair with H₁ and the zero-polar even corrections as available, using disjoint pairs. This excludes all rows containing a rank-eight phase except 0444 with r=4000. In this last row, if none of the three large corrections has weight 32, pair each with an even K to gain at least 30 per pair. If one has weight 32, D is a rank-eight divided square plus a volume, so all four corrections with top D weigh at least 80 each. This gains at least 96.

At 0444 with D a volume at least two large Fourier supports coincide, being parallel hyperplanes in a nine-space. Thus their two correlations sum to at most 256, down from 2·1272/9. Even allowing for the 2·60/9 extra already charged on these two large corrections by the rank-eight multiplier, this saves more than six.

At 0333 with r=3011 and D a rank-six divided square, all three large corrections must vanish by the remaining room of one. Then their polar forms coincide because Γ determines a rank-six polar, contradicting R₂≠R₃. If D is other, at most one of H₁,K₂ exceeds 48 or one of H₂,H₃,H₄ exceeds 32. Any excess costs at least six on the former group and twelve on the latter. More precisely H₁,K₂ have the same fourth part, so if either has weight 48 the other is 48 or at least 64 by the [low-weight alternatives](elliptic862.md). If neither is 48 then both are at least 56, costing twelve. In that event all three large H have weight 32. Their tops are volumes, hence each large H is invariant on its polar radical unless its volume uses a covector outside the six polar coordinates. Such an outside volume would force every word with top D to weigh at least 64 by projecting it away, which exceeds the room for H₁,K₂. Therefore each large H of weight 32 incurs a loss of at least six by the [row estimate](balanced1233.md). This applies also if H₁ or K₂ weighs 48. Three losses cost eighteen, and two plus a weight increase cost at least 24, impossible.

## Three equal rank-six polars

Now u=0333 and r=3000. Put C=U₂=U₃=U₄. Write z for its three radical coordinates. Before charging the affine odd slice and any corrections the budget is 269. The three large slopes on z are distinct since coincidence costs at least 128, exceeding the budget together with the minimum correction costs in each nonzero D row.

Put Pᵢ=Hᵢ+Kᵢ for i=2,3,4. Its fourth part is Γ(C). For any radical direction v, write Wᵢ(v) for the polar of its difference along v on the eight-bit quotient. The [plane relation](balanced1233.md), retaining the K terms on the left, gives

    Wᵢ(v)+Wⱼ(v)=((ζᵢ+ζⱼ)·v) C,

where ζᵢ are the three slopes. Thus at least two indices attain rank at least four somewhere. In fact if any index has Wᵢ identically zero, both others attain C. A rank-four difference requires weight at least 96 in Pᵢ, a difference with polar C requires at least 120 as in the preceding proof.

Suppose D is a rank-six divided square. If D≠Γ(C), all three large H are nonzero, costing at least 24 each in place of eight. Only five units remain, so each H has weight 32 and D+Γ(C) is a volume. This forces D supported on the six-space of C. Otherwise contraction along a radical direction of C on which the polar underlying D is nonzero gives a cubic of support dimension five by the paired expression for a rank-six divided square. This cannot be a contraction of a volume. Thus every large correction ignores z and incurs a loss of at least six.

If D=Γ(C), any nonzero large H is cubic or lower, costing at least 48 instead of eight. This leaves at most thirteen, so all zero-polar K have weight below 88 and ignore z by the [rigidity bound](../degree11/last448.md). Two large H vanish, contradicting the plane relation. If all large H vanish, at most two of K₂,K₃,K₄ can vary in z since each variation costs at least 3(88−64)/4=18 extra. One invariant K thus forces each other K to weigh at least 120, costing at least 84 extra, impossible.

Suppose D is other and uses only the six-space. An index attaining difference rank four or more in Pᵢ requires at least 128 combined weight on Hᵢ,Kᵢ. Indeed both fourth parts ignore z. If one difference vanishes, the other requires at least 96 on its parent. If both are nonzero, both parents weigh at least 64. More precisely the sum required is at least 128 in every case, since the parent minima are 32 and 48. This is at least 48 beyond their combined baseline of 80. At least two indices require this, costing at least 72 beyond the baseline.

## Outside fourth parts

Here is a useful observation about a word of fourth part Γ(C)+V, with V a volume using m≥1 outside coordinates. Choose six core coordinates x and three others z so that V is a product of 4−m core coordinates and m of the z. Every six-bit section weighs at least eight. At weight eight it spans affinely, with zero sum and full second-moment rank as in the [row bound](balanced1233.md). A different section with the same cubic part weighs at least fourteen. Indeed a nonzero quadratic or lower difference weighs at least 24 unless it indicates a four-flat. A four-flat contains at most five of the eight points since any seven are affinely independent. A nonzero affine difference gives the stronger bound 24 for the new weight.

For m=1, a word below 72 is invariant along both remaining radical coordinates. Otherwise within a group of four sections of common cubic part at least two differ from a chosen section of weight eight, costing twelve extra. If that group has no section of weight eight then it already costs eight extra since each weight is even.

For m≥2 the eight sections have the same cubic part. If total weight is below 80, some section weighs eight, and at most two differ from it. The polar parts as functions of z have degree at most two, and at most one for m=3. In the latter case all are the same, and any distinct section has weight at least 24, impossible. For m=2 at least two differ, since the polar function is genuinely quadratic. Thus the weight is at least 76. The exceptional two polar differences from the majority are equal by even parity. That common difference is the pair of core coordinates in V by the prescribed quadratic coefficient in z. Consequently all differences of core polars are multiples of this same pair.

Suppose D is a volume. If D uses only the six coordinates, any varying zero-polar K costs at least 24 extra by the quadratic difference bound. Thus at most one K varies. If one varies, the other two indices have H weights below 72 and can only give differences of polar rank at most two, contradicting the plane relation. If none varies, two H must have weight at least 96, costing at least 48 extra.

Now D uses m outside coordinates. For m=1, two slopes differ on a direction v annihilating D. Along v all K,H differences are quadratic or lower. A nonzero K difference requires weight at least 64, so at most one K varies in that direction. If one varies then all H have weight below 72 and ignore v by the observation, leaving only a K difference of rank at most two. If none varies, one H must weigh at least 96, leaving the other H below 72. The latter ignores v, forcing the former to attain difference polar C. Since its top is Γ(C)+D, the difference alone costs at least 112 in weight, too much. For m≥2 each large H weighs at least 76 by the observation, costing 27 beyond the table in total. Each K is then a five-flat indicator with normal space that of D, and each H has weight below 80. The polar difference on the six core coordinates is therefore a multiple of the same pair for every H and K. This cannot yield C.

Finally let D be other and use outside coordinates. If no large H has weight 32, each pair Kᵢ,Hᵢ weighs at least 104. Indeed a pair at weight 48 each would give two fourth parts with two independent factors each by [Kasami–Tokura](elliptic862.md). Contract in an outside direction giving a common nonzero cubic. For a fourth part consisting of two factors times a rank-four form on complementary coordinates, this cubic either has a unique linear factor in their span or is a volume containing both factors in its three-space. The first case occurs on contracting one of the factors nontrivially, by changing basis on their two-space and projecting away the other factor. Otherwise contraction of the rank-four term gives the second case. Thus the two factor planes would meet, since in the second case both lie in the same three-space. This contradicts the absence of factors of Γ(C). The next weight above 48 is at least 56 by the same low-weight theorem. Consequently 3·104+48=360 in weight, costing 270.

If one large H has weight 32 then D=Γ(C)+V with V an outside volume. All four of H₁,K₂,K₃,K₄ have weight at least 64, leaving at most five units. Thus the large H are all five-flat indicators of normal space that of V, and all K have weight below 72. By the observation V uses just one outside coordinate and all corrections ignore both remaining radical directions. Two slopes differ on one of these directions, the final contradiction.

## Additional conditions in the two zero-D rows

In each surviving row H₁ and K₂,K₃,K₄ vanish. These words are cubic or lower, so any nonzero one costs at least 48.

For 0444 the preceding support coincidence comparison removes at least 2(1272/9)−256−2·69/9=34/3 from the room, leaving less than 48. For 0333 the three large slopes remain distinct. At least two of the last three K vanish, since the room is 65. Take the corresponding two large odd indices. Their combined cost from weights and losses alone exceeds 155, by the [final zero-D argument at 1233](balanced1233.md). Indeed the plane relation holds for that pair, each large cost is at least 66, and the contradiction there uses only these facts and a pair budget of 155. The third costs at least 66. Thus 48 more would exceed the available 263 after reserving six on the first even correction. This proves the vanishing claim.

In 0333 the same bound now holds for every pair, so the three costs together exceed 232.5. On the four low slices the indicators of Y₁ equal to its phase sign and of X₂,X₃,X₄ equal to zero have degree at most five with common fifth part, by [the parity reduction](balanced2.md). A nonzero fifth part costs at least 4·16, and otherwise any nonzero indicator costs at least 32. At most one of these units overlaps the reserved origin, and 232.5+31>263. Both are impossible. Thus |X₂|=|X₃|=|X₄|=8 everywhere, and Y₁ differs from its phase sign by ±8 everywhere. The origin must lie on the first even slice.

Furthermore none of the large H in 0333 can ignore the common radical. Otherwise the other two differences must each have polar C for some radical direction. Such a parent has weight at least 120. For a difference weight of at least 128 the same product bound gives a parent weight of at least 128+8=136, hence cost at least 102. Otherwise the quadratic weight formula gives difference weight 112. At weight 112 it lives on the six core coordinates with 28 ones. Its sign can be used as r after affine modulation. Taking its indicator for m in the row estimate gives l≥2·28/4=14 since σ hat(mr)≤4. Each such large phase therefore costs at least 102. Twice this plus 66 exceeds 263.
