# Balanced rank-two parity forces three large odd ranks

Suppose the parity of W/8 on twelve variables has the balanced form ab+c and all four odd phases on the nine core variables are quadratic or lower. In the notation of [the balanced comparison](balanced_one.md), **at least three of the four odd polars have rank six or eight**. This result concerns quadratic odd phases only.

The [rank-two small phase proof](balanced1233.md) leaves the sorted odd half-ranks u=2233,2234,2244 if exactly two are large. Write Uᵢ,Rᵢ for the odd and even polars, rᵢ for the half-ranks of Rᵢ, and M for their sum as forms, so Uᵢ=Rᵢ+M and M=ΣUᵢ. Recall that the corrections Hᵢ,Kᵢ have fourth parts D+Γ(Uᵢ), D+Γ(Rᵢ). All subspaces supporting forms below are spaces of linear forms, with the support of a two-form being the image of its polar map. A volume denotes the product of four independent linear forms in the exterior algebra.

## Costs

The six-rank estimate with D=0 in [the preceding proof](balanced1233.md) gives at least 66 on such an odd slice, counting 3h/4 on h=wt H plus the correlation loss l. With D a volume, we improve the previous 36 to **48**. Indeed if h<64 then D uses just the six polar coordinates, since otherwise one can project D away, retaining a rank-six divided square on each of eight parallel six-flats. Each radical difference is quadratic or lower on the eight-bit quotient, so H ignores the radical. The core word on six bits has even weight by degree. Thus h≥48 forces h=48.

On six bits the six core ones have zero sum and the second moment matrix on the linear coordinates is the complementary two-form of Γ(U)+D, by the full-degree coefficient rule. Its rank is at most four since the constant row of evaluations is a nonzero radical vector. The complementary two-form of Γ(U) is the inverse polar of U. Adding the complementary decomposable two-form of D lowers its rank from six to four only when the complementary pair is nonsingular for U. This follows by symplectic basis extension in the two possible cases, paired or orthogonal. Hence take paired coordinates with U=12+34+56, D=3456 and Γ(U)+D=12(34+56), writing digits for coordinate forms. The radical of the linear second moment matrix is spanned by 1,2. Its rank is four, so the space spanned by the constant and linear evaluations has dimension exactly five, with radical spanned by the constant. Indeed the constant is orthogonal to all evaluations and the ambient space has dimension six. Thus the first two coordinates are constant on the support. On that four-flat H has quadratic part 34+56 because it is the indicator of the two fixed coordinates times a quadratic of that polar.

Translate so the six occupied rows on the core have first two bits zero and the quadratic 34+56 equal to one. Retain r the sign of 12+34+56, up to affine modulation. With coordinates numbered from the least significant bit, the occupied rows are 12,28,44,48,52,56 in decimal notation. In the [row estimate](balanced1233.md) take m to indicate the five occupied rows other than 48 together with 49,50,51. The [checker](check_balanced_two.py) verifies that the maximum signed coefficient is two. Thus 2l≥5·6−3·2=24, giving 3h/4+l≥48.

For an odd polar of rank eight the [earlier estimate](balanced_one.md) gives the correlation C≤(1272−d)/9 where d is the slice defect. Thus reserve 1272/9 and charge each lower bound for d multiplied by 10/9. For lower ranks reserve 16·2^u. Subtract the usual 33 for the four odd slices and the origin, and subtract 0,56,84,98,105 at even half-ranks 0 through 4 for the minimum support weights. The extra charges used are below, **before** multiplying the last odd column by 10/9. Both lists are in order of increasing half-rank.

| D | Odd | Even |
|---|---|---|
|Zero|0,0,24,66,69|0,0,0,6,15|
|Volume|24,24,0,48,60|24,0,0,0,0|
|Rank-six divided square|48,48,36,8,42|48,18,0,0,0|
|Rank-eight divided square|69,69,60,42,20|69,18,0,0,0|
|Other|36,36,24,24,24|36,0,0,0,0|

For D a volume add 16 when there are two rank-four odd phases, as in [the previous table](balanced_one.md). The odd entries follow from that table, the two strengthened rank-six bounds above, and the [pair bounds](elliptic106.md) for two divided squares. In particular the nine-variable weights for a rank-eight divided square plus a rank-six or rank-four divided square are at least 56 or 80 respectively. The [rank-six plus volume bound](elliptic_one.md) on nine bits is 48. These comparisons use half as many six- or eight-dimensional sections as on ten bits. With D other, no odd correction can vanish.

An even zero polar gives the full charge for K unless T is nonzero affine, which already costs 112. In the zero D row the support on T=0 has indicator (1+T)K of sixth part R Γ(R). At rank six this gives at least eight ones by degree. At rank eight the bound is twice ten by the [eight-bit moment estimate](../spectral/zero.md).

For later use, at even half-rank one, T has minimum weight 128 or costs at least 56 beyond the table. In the former case three of four seven-flats indexed by its two polar coordinates are inactive. A nonzero restricted fourth part gives at least 3·8 ones and costs 18. Otherwise the cubic parts on these flats are affine in the two labels. If D is not divisible by the product of the two coordinates, at least one inactive flat has nonzero cubic part, costing at least 12. If D has no linear factor, the two linear coefficients of this affine family must be independent. Indeed otherwise some linear combination of the two label forms divides D. This gives at least two inactive flats with nonzero cubic part, costing at least 24. Divided squares of rank at least six have no linear factor since quotienting by a linear form retains a polar of rank at least four. This proves the even entries.

## Remaining room

The [checker](check_balanced_two.py) uses the earlier rank-triangle tests, with r sorted within ties of u. It verifies that neither of the two large divided-square types for D survives. These are all remaining budgets rounded down. All further contradictions below spend an integer number of additional units, unless an explicit bound is given.

|u|r|Zero|Volume|Other|
|---|---|---:|---:|---:|
|2233|0211|—|19|23|
|2233|0311|—|5|9|
|2233|0411|—|—|2|
|2233|1111|—|15|31|
|2233|1112,1211|—|—|3|
|2233|1201|—|19|23|
|2233|1301|—|5|9|
|2233|2200|3|23|15|
|2234|1121,1211|—|—|13|
|2234|1301|—|—|19|
|2234|2201,2210|—|—|5|
|2244|1211,1311,1411|—|—|24,10,3|
|2244|2200|8|12|36|
|2244|2201,2301|—|—|16,2|

At r=2200 we have U₁=R₂, U₂=R₁ and U₃=U₄=C=R₁+R₂. The last two even T vanish by the extra cost of nonzero affine T. At rank six of C the two large odd slopes on its radical must differ since coincidence loses 128 by the common Fourier support, even if we discard any rank-six loss bounds already charged. Hence if K₃,K₄ ignore the radical, the [plane relation](balanced1233.md) forces the difference polars of H₃,H₄ along some radical direction to sum to C.

## D zero

Only r=2200 survives. Both K₃,K₄ vanish since they are cubic or lower and cost 48 if nonzero. For u=2233 each large H has weight at most 92. Its difference on the eight-bit quotient along any radical direction has degree at most two and rank at most two by the weight formula. This contradicts the plane relation.

For u=2244 the two large Fourier supports must again be distinct. Otherwise the two correlations sum to at most 256 by the pairwise coefficient bound, so the available room before the odd costs is at most 128+256−33−168=183. But each large defect is at least 69 and each smaller one at least 24. Thus the slopes differ. The plane relation applies just as at rank six. Each large H has weight at most 102 from the table. Its two eight-variable sections have the same cubic and fourth parts. By the [eight-variable classification](../degree11/quartic8.md), both weigh at least 46, with the next weight 54. If one weighs 46, any distinct section differing by a quadratic or lower word weighs at least 66. Thus both H ignore the radical, impossible.

## D other

Every odd H has weight at least 32. If above 32, the [low-weight gap](../spectral/zero.md) gives at least 48, costing at least twelve extra units.

Pair a rank-eight phase with a rank-four one. Writing x,y for the two weights, the average weight of the sum over independent translations gives x+y−xy/256≥80. Thus x+y≥88. Indeed if both are at least 48 this holds directly, and if x=32 it gives y≥55, rounded to even by degree. Each such pair costs at least 18 extra. This excludes u=2244 except r=2200. In that case both rank-eight words must have weight 32, since any increase costs extra from the multiplier 10/9. Then D is a rank-eight divided square plus a volume. Each zero-polar K has weight at least 80, exceeding its table cost.

Pair a rank-six and a rank-four H, both of weight 32. Their tops are volumes. The volume of the rank-four phase polar and both correction volumes lie in the six-space of the rank-six polar. Otherwise project away an outside factor while preserving this six-space. This expresses a rank-six divided square as a sum of at most two volumes, impossible because its complementary two-form has rank six. In particular the rank-six H, being a five-flat indicator, ignores the polar radical and spends at least six in l by the row estimate. This excludes the last u=2234 row at r=1301. Indeed one pair involving the rank-eight phase costs at least 18 extra, leaving at most one unit for the other pair.

Now u=2233. At r=0411,1112,1211,0311,1301 the room is below twelve. All odd weights must therefore be 32 and both large phases cost an extra six, impossible.

For r=1111 the first three even planes have direct sum since U₄ has rank six. Since D is nonzero and not a volume, it has at most two independent linear factors. Indeed three independent factors would already make it a volume. At least two of these planes therefore incur the extra charge of twelve each, leaving at most seven. Again both large phases require an extra six.

At r=0211 or 1201 there are two distinct rank-two even planes. In the first case R₃+R₄=U₂ has rank four. In the second, if R₁=R₄ then U₁=U₄, impossible. Thus at least one plane costs twelve, with the same contradiction.

Finally r=2200 has room fifteen. At most one odd weight can exceed 32, so some rank-six and rank-four pair both have weight 32. This costs six extra, forcing all four weights down to 32, with both large losses at least six. Both large H ignore the common radical and D uses only the same six coordinates. Each of K₃,K₄ has weight at most 52 and must also ignore the radical since its derivative would have weight at least 64 on the quotient. This contradicts the plane relation.

## D a volume

Let V be its four-space. A rank-four odd polar with image different from V has nonzero H and costs at least 24. The table has already charged 16 on the two small phases together. Thus if both differ, the extra cost of 32 is impossible in all rows. At least one image equals V, and if the other differs this costs at least eight extra. If its intersection with V has dimension at most two, the corresponding sum of two volumes is not a volume by the [intersection bound](elliptic_one.md), costing at least 36, thus twenty extra.

For u=2244 the two small images are disjoint since r=2200 and C has rank eight. This already exceeds the twelve units available. Hence u=2233.

* At r=0211 or 0311, U₂=R₃+R₄ has rank four. The images of R₃,R₄ are disjoint from the image of U₁ since U₃=U₁+R₃ and U₄=U₁+R₄ have rank six. Thus the two small images meet in dimension at most two. The extra cost of twenty is impossible.
* At r=1111 the first three even planes have direct sum, so at least one is outside V and incurs twelve. The small images must both equal V. Their sum as forms R₁+R₂ has support V. Thus R₃+R₄=U₁+R₂ uses only V. Both R₃ and R₄ have images disjoint from V, since U₄ and U₃ have rank six. A nonzero form supported on V and added to R₃ would increase its rank by direct sum, so R₃=R₄. This makes U₁=R₂, impossible.
* At r=1201 or 1301, U₃=M and U₃=U₁+R₁ has rank six. Thus R₁ is disjoint from the image of U₁. If the small images differ, R₁ and R₄ must both lie in V, since eight plus twelve is too much. Then V must be the image of U₂. But R₄=U₁+U₂ would give the same image for U₁. Thus the small images coincide. Since R₁ is disjoint from V, the full eighteen extra units on its inactive flats are required. This leaves only 1201. Now R₂=R₁+R₄, with R₄ supported in V. On the second even slice (1+T₂)K₂ has sixth part R₂D=R₁D nonzero, as R₂ has rank four. Thus at least eight further ones cost six, impossible.
* At r=2200 the two small images meet in dimension at most two because their sum supports C. Twenty units are spent, leaving at most three. The images must meet in dimension exactly two. Indeed if the intersection is zero, disjoint supports give rank eight. For intersection one, the two-volume Gram bound on seven variables, or the low-weight alternatives below twice minimum, force weight at least 56. The latter follows since weight 48 would require a sum of two volumes with two factors, whereas the two-volume sum here has only one. This would cost 42 instead of 36, too much. Thus V lies in the common six-space supporting C. Both zero-polar K have weight below 64 and ignore its radical. Each large H has weight at most 68, forcing all radical differences to have rank at most two. The plane relation gives the final contradiction.

Together with the preceding reductions this proves the claim. Run `python3 check_balanced_two.py` in the degree10 folder with assertions enabled for the rank table and both signed-transform calculations.
