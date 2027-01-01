# Affine families of section polars at u=448

Use the [switched model](switch544.md) with v nonzero, u=448 and no pure y cubic in H. This proof treats both biased weights. The remaining cases after the [constant nonzero restriction](constant448.md) and the [higher constant minima](switch5.md) are all impossible.

Write s=v·y, b for five complementary coordinates, M=s+m(e), m=L+β for an affine β, q=Q+M, and F′=F₀+LQ. Then

    F′+A+δ,   D+H+δ,   K+A+H    have degree at most two,
    K=F′+M+D,    D′=D restricted to s=m.

Let Gₑ denote the y polar of K+A on label e, and Tₑ the b polar of D′. Both vary affinely in e. Their linear parts are respectively the linear part of the y polar of H and its restriction to ker v. In particular the b polar of F′+A is constant, equal to the restriction of Gₑ plus Tₑ. Let g be the dimension of the image of the linear part of G.

## Section bounds

Write kₑ for the weight of F′ on s=m,Q=0, pₑ for that of K on s≠m,Q=0, dₑ for the weight of D′ and iₑ for its overlap with the points counted in kₑ. Use W=wt(V on J=0) and the [two bounds](pure448.md) with the [transform minimum](pure512.md).

    Eₑ=6(dₑ−iₑ)+7(kₑ+pₑ),     E=Σ Eₑ,
    32(E+6W)+Δ ≤ 26496 or 31360,    E+6 wt V ≤ 1512 or 1704,
    Δ≥1536,                        E+6W ≤ 780 or 932.

The alternatives correspond to n=496 and n=528. Since kₑ≥1−m and pₑ≥m by parity on s=0, Eₑ≥6dₑ+1. If D′ vanishes on a label, Eₑ≥7μ(Gₑ), where μ(P) minimizes the weight on Q=0 of A plus a quadratic of polar P. For Tₑ=0 this latter bound holds even if D′ is nonzero, since then Eₑ≥97 and μ≤13. Only zero and the polar of Q have μ=1, with all others at least five.

For a nonzero y polar P write o(P) for the least weight outside A of a quadratic with that polar. Then o(P)≥11. The [integer checker](check_family448.py) computes both minima by Walsh transforms for all 32768 polars. W covers every H one outside A on the ten labels L=0. A nonconstant affine family of H polars is nonzero on at least four of these ten labels, or at least six when g≥2, by the sizes of its zero fiber and the hyperplane sections of L. Thus W≥44 or 66 respectively.

When g=1 write the variation as θP for a nonconstant affine bit θ. If the H polar attains zero then W≥4o(P). Otherwise W≥110, a case discarded separately below or stronger than the needed estimate.

## Coordinates and signs

Use the [translation normalization](switch5.md) m=L+ε and the three masks 1,3,7 for v. Permutations of the seven coordinate forms of (y,parity y) preserve A and Q. After this reduction b consists of the last five bits of y. The affine permutations preserving L act as all permutations of its six points, since these form an affine circuit spanning the four label bits. A nonconstant affine bit is determined by its values on the circuit, with two or four ones there. We may take θ=e₁ or 1+e₁ in the X tests. All W bounds are imposed before using these permutations.

Replacing X by −X adds q to F₀, M to D, and Q to K. This preserves D′, both budgets and the sign tests up to characters. Thus a G value of minimum one can be normalized to zero. For the remaining branches we will have G=0 somewhere with T=0 there, so F′+A has zero b polar. Write

    F′ = A + η(e)·b + c(e) + M(φ(e)+λ·b).

Here φ is affine, λ constant, η affine plus mλ, and c has odd weight. This follows by expanding F′+A+δ as a quadratic in e,s,b and substituting s=m. On any G=T=0 label the minimum Eₑ is seven. Any nonzero pair (η,c) there raises this by at least 94 by the section checker.

For fixed signs, the even test uses U supported on M=0,Q=1 with exponent A+η·b+c+L. The odd test uses O supported on M=1,Q=0 with exponent A+η·b+c, after dropping a character. For the latter test replace each 7pₑ in E by 6pₑ and add the raw penalty computed with coefficient 36. This allows for the subtraction of at most 32p in the [odd test](switch532.md). For either channel the checker may use a mask a in [0,1] on the indicated set. With hats denoting unnormalized ten-bit transforms, the two additive penalties in original units are

    4 (16 |supp U| − 36 Σ(1−a) − Σ (|hat(aU)|−16)₊),
    4 (36 Σa − Σ |hat(aO)|).

The point sums are over the relevant support. The masks are independent. The even inequality follows by relaxing 36−8D to 36 in the subtracted term of the [weighted bound](dswitch.md). The [integer mask routine](channel532.hpp) only needs feasible lower bounds. Its first even mask is the full support, giving Δ.

## Nonconstant T

At least eight labels have T nonzero, with dₑ≥8 each. If at least twelve do and g≥2, then E+6W≥12·49+4·7+396=1012. If g=1, a nonconstant T is nonzero on eight or sixteen labels, and sixteen would require E+6W≥16·49+264=1048. Thus T vanishes on a hyperplane and is a single nonzero value on its complement.

If g≥2, on the eight labels where T vanishes at least four G values have minimum at least five. Indeed the restriction of G is fixed there, so the two polars of minimum one cannot both occur, and no value occurs more than four times. Hence

    E+6W ≥ 8·49 + 7(4·5+4) + 6·66 = 956.

For g=1 let θ distinguish the two sides, T zero on θ=0. On this side μ must equal one, since 8·49+8·35+264=936. Consequently G=θP after normalization, with P nonzero on ker v. The H polar must attain zero since 8·49+8·7+660>932.

For each of the 32736 P with nonzero restriction, minimize Eₑ on θ=1 over affine corrections of K=A+P plus an affine word, and over the 64 choices of (η,c). Here a polar in a formula for a function denotes any quadratic representative. On s=m the word D′ is K+F′. The two s sections of the affine correction of K have the same slope and independent constants. Use eight times seven for θ=0 and add 24o(P). At overlap |{m=θ=1}| equal to two, four or six this gives at least **804**, excluding n=496. Only rank-two P remain at 528, and the spare allowance is at most 128.

At most one label on θ=0 can therefore deviate from (η,c)=(0,0). The restriction of η is quadratic or lower on three bits, so it vanishes there. Since m is nonaffine on every hyperplane, λ=0 and η is constant on θ=1. For each of these 32 slopes minimize the costs on all sixteen labels with odd sum of c, changing the cheapest constant when necessary. For a nonzero slope the result including 24o(P) is at least 1044. For zero slope the checker also takes the minimum Δ over all 32768 odd sign patterns.

| v | Minimum with zero slope | Minimum Δ | Lower bound in original units |
|---:|---:|---:|---:|
|1|916|4352|33664|
|3|916|4352|33664|
|7|892|3328|31872|

All exceed 31360. This completes the nonconstant restricted case.

## Zero T and varying G

Here G varies by forms s times b-linear forms. The b slope of D′ is a quadratic or lower vector on e plus m times an affine vector with linear image dimension g. The latter assertion follows by expanding the s times b terms of D, whose y polar differs from G by a constant. Multiplication by the quadratic part of L sends linear forms injectively to cubic parts, by expansion. Hence at least g independent cubic parts occur in the slope components. Each component has even weight. Consequently at least two labels have nonzero slope, and at least three when g≥2, since an even word supported on a fixed pair spans only one dimension.

At g≥2 at most four labels have μ=1 since the restriction of G is fixed. Thus

    E+6W ≥ 3·97 + 9·35 + 4·7 + 6·66 > 932.

At g=1 if neither value has μ=1, then 2·97+14·35+264>932. Normalize G to θ times s times a nonzero linear form on b with mask P. Charge 24o(sP) in E+6W, valid even when the H polar never vanishes since o(sP)≤16. On θ=0 at most three labels can deviate from (η,c)=(0,0), as 8(7+35)+264+4·94>932. Thus the vector η restricted to this side is either zero or supported on two points with identical nonzero values. Indeed the components have even weight, and their possible quadratic parts span at most one dimension. Two distinct weight-two components would give a nonzero affine component or affine sum of weight below four on three bits.

The [slope checker](check_slopes448.cpp) enumerates all 31 masks P, both θ, and every allowed restriction of η, extending it to the other side up to an arbitrary constant vector. This suffices since m is nonaffine on the first side. On each label choose a b-affine correction to A for K on s=m. Its slope on the opposite section changes by θP and its other constant is free. Minimize the local cost with coefficient six on pₑ separately for zero and nonzero D′ slope. For each odd c, a three-state recursion keeps the least sums with zero, one or at least two such nonzero slopes. Discard the first two states at the end. Partial sums can be pruned by the independent minima at remaining labels and the bound Δ≥1536.

For each pair (v,n) there are 248000 slope trials before cost pruning. The full even mask leaves just 24 sign records for each of v=1,3 at n=528 and none elsewhere. The full odd mask eliminates all 48.

## Zero T and constant G

The [higher minima](switch5.md) leave G=0 after normalization. First suppose η vanishes. Minimize each section cost with coefficient six on pₑ over all affine corrections to A for K. The [checker](check_slopes448.cpp) excludes every odd c of weight at least seven by the two mask bounds. At weights one, three and five the [sparse lift](sparse448.md) applies, since η=0 forces λ=0.

Otherwise η has support at most eight, since 112+9·94>932. Each nonzero component is affine plus a multiple of L, so has weight at least six. Two independent components would have union of size at least nine by summing their weights and that of their sum. Therefore η=ξl for a fixed nonzero vector l and ξ of weight six or eight. In particular E≥112+6·94=676. It follows that W≤42 and wt V≤171. Thus V is zero or the indicator of an affine 7-flat by the quartic weight gap.

A nonzero H polar would be constant, giving W≥110. If H is nonzero with affine y sections, the [projection argument](switch5.md) gives W≥44. If H=0 and V is nonzero, its projection to the core is a 6-flat, with both z values taken. A y fiber has dimension at least two. At dimension two all sixteen labels occur, each outside label contributes at least two since A contains no plane, and each circuit label contributes four, giving W≥44. At dimension three or larger at most half of each fiber belongs to A by the circuit property. Thus W≥64. This proves V=0.

Now K+A is quadratic or lower, so its b slope is affine in e. If nonzero, at least eight labels have nonzero slope. For each (ξ,l,c) minimize the same section costs with a running count of nonzero K slopes, allowing independent corrections but retaining this lower limit of eight. If identically zero use

    K=A+κ(e)s+τ(e),

trying all 32 affine κ and all 2048 quadratic or lower τ. These τ have exactly the even supports with zero vector sum, by duality with affine words. The [orbit generator](orbits448.py) covers all 47 possible scalar words including zero and takes representatives of the odd c under the stabilizer of each scalar word in the 720 circuit permutations. Apply the full even mask, followed by the two weighted bounds. The counts below refer to nonzero η and n=528. For n=496 the full even mask leaves none.

| v | Local cost | Even mask | Slope and constant restrictions on K | Two weighted bounds |
|---:|---:|---:|---:|---:|
|1|2744|723|328|37|
|3|2744|723|328|37|
|7|2014|834|346|43|

All 117 remaining records have wt ξ=6 and supp c contained in supp ξ. In particular ξ is a translate of L and λ=l. This property is preserved on undoing the label permutations. The [six-label sparse lift](slope448.md) proves that these signs would need at least 96 positions of magnitude at least six, whereas only 88 are available. This closes the last branch.

To reproduce both checks run the [verification script](verify_endpoint.sh), which generates the orbit header in a temporary directory.
