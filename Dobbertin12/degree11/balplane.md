# The last plane with both free pair coefficients zero

At weight 1024 assume variation dimension two and both coefficients of uv zero. We exclude this branch. By the [rank-six argument](balzero6.md) and the [global comparison](balzero9.md), the residual rank is four and the three global free polars include one of rank two and one of larger rank. We combine the global comparison with a local split in J and a further X difference. The tightest case uses the absolute transform of a signed 128-set.

## The global test

Use the nine variables x,z and the notation of the [global comparison](balzero9.md). In particular

    F=A+Pu+Rv,    J=B+P'u+R'v,    S=P+R,    S'=P'+R'.

Corresponding labels differ by affine words. The independent coefficients coupled to z allow us to take P of rank two. Denote the global half-ranks of R,S by H,L and those of R+T,S+T by K,G, respectively. All projections have positive half-ranks before and after adding T, with sum at least five. In particular P+T has half-rank four. Sort profiles with H≤L. For the comparison below use the same 6256 ceiling and units of 1/56 as in the [scalar case](scalar1024.md).

The [check](check_balplane.cpp) uses the same row generator, compatibility, four weights Wᵢ and feasibility tests as before. We spell out the costs. Let m(i)=256−256/2ⁱ. Let p be the number of active toggles PR+U, d the number of inactive W₀ ones at zero label, and M the sum of m on the four half-ranks of Wᵢ. Charge

    56j + 14·(# inactive nonzero labels) + H'(size of active zero group)
        + 12·[p+d+max(0,M/4−2j)].

Here H' is the earlier chord bound. We first use j≥[128+m(H)+m(L)]/8, then strengthen the floor since the total price increases with j. This leaves 952 initial comparisons. If W₃=0 or W₂=0 as words then U=0 or P. In the latter case substitute u←u+v so the new second label is S. This replaces U by U+P because the u difference of X is 4P modulo eight. In both cases the new U is zero and all toggles are on the active 11 group where no frequency estimate has been used. Thus take 14 per toggle by 324−X²≥224π. The new tests retain the original indexing until this change is explicitly invoked.

## Splitting J

The three primed weights sum to eight times a lower bound on j. If no rank-two primed projection has weight 128, replace 128 by 256 for each such projection. The check excludes this. Thus take P' of minimum weight, interchanging the two rank-two labels if needed. Such interchange when H=1 leaves the same global rank types and the same local rank r=1 below.

After translating z by an affine function of x, write P'=az. Indeed a minimum rank-two word is the indicator of a codimension-two flat, and one defining form can be chosen independent of z. Let y be the seven coordinates complementary to a among x. Up to affine terms write

    T=Q(y)+a c(y)+z,      R'=D(y)+a f(y)+z b(y)+εaz.

Here c,f,b are linear and b is nonzero. The polar of Q has rank six, c is outside its image and b belongs to its image by residual rank four on a=b=0. Our notation for quadratic parts also denotes polars. Let r,s be the half-ranks of D,D+Q and t,w those of R',R'+T after fixing z. Then r+s≥3 and t+w≥4.

For H,L set e equal to the dimension of the span of f,b modulo the polar image of D. Eliminating the nonsingular part of D gives the following possibilities. They apply also to K,G using D+Q and f+c.

| e | H,L in either order | t |
|---|---|---|
|0|r,r+1|r|
|1|r+1,r+1|r or r+1|
|2|r+2,r+2|r+1|

Two further rules simplify the test when H=L=4 and one of K,G equals one.

* If K=G=1 then s=0 and f+c is zero or b. Substituting z←z+a+1 if necessary keeps P'=az and gives f=c. Hence w=0, t=4.
* Otherwise s=1 and b belongs to the image of D+Q. Only when r=3 do we further require t=4. Indeed write D+Q=bℓ. When ℓ belongs to the image of Q the image of D equals that of Q by equal ranks. Otherwise restricting the polar of D to a radical vector of Q produces b. Thus b belongs to the image of D and t=3 would put f there as well, impossible.

When P is minimum and the weights of R,S differ by 128 they differ everywhere on P=1 in a single direction, so R must be constant there. This forces r=0 because the direction of that flat is the common kernel of a,z.

At z=0 use half the eight-bit scalar j floor for type tw. This is half of 46,56,58,60,66 at t=0 through 4, increased before halving to 60,62,62,70 at types 14, 23 or 24, 32 through 34, 40 respectively. See [the scalar proof](scalar1024.md), [its rank-four supplement](mid1024.md) and [the scalar floors](const960.md). At z=a=1 the nonzero P' costs 32. On z=1,a=0 write λ for R' and B₁ for the constant on this section. Add

    wt(λ)/4 + wt(B₁ on λ=0)/2.

The fourth part of B₁ is Γ(Q). Use the following lower bounds on this last price.

* At r=1 use 11. A weight above 32 already suffices. For a minimum λ each of the three avoiding hyperplanes gives at least four B₁ errors since the polar of Q there has rank at least four. Each point outside the support is counted twice, giving at least six errors. If s=w=3 and t=1 use 13. In fact f is in the image of D, and f+c in the image of D+Q. Thus the factor plane of D cannot be contained in the image of Q. Two of the avoiding hyperplanes retain rank six, giving eight errors each by [the six-bit bound](ktwo.md), hence at least ten errors after counting the third hyperplane.
* At r=2 use 12 by the weight of λ. At r=3 use 14. Increase to 15 at s=0 because the sixth coefficient of (1+λ)B₁ on both sections complementary to the radical is one.
* At r=0 the table and L≥2 give H=L=2, t=1. A nonzero affine λ costs at least 16. If λ=0, B₁ gives at least sixteen errors by two rank-six sections, costing eight. In this last case the z=0 word R' has weight 128, since b and f are independent and the linear part on y at a=z=0 is b. This gives 32 at z=0 plus at least two more from B on a=z=0, R'=0, a six-flat of residual rank four. Thus we may use ten for the section when also using 32 at z=0 in this case.

Whenever H=L=t+1, either the z=0 contribution is at least 32 or the last section costs at least 16. Indeed b then lies outside the span of f and the image of D by the table. A primed projection of weight below 128 at z=0 has linear part in its polar image, so adding b on z=1,a=0 gives balanced λ.

Combining these bounds leaves the following comparisons, counting residual rank choices. The margin is what remains below 6256. In all rows P is minimum, d=0, M/4≤2j at the stated floor, and W₃ or W₂ vanishes. The check verifies these properties and the weights used below.

| HLKG | Count | Largest margin |
|---|---:|---:|
|2332|1|120|
|3322|9|96|
|3323|2|2|
|3421|10|432|
|4412|45|320|

## One further derivative

Apply the change giving U=0. In the remainder R denotes the resulting second label. Write the v difference of X modulo sixteen as 4R+8V. It is independent of u modulo sixteen. By integer lifting V has fourth part Γ(R). Each one of (1+R)V charges at least twelve beyond the comparison.

* On active R=0 the v difference of π is one, hence at least two parity errors. There is no active toggle here.
* On inactive R=0 a choice of u gives F=0 unless P=0 and A=1. Thus a v difference gives a parity error in X/8. For P=0 the price is at least 24 since both u settings work or an inactive constant error costs 28.

The sixth part of (1+R)V is the divided cube of R. In 4412 the new R has rank eight. Two eight-dimensional sections each give weight at least ten by [the Gram argument](allranks.md), giving 240. A margin reaching 240 requires r=2 and is at most 320. In this case both factors of P lie in the polar image of R, since restricting R to their common kernel drops rank by four. They are isotropic for the inverse pairing on that image, as adding P preserves rank eight. On each eight-dimensional section the error support has xor zero and its second moment is the nonsingular inverse pairing. Consequently every level of the two factors has even count, by summing the corresponding quadratic indicator. At least four points must lie outside P=1 on each section. Otherwise at most one other level would occur, contradicting full affine span as in [the exterior-label proof](npos1024.md). Thus at least eight extra charges of twelve are available, raising the lower bound to 336. At 3322 and 3323 the rank is six and the weight at least eight, by degree. Equality in price at 96 requires a minimum word, a three-flat all of whose points have P=1. Its direction must be the radical of R by the sixth part, the volume on the six covectors carrying R. Thus the two factors of P belong to that six-space, forcing r=1 by the table (two independent partners on the residual space, or an independent pair split off). More explicitly, restricting a rank-six form to the common kernel of two factors in its image leaves rank two or four. Rank four means the factors are symplectically paired, so adding P drops the global rank, contrary to H=L. The check gives r=2 whenever the margin is 96.

In 3421 the new R is the original projection, with polar image disjoint from that of P by rank additivity. Use paired coordinates y on its six-dimensional image and three remaining coordinates carrying P. Every y section has odd weight of (1+R)V by the sixth coefficient. When R is balanced, the margin is at most 208. A weight above eight must be at least twelve by [Kasami–Tokura](../spectral/zero.md). This costs at least 12·12+6·12=216 since six sections have P=0. A weight of eight would require R=0 on a whole radical coset, impossible for balanced R.

## Active group signs

In the remaining comparisons use the active group P=0,R=1 of size n. Test its v frequency with sign (−1)^(1+V). Its difference from the actual sign forces two π errors because the v derivative there is 1+V+A. With b discrepancies and C₀ half the absolute unnormalized nine-bit transform sum of the signed indicator, we may add

    24b + (18n−C₀−36b)₊ ≥ (2/3)(18n−C₀).

Indeed each normalized coefficient of X has magnitude at most 1/2. These indices are disjoint from the zero group, the active toggles, and the R=0 charges.

For 2332 we have n=92, wt R=192, and D'=T+P+R has rank four and minimum weight. Here (1+R)V has degree at most five, since R has rank four. A nonzero word costs at least 16·12, so V vanishes on R=0. On the six ones of the four-bit block of R the sign has odd negative count by its top volume and varies between blocks only by affine modulation. Indeed two sections differ by a quadratic or lower supported on the six points, hence by zero or R. The coefficient of R varying over the other five bits is affine by the fixed fourth part.

Thus the normalized Fourier absolute sum of the group indicator signed by V is at most (3/2)(3/2)(5/2). The factors are the oddly signed six-set, the complement of P and the complement of D'. The group is their intersection. This uses the [convolution bound](blocks1088.md), also valid with overlapping coordinates. Hence C₀≤1440, adding at least 144 and exceeding 120.

The last 3421 row has n=128, wt R=224, and D'=T+P+R is a minimum rank-two word. Write R as the sum Q₆ of three pairs. Again use coordinates y on the six-bit block, and let t be the other three coordinates, with P=t₁t₂.

We claim the eight sections of V on Q₆=0 are identical singletons. Every section has odd weight. Differences in any fixed t direction have degree at most two on y, with a common polar for the four parallel pairs. If this polar is neither zero nor that of Q₆, the differences on the 36 zeros have weight at least six by [the six-bit calculation](ktwo.md). At least two pairs lie wholly in P=0, costing 144 each. The others cost at least 84 each, since each such pair crossing the two P levels has at least one point costing 24. If one pair lies wholly in P=1 the other three lie wholly in P=0 and their cost is even higher. Either total exceeds 432.

Thus all differences on Q₆=0 are affine restrictions. A nonzero difference weighs at least sixteen. In a fixed direction these differences vary affinely with t, since a second t difference has degree at most one by the fourth part of V. Thus at least two pairs differ if any do, giving total weight at least 36 including the four remaining odd sections. The extra twelve on at least six points of P=0 makes this impossible. Therefore the sections agree. Three or more points per section would cost at least 3(6·24+2·12)=504. This proves the claim.

By binary elimination the kernel of restriction of six-bit cubics and lower to Q₆=0 consists precisely of Q₆ times affine words, as in the [singleton calculation](check_sixsign8.py). The differences between sections are zero or Q₆, and the coefficient of the latter is affine in t by degree. Consequently the sign of V on R=1 is determined up to a global affine modulation by the singleton location.

The polar plane of D' is disjoint from that of P since P+D'=T+R has rank four. It is not contained in the eight covectors of P and R together, since then the rank-eight T would have their joint radical, whereas a radical direction of T has nonconstant difference on P. Thus use the remaining t₃ coordinate for one affine factor of D', obtaining

    D'=t₃(L(y)+a t₁+b t₂+c),    L nonzero linear.

For the group P=0,R=1,D'=0 the [check](check_balplane.cpp) runs through all 63 choices of L, all eight choices of the three bits and the 36 singleton locations, retaining balanced T and size 128. Across 6804 tests the largest C₀ is 1652. The additional price is at least (2/3)(18·128−1652)=1304/3, strictly above 432. This excludes the final row.

Build and run with assertions enabled.

    g++ -O3 -std=c++17 check_balplane.cpp -o balplane
    ./balplane
