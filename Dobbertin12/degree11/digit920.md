# The weight-100 correction forces an empty nine-flat in rank at least four

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Use [the paired directions](directions920.md) and write F for the transform of the indicator C. For **any** residue weight, if rank Ξ≥4 and c=100 then some nine-flat is disjoint from C. Consequently for even spectra of these ranks,

    D≥400    implies    c≥104.

In particular **the rank-four case at weight 912 is impossible**.

## A digit of F

Suppose there is no empty nine-flat. By the [38-point test](upper712.md#extending-the-empty-section-test-to-38-points), every hyperplane has at least 40 points, so |F|≤20 off zero. Set X=F/4. This is integral and

    X(0)=25,          Σ X²=12800,          X ≡ 1+L+2ψ mod 4,

where L is a binary linear form and ψ is quadratic or lower with ψ(0)=0. Indeed expand the character as a product of 1−2aᵢxᵢ and sum on the support of C. Each moment through order three is even by degree. Thus modulo sixteen only constant, linear and quadratic terms survive, with the quadratic coefficients divisible by eight. After dividing by four the linear terms give an affine parity, and replacing the integer sum giving L by its bit introduces only quadratic or lower terms in the next digit.

Call a nonzero normal exceptional if it is radical or belongs to E of the [paired directions proof](directions920.md#few-exceptional-normals). There are at most 157 exceptions, since for k=2 the bound is 127+30, and for k≥3 it is at most 31+62. At every other nonzero normal |X|≤3.

Put K=ker L, of size 1024 or 2048. If a is nonexceptional with |X(a)|=3, then a belongs to K and to the radical of the polar of ψ restricted to K, provided some b in K pairs to one with a. Indeed for every such b, [equality (1)](directions920.md#averaging-proves-c98) gives

    X(b) + (−1)^ψ(a) X(b+a) = ±2.

Here sign X(a) is the negative of (−1)^ψ(a). Both terms on the left are odd and so agree modulo four. Hence the polar vanishes on a and b. These b span K. In fact if no such b exists and K is proper, use the same equality on the entire complementary coset. Both terms are now even, so exactly one is 2 modulo four. Thus ψ(b)+ψ(a+b)=1 on the coset and again the polar vanishes on a and K.

If the restricted polar is nonzero, at most |K|/4 ordinary positions have magnitude three. Allowing the remaining magnitudes at most one on K and two elsewhere gives

    Σ X² ≤ 3|K|+4(2048−|K|)+24·157+624 < 12800.

Therefore ψ is linear on K. Translate the support of C to make ψ zero there, by extending this linear functional to all normals. We now have X≡1 modulo four on K and Σ_K X≥0 by inversion. On K off zero the only possible values are −3, 1 and 5. Hence

    X² = 3−2X+32[X=5].

Outside K the square is at most four plus twelve for an exception. The origin adds 672 to the affine bound on K. Let n count the exceptions in K with X=5 and m the exceptions outside K. Thus

    12800 ≤ 3|K|+4(2048−|K|)+672+32n+12m.

Since n+m≤157 this requires |K|=1024, k=2 and n≥154. At least 124 of those fives are on nonzero radical normals. But the sum of X on the 128 radical normals is at most 128·16/4=512 by inversion, since their perpendicular has only sixteen points. It is at least 25+124·5−3·5=630. This contradiction proves the empty-flat assertion.

## The spectral cost

For an even spectrum with k≥2 we have p≥768. Use x=hat r/32. At D≥400, the [ordinary comparison](../spectral/cubic.md) gives

    3c+4z₁=e≤1920−7D/2−p/4≤328.

If c=100 then z₁≤7. But the empty nine-flat just proved to exist costs at least 48 in this comparison, by [the four-position calculation](upper712.md#cost-of-an-empty-nine-flat). Indeed that calculation uses X'=x/2 and sums the nonnegative slack X'²−2X'v+|v|−[x odd]/4. Its sum for general p is 1920−7D/2−p/4−e≤28. This is impossible. Now c≥100 and the [congruence](differences712.md) give the claim. At w=912, k=2 would require D≥408 and thus e≤300, less than 3·104.
