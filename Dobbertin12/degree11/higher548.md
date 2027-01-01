# The remaining weights below 256 at 548

For the [unique J](model548.md), any word V of degree at most four and weight 224 or 240 satisfies **W≥46**, where W counts ones of V at zeros of J. This again holds independently of its derivative along z. Together with the [weight-192 result](plane548.md) and [Kasami–Tokura](../spectral/zero.md) this proves the estimate for 128<wt V<256.

## A quadratic on a nine-flat

Suppose V is supported on a nine-flat C with quadratic restriction q of weight 224 or 240. As in the [previous argument](plane548.md), w=wt(J on C)≤200, and the complement of J inside V has size at least (wt V+64−w)/2. This suffices except when wt V=224 and w>196. The [checker](check_plane548.py) finds only w=200 above 196, all in its heavy-mask test.

Here q has rank six. Its sign has 64 normalized coefficients of magnitude 1/8, including the constant coefficient 1/8. If h is the unnormalized transform of J restricted to C, the analogous estimate is

    16W ≥ 7(512−w) − Σ (63 largest nonconstant magnitudes of h).

At w=200 the checker verifies that these 63 magnitudes sum to at most 1428. Thus 16W≥7·312−1428=756>16·46.

## Two products

The other Kasami–Tokura forms are a product of 4−j independent affine coordinates times the sum of two disjoint j-fold products in further independent coordinates, with j=3 or 4.

For j=3 the weight is 224. Its support lies in an affine hyperplane C where V is at most cubic. The weight of J on C is at most (548+84)/2=316 by its indicator spectrum. Indeed the largest nonconstant magnitude is 84 by direct transform in the checker. The polar of rank ten underlying J restricts with rank at least eight. Hence J+V on C has weight at least 4·46=184 by the [eight-bit bound](quartic8.md) on each coset of a nondegenerate eight-space. This gives 2W≥224+184−316=92.

For j=4 the support is the symmetric difference of two affine seven-flats meeting in a three-flat. Each transverse seven-flat costs at least 46 zeros by the [seven-flat estimate](flat548.md). A nontransverse seven-flat projects to a six-flat U on the core. Its cost is

    64 + Σ_{U}(1−L)(−1)^B.

In the same e,y coordinates, the only possible negative terms are at y=0 or at e=111111. If y is constant, the cost is 30 for y=0 and at least 63 otherwise. If the projection to y has dimension d≥1, there are at most min(20,2^(6−d)) negative terms over y=0, since the e fiber is contained in a hyperplane meeting L=0 in at most 20 points by the nonsingular quadratic spectrum. Over other y there are at most 2^d−1 negative terms. For d=1,2,3,4 the cost is therefore at least 43. At most one of the two distinct flats can be the flat y=0, so W≥30+43−2·8=57.
