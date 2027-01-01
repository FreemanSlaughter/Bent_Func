# Weight 192 also costs at least 46 zeros at 548

For the [unique J at weight 548](model548.md), let V be any word of degree at most four on eleven bits of weight 192. Then

    W = wt(V on J=0) ≥ 46.

This extends the [seven-flat estimate](flat548.md) to the next weight. There is no restriction on H, the derivative of V in the radical direction.

By [Kasami–Tokura](../spectral/zero.md) the support of V lies in an affine nine-flat C and its restriction there is a quadratic q of rank four and weight 192. Write w for the weight of J on C. The quartic part of J is the divided square of a polar of rank ten, which restricts to rank at least six on C. On each of the eight cosets of a nondegenerate six-space in C the restriction of J+q has weight at least eight by the [six-bit moment bound](../spectral/degree9.md). Thus

    2W = 192 + wt((J+q) on C) − w ≥ 256−w.

This suffices for w≤164.

For larger w let h be the unnormalized transform of the indicator J restricted to C, choosing any affine origin in C. The sign of q has normalized spectrum supported on a linear four-space, with magnitudes 1/4 and constant coefficient 1/4. Therefore

    8W ≥ 3(512−w) − max Σ_{a in U, a≠0} |h(a)|,

where the maximum is over four-spaces U in the dual of C. Indeed expand twice the indicator of q as one minus its sign and sum on J=0.

The [checker](check_plane548.py) takes all 2,792,108 affine nine-flats. For each use the two least nonzero independent normals i,j in the annihilator, and prescribe their two character values a,b in {−1,1}. With F the unnormalized transform of the ambient indicator J, the required magnitudes are

    |h(t)| = |F(t)+aF(t+i)+bF(t+j)+abF(t+i+j)|/4.

Use one t per coset of the annihilator, including t=0 for w. The least binary integers representing the cosets form a linear space, since these representatives have zeros at the two leading pivot positions of an echelon basis of the annihilator.

Only 9,297 flats have w>164. In all but 364 cases even the sum of the largest fifteen nonconstant magnitudes gives the claim. In those 364 cases w≤200, the maximum nonconstant magnitude is at most 68, and precisely eleven nonzero frequencies have magnitude above 20. The checker verifies by binary elimination that any six of them have rank at least five. Thus a four-space contains at most five, giving

    8W ≥ 3·312 − 5·68 − 10·20 = 396 > 8·46.

Run the checker with Python and NumPy alongside check_flat548.py.
