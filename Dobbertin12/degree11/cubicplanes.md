# The six-dimensional paired part at even residue weight 256

Use [the cubic phase notation](../spectral/smallT.md). Assume wt T=256 and write the variables as z of length three and w of length eight, translating so T is the indicator of z=0. The distinguished Walsh zero moves to an inactive point. We exclude the case (k,l)=(3,2). The comparison on a plane of rank eight below applies also to (2,3).

Put B=H₀ and C=H₁. For this weight B has degree at most four, as Y₀ modulo eight does and T involves only three coordinates. On any affine z-plane, q is quadratic and C has degree at most four. Write b for the weight of B off z=0 and c for the whole weight of C. The earlier bound gives c≥112 in the present case. The two types in [the earlier argument](../spectral/smallT.md) have odd sign transform taking magnitudes 0,64, so d₀+d₁≤480. More precisely with j active positions at which |Y₀|=2,

    113 + 3(b+c)/4 + j/2 ≤ 480.                                      (1)

Here the 113 includes the transported zero. The weight c is a multiple of four by summing the two ten-bit quartic weights on parallel planes, and b is even by summing seven eight-bit quartic weights. Hence b+c≤488.

## The plane comparison

Take a z-plane missing zero, and either parallel plane for C. Identify their ten-bit coordinates by translation. Write A for B on the first plane and D for C on the second. For **every** ten-bit translation t, A+D(·+t) has fourth part the divided square of the polar of q on the D plane. This is the common fourth-order coefficient argument of [the earlier proof](../spectral/smallT.md). Let a,d be the weights of A,D. They are multiples of four, and each is zero, 64 or at least 96 by the Reed–Muller gap. The mean weight of these sums is a+d−ad/512.

* If the polar has rank ten and a or d vanishes, the other belongs to {232,260,264} or is at least 268 by [the ten-bit calculation](quartic10.md). Otherwise **a+d≥300** apart from the unordered pairs (64,212),(64,224),(64,228),(64,232).
* If the polar has rank eight and a or d vanishes, the other is 184, 216 or at least 224 by [the four-section argument](r10b45.md). Otherwise **a+d≥224**.

For rank ten assume a+d≤296. When a sum has weight 232, the [minimum splitting proof](split10.md) applies. Its three cases use only the total weight bound through the bound 32 on the number of errors off the minimum support. The [checker](check_cubicplanes.py) replaces the last individual weight test to record all possible pairs. There are exactly the positive pairs displayed except (64,224), along with (0,232). When every sum has weight at least 260, the mean must be at least 260. If a,d≥96, the mean is at most 296−96·200/512<260. If the smaller is 64 and the other at most 220, the mean is at most 284−64·220/512<260. Thus only 224,228,232 need be allowed when the smaller is 64 and no sum attains the minimum.

For rank eight suppose a+d≤220 and both are positive. At a,d≥96 the mean is at most 220−96·124/512<200. Since every sum is 184 or at least 216, more than half the translations give weight 184. In this event the sum is invariant along the two-dimensional radical. For each radical direction, matching two derivatives by translation occurs on a coset of the derivative's period group. More than half forces both derivatives constant and they cannot be one by the weight bound. If one weight is 64, the mean is at most 220−64·156/512=200.5. The fraction giving 184 is at least (216−200.5)/32. A word of weight 64 is a six-flat indicator. Its derivative is zero or has support an affine seven-flat, and a nonzero derivative can match the other derivative for at most 1/8 of translations. Again both words must ignore the radical.

We therefore have two words on eight bits whose weights sum to at most 55. Choose a translation realizing the minimum and identify this minimum with the [symmetric eight-bit word](sym1024.md) of weight 46. Off its support the two words are simultaneously one on at most four points. The checker computes the restriction of the eight-bit quartic space to the 210 outside positions by binary elimination. Its kernel consists just of zero and the minimum. Every syndrome of weight at most two is distinct, so there is no nonempty restriction of weight at most four. This forces one of the two words to vanish.

## Four large and three small directions

Take w=(x,u), with x six bits and u two bits, and P the quadratic of three paired products on x. We can write, up to affine terms,

    q=P(x)+z₁u₁+z₂u₂+T(z).

Any quadratic terms left in z can be absorbed by adding linear functions of z to u. The word C equals T(z)P(x) plus a quartic or lower word. Indeed in the lift of r modulo eight only products of two terms can contribute degrees above four, and only P has quadratic terms disjoint from the cubic term of T.

For each of the seven z-plane directions, take the B plane missing zero, of weight a, and compare with **both** parallel C planes, of weights d and c−d. If the direction misses the vector h=(0,0,1), q restricts to rank ten since the projection onto the first two coordinates is an isomorphism. This gives four directions. The three directions containing h give rank eight since one coefficient of u couples to the nontrivial first-two-bit direction and the remaining form on z has only one further direction. Both parallel C planes always have the same rank.

The C planes cannot both have weight 64. After translation identifying them, their binary sum has fourth part the product of the two plane coordinates with P, by the formula for C. Each minimum word would have decomposable fourth part. Contracting the two plane directions in the sum of two such forms gives a two-form of rank at most four, whereas P has rank six.

The sum of the seven B weights is 4b. Write bₕ for the weight at z=h. The sum for the four large directions is 2(b+bₕ) since h is counted four times and every other nonzero vector twice. For each c=112,116,…,488 the checker enumerates the possible triples (a,d,c−d) using the two plane comparisons, 0≤a≤488−c and the weight-64 restriction. If α,β are the respective minima of a for large and small directions, then the slack 4(488−c)−4α−3β must be nonnegative. The following are the only rows.

| c | Maximum b | α | β | Slack |
|---:|---:|---:|---:|---:|
|112|376|232|184|24|
|116|372|232|184|8|
|368|120|116|0|16|
|424|64|64|0|0|
|464|24|0|0|96|

## The first two rows

Here bₕ≥2α−b≥88. In each large direction even allowing the entire slack forces a=232 with one C plane empty. Therefore B restricted to this plane is the [ten-bit symmetric minimum](quartic10.md). Its h section lies on an eight-flat with rank-six restriction of the polar, so the two normal covectors pair to zero under the inverse polar. At most two of the three nonzero characters can have indicator transform of absolute value 48. Indeed the three large characters would form a triangle and two incident edges pair to one as in [the boundary calculation](boundary532.md). Equivalently the edge characters have the ordinary dot product on even subsets modulo complements, since the matrix on ten free coordinates has off-diagonal entries one and diagonal zero. Every other nonconstant magnitude is at most eight. Thus bₕ≤(232+2·48+8)/4=84, impossible.

## The last three rows

In each row the slack forces the B weights of the three small directions to be zero. Consequently B is supported on z=0,h. Factoring out the indicator of z₁=z₂=0 gives a quadratic or lower word in z₃,w. Its two w restrictions differ by an affine word and have common polar.

At c=368 the checker gives both C plane weights 184 in all three small directions. In particular C ignores the radical of q on each such plane by the minimum case of [the four-section argument](r10b45.md). For a direction indexed by a nonzero two-vector t write the plane through zero as (z₁,z₂)=a t, z₃=s. The radical includes all u directions perpendicular to t. Varying t shows that both C at z=0 and C at z=h ignore u. On the plane through zero the restriction of T contributes as to the quadratic part, so the direction incrementing s and adding any u vector pairing to one with t is also radical. Thus these first two C sections coincide. On the parallel plane missing zero, T vanishes, so s alone is radical. Hence the other six C sections coincide in pairs as well. Their binary sum over z would vanish, contrary to its quadratic part P.

At c=424 the common polar has rank at most two since the h section weighs at most 64. At c=464 this section has weight at most 24 so it vanishes. On the active section let g be the sign of B. The normalized Fourier absolute sum of g is at most two and one respectively. The unnormalized w transform of Y₀ on z=0 has magnitudes at most 512, by averaging the eight eleven-bit transforms. Since Y₀ is −6g except for j positions where it is 2g, we obtain

    1536−8j ≤ 512 times the normalized Fourier absolute sum of g.

At c=424 the zero slack forces b=64, so j≥64 contradicts (1). At c=464, j≥128 also contradicts (1) even with b=0. This completes the exclusion.

Run the [verifier](check_cubicplanes.py) with check_split10.py beside it and assertions enabled.
