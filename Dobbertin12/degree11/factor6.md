# The common cubic cannot be a factor times a rank-six quadratic

In the notation of [factor8.md](factor8.md), now let C have rank six on the eight u coordinates. This is class 21 in [orbits.txt](orbits.txt). The masks 134,137,400 have common bit 7 and the three disjoint remaining pairs give C. We keep the same cost units and ceiling 6656, and the same common quartic A. Write B and B′ for the two polar forms of either bit in a pair of sections. Thus B+B′=C and their half-ranks add to at least three.

## A local estimate

On an active eight-bit section put g=(−1)^F, let k be its polar half-rank, and let p count ones of P. The unshifted cost E on this section satisfies

    E ≥ max(14p, 12p + 64(18−4·2^k)).                            (1)

The first bound is from the residues as in factor8.md. For the second, use the identity

    324−X² = 256−(X−2g)² + 4(18−gX).

The shifted term costs at least 192/16=12 per one of P. Each normalized Fourier coefficient of X restricted to the section is bounded by 4, being a signed sum of eight whole-space coefficients bounded by 1/2. The normalized Fourier absolute sum of g is 2^k. This bounds the section mean of gX by 4·2^k, giving (1). In particular a half-rank of zero or one costs at least 640, and a half-rank of two costs at least 128+12p.

We use the following facts about the two quartic parts A+B^[2] and A+B′^[2].

* Their sum Δ=C^[2]+C∧B is nonzero. In a paired basis for C, the sum of the three coefficients on products of two of the three pairs is one.
* If both half-ranks are two, Δ is not decomposable. The two four-dimensional supports of the divided squares span at least six dimensions since C has rank six. Their intersection has dimension at most two. Thus the sum of their two volume forms has support equal to their combined span, as is seen in a basis adapted to the intersection. Equivalently their contractions take values in third exterior powers with zero intersection, so a contraction of the sum vanishes only when both vanish.
* If both half-ranks are at least three, Δ is again not decomposable. If both are three this follows from the rank-six comparison in [factor11.md](factor11.md), since B+B′ has rank six. If one has half-rank four, a linear factor of Δ would yield equal divided squares on a hyperplane, with one restricted form of rank at least six. Injectivity at this rank forces the restricted forms equal, impossible for a rank-six difference.

In either nondecomposable case, the sum of the two P weights is at least 24 by applying the quartic weight gap to their difference.

For the five remaining pairs, namely J on all four index values and F on the inactive one, use the charges 7 for a one of the bit and 12 for a one of its next parity off that support. The origin costs 16 separately. Where the bit has polar form B, the degree-six part counting those extra parity ones is

    A∧B + B^[3],

where B^[3] is the sum of products of three distinct paired monomials. Nonvanishing costs at least four extra ones by minimum distance. As in factor8.md, the number of J pairs containing a zero polar form is at most two or equals four. In the last case at least one zero-form section carries a nonzero affine function by [nofactor.md](nofactor.md), costing at least 896 on that section.

## Four cases for A

**A=0.** Every active section of half-rank at least two has p≥16, since B^[2] is nonzero. At half-rank three or four the stronger bound p≥32 follows from the divided-square weight bounds. Thus each active pair costs at least 640 by (1). Among the five remaining pairs a pair of half-ranks 0,3 costs at least 7·112+12·4=832, and a pair with both ranks positive costs at least 7(64+96)=1120. The four J pairs cost at least 3904, taking the lesser of 2·832+2·1120 and 4·832+896. The total cost is at least

    3·640 + 3904 + 832 + 16 = 6672.

**A nonzero, neither decomposable nor a divided square.** All active sections have p≥16, so each active pair costs at least 448. A zero polar section among the five remaining pairs costs at least 12·24=288 by the weight gap if the affine bit vanishes, and at least 896 otherwise. Thus every remaining pair costs at least min(288+7·112,1120)=1072. The total is at least

    3·448 + 5·1072 + 16 = 6720.

**A the divided square of a form of rank six or eight.** Each active pair costs at least 336. This follows from (1) if a half-rank is at most one, and from the weight sum 24 if both are at least three. A half-rank-two section alone has p≥24. Indeed if p≤16 its quartic part would be zero or decomposable. This would express A as the sum of two decomposable forms or a single one. Each decomposable form has a representative of weight 16. Two such representatives can be translated to have intersecting supports and their sum then has weight at most 30, contradicting the minimum weight at least 32 for A.

Every remaining pair costs at least 1168. A zero polar section costs at least 12·32 and its partner costs at least 7·112. Among pairs with both ranks positive only half-ranks 1,2 need attention, with basic cost 1120. If the half-rank-one bit has minimum weight 64, its support is a codimension-two flat. Its next parity has top A and cannot vanish outside this flat, since then A would have a linear factor. Restriction to any hyperplane leaves a divided square of a form of rank at least four. Thus at least four extra parity ones occur. A nonminimal weight costs more. The total is at least

    3·336 + 5·1168 + 16 = 6864.

**A nonzero decomposable.** Each active pair costs at least 464. For two half-ranks two use (1) and the weight sum 24, giving at least 544. For any half-rank at least three we have p≥24 by the same two-decomposable-forms argument just given, now applied to B^[2]. In combination with half-rank two this gives 336+128=464. Smaller half-ranks already cost at least 640 apiece.

In the remaining pairs, half-ranks 0,3 cost at least 192+784=976, and positive half-ranks cost at least 1120. With at most two zero polar sections among the J pairs the total is at least

    3·464 + 3·976 + 2·1120 + 16 = 6576.

Four zero forms for J would already give more than 6656 due to the additional 896−192 charge. The margin of 80 in the displayed estimate forces precisely three pairs of half-ranks 0,3 and two of half-ranks 1,2. Replacing a 0,3 pair by a positive pair adds at least 144, and increasing a positive pair beyond 1,2 adds at least 112.

If A∧C is nonzero then each pair of half-ranks 1,2 adds at least 48, since the sum of its two degree-six parts is A∧C. If A∧C is zero, each 0,3 pair adds at least 48 on its rank-six section since C^[3] is nonzero. In both cases the total exceeds 6656. This excludes class 21.
