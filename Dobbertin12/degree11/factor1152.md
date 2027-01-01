# Constant classes and the case of two rank-two layers at weight 1152

Continue with [the two layers](mixedfactor6.md) for the common cubic zR(w) with R=w₁w₂+w₃w₄. We cover d=0 and also every d when all F classes have type A. Denote the common linear vector on the two layers by L for J and M for F. Their quadratic parts in the six indices x are identical. The affine change for counting F preserves x and can be applied to the spectral pair. The separate change on J concerns its weights only.

## Prices for J

In constant type 0 we have j≥16. On the rank-zero layer either L is nonzero on at least sixteen points (costing 1/4 each) or the constant is one on at least eight (costing 1/2 each). If L is nonzero then j≥17.5. For support size at least 24 we have j≥18. Otherwise L is a scalar rank-two function times a fixed vector, supported on a four-flat, since two independent components give a union of size at least 24. At least three ones of the constant lie outside this four-flat.

When all J classes have type A (d≤2), in fact j≥19. The two rank-two matrices have complementary images since their sum is nonsingular. Thus there is a unique common linear label allowing both minima and then a unique constant on each layer. These prescribed labels and constants have degree at most two by interpolation on the d parameters. Discrepancies on at least 24 indices add at least 24/8 to the baseline sixteen. If the labels are correct everywhere each constant adds at least 8/4. In the only remaining case, sixteen label departures cost two and each constant adds at least 3/4 from outside the four-flat.

The [class check](check_factor6.py) enumerates all directions and translates when F is entirely type A. Discarding J baselines of at least 19, besides all A the only J lists are 0, 0B and 0BBB. For the latter two choose the low matrix in each class. This is a linear section. Indeed the Pfaffian polar on the direction is zero by the all-A image of F (take second differences on a linear choice of representatives, both layers having Pfaffian zero). The functional given by pairing with R is zero on the direction because it is constant on all-A. Thus changing representatives by R does not affect their pairings. The low representatives pair to zero, so their sum is again low. The layer at z=0 therefore has a linear common-factor family of dimension one or two. Its price before averaging is at least twelve or sixteen by [the star lemma](star6.md), and the other layer costs at least 24. This gives j≥18 or j≥20 respectively.

## Constant F other than type A

For d=0 types B and C cost at least eleven and 10.5 respectively, including the parity price. With j≥16 these are impossible. Type 0 costs at least 7.5, so J must have constant type 0 too.

When L is nonzero it has support size at most 25 by the budget. Thus it has no component of rank six. For a nonzero scalar component of M the inactive count is at least four. Indeed for rank two use the rank-two support and the four-flat restriction, and in rank four use the same bound after adding T if the resulting rank is two, otherwise the Walsh bound. The affine case costs at least twelve. M cannot vanish identically since L would be nonzero affine. Consequently we pay at least another unit on the inactive zero-matrix layer, impossible since 17.5+7.5+1=26.

If L vanishes then M is affine. A nonzero component costs at least twelve inactive departures, more than the allowance. Otherwise on every active index the zero internal frequency has magnitude at least 3/8 for the sign of F. This follows from the constant and rank-four layers of means 1 and 1/4 in absolute value. Keep just 3/56 of the 1/16 active parity price and apply the [zero-frequency estimate](vary1152.md) to add (18·3/8−2)/28 on all 36 cells. This contradicts the ceiling.

## F entirely of type A

We need only J of type 0 or 0B, since f≥7. Thus d≤1 and the prescribed optimal M is an affine vector M₀. If κ=1 the parity price on the two layers is too large. At κ=0, P on the five internal coordinates has degree at most four since both layers have even parity. Its four coefficients on z times three w variables have the form R∧M plus an affine vector of x. Indeed in lifting the sign, pairs of monomials of F whose union is one such quartet consist of a cubic term containing z and either a linear term or a quadratic term in w intersecting the cubic in one coordinate. The latter contributions are affine in x. The pair of cubics has union of size five, and the order-four coefficients of X/8 are constant. The map R∧ on linear forms is invertible in the given coordinates. Thus there exists an affine vector M₁ such that a departure from M₁ at an active index costs at least 1/8 by minimum distance. An inactive departure from M₀ costs as much by the rank-two layers.

If j≥17.5 there are at most ten departures. Hence the vector

    M+M₀+T(M₀+M₁)

vanishes. Indeed a component with cubic part q times a nonzero linear form costs at least twelve by comparing the two hyperplane sections, whose difference has rank four. A nonzero quadratic or lower costs at least sixteen. In particular M₀+M₁ is constant and any nonzero component of this constant forces the corresponding L coefficient to have quadratic part q. For J of type 0 this forces j≥12+28/4=19. For 0B the zero class alone has at least twelve departures from the zero label since q restricts to rank four on the hyperplane. Hence j≥16+12/4=19, again impossible.

The alternative j<17.5 implies J has type 0 and L vanishes. Then M and M₀ are affine, and the latter is constant. If both layer projections of M−M₀ are nonzero functions each has at least twelve inactive departures, adding at least 24/8 over the baseline. If just one is nonzero, there are at least twelve inactive and sixteen active departures. On the latter the zero internal frequency has magnitude 1/4 (one layer mean vanishes and the other has magnitude 1/2). Thus the added charge is at least 12/8+16·2.5/28, also too large.

In both arguments only M=M₀ remains. On an active index either the zero frequency or the z frequency has magnitude 1/2. If n indices use the latter, the extra charge is at least

    (36−n)/4 + (9n−32√n)/28.

This is minimized at n=36 on this interval and exceeds the allowance. This finishes the five-coordinate factor with [the mixed cases](mixedfactor6.md).
