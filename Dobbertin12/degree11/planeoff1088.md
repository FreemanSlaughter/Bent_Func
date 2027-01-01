# Weight 1088 when F has no zero matrix on a varying plane

Together with [the line exclusion](off1088.md), this forces F to attain the zero matrix in every case of nonconstant matrices without a pure cubic. Variation in three dimensions automatically reaches zero. For variation in two dimensions [the initial comparison](mv8.md) already excludes both images missing zero. Suppose J reaches zero and F does not.

Take two independent class bits x,y and internal variables u,v,w with quadratic terms

    Jₘ=w(yu+xv),        Fₘ=uv+w((y+c)u+(x+d)v)

for constants c,d. Write L,M for the corresponding labels of J,F, and B,A for their constants. The radical bit of J is λ_J=xL_u+yL_v when (x,y)≠0. The radical bit of F is

    λ=(x+d)M_u+(y+c)M_v+M_w+(x+d)(y+c).

Write q for the full polar of T and Q for its restriction to a class, of rank 4 or 6. Use the [same prices](mv8.md). The matrix baselines are 7·192 for J and 7·120 for F, leaving 1080 for all additional charges. We refer to these additional charges as the J and F prices below.

## Global F comparison

Use the [paired coefficients](off1088.md) on uv at w=0 and 1. Set

    U=(X_{uv}+4)/8 modulo two at w=0,   H=U+M_u+M_v,
    E=A+M_u M_v+T H,                    E'=E+λ+TK.

Both have the same degree-four part. Here K is affine as in [the varying calculation](mv8.md). At active indices E,E' are the two paired coefficients in P. At inactive indices with λ=0 they agree and indicate the wrong constant. When λ=1 at inactive indices exactly one is set. Let p be the inactive weight of λ and a the active weight of 1+λ. Then

    F price ≥ 6(wt E+wt E')+p+5a.                                  (1)

Indeed each P point costs six in addition to the zero-frequency price 5a, each inactive constant error costs fourteen, and each inactive λ=1 costs seven. When 5a is dropped, the factor six can be replaced by seven and the p term dropped, since each P point costs at least 224/32 even without a frequency estimate.

We use three floors for the common top D=C+M_u M_v+qH, now writing the quadratic factors for their polar forms.

* If either paired polar is zero, or their product vanishes, both weights are at least 30 since qD=qC has no linear factor, as in [the quartic comparison](cubic1024.md#quartic-comparison).
* If the product has a linear factor, D is nonzero for the same reason, giving sixteen.
* If the correction qM_u M_v is decomposable or zero, the weights are at least 24. Indeed the alternating matrix of complementary coefficients of qD has rank at least six. For qC the matrix has rank eight, and a decomposable six-form contributes rank two. If D were a product of four linear forms the corresponding matrix for qD would have rank at most four, by extending those forms to a basis. Thus the binary Reed–Muller gap below 3/2 of minimum weight applies (also an immediate special case of the [Kasami–Tokura theorem](../spectral/zero.md)).

## Check

Run [check_planeoff1088.py](check_planeoff1088.py) beside the line checker and check_mv8.py. Apply the same exact parity-weight refinement as in [the line check](off1088.md). When K is constant within classes its four values must have even weight since they are affine in x,y. Only one class has a different active size from the other three, so cyclic orders suffice. The output gives the total price including baselines, F price, lower bound on p+5a from the scalar lists, residual polar dimension, J zero-class price, and the three lists of rank pairs as before. Thirteen rows remain. The allowance in a row is 3264 minus its first entry.

We use affine shears of w. These preserve the matrix terms, leave the labels of J,F equal modulo affine corrections, and do not change constant top C. The weight and parity comparisons may be applied after each change.

## All J radicals affine, except the rows priced 2688 and 2912

These are the four rows priced 3032,3120,3152,3200. On the J zero class L_u,L_v have zero residual polar and vanish. At 3032 any nonzero affine label costs 448 instead of 112. In the other rows an independent affine label raises the union price by at least 224 by averaging the three projection weights (one at least 32 and the other two at least the minimum for their common polar). An affine radical label on a nonzero class, if nonzero, costs 224 in place of 56. Thus all must vanish except possibly one in the 3032 row.

With one exception at 3032, take the seven-flat made up of the zero class and any one of the other two classes with vanishing radical. The matrix there is a fixed pair times one class bit. The paired labels vanish on class zero, so affine translations clear them on this seven-flat. The new constant has at least sixteen ones by the rank-six quartic bound. This adds at least 14(16−4−4)=112 for the combined classes beyond the two four-point floors, in addition to the increase of 168 for the exception. This exceeds 232.

If all radical labels vanish, the [two-bit shear](mv8.md) clears L_u,L_v simultaneously. Thus the J price is at least 14·46=644. On the zero class a B one costs at least 14 even when L_w≠0. On all nonzero classes it is a constant error. The smallest F price of these four rows is 464, already too much.

## At least one nonaffine J radical

Seven rows have this property. The two nonzero residual polars of J radical labels are identical. Choose x,y so L_u has this residual polar R and L_v is affine on each class. The radical on x=0,y=1 must vanish, since a nonzero affine costs 224 in place of 56 or zero, exceeding the allowance. Choose the residual coordinates in advance so that in residual rank four q=Q+xz+yt in paired coordinates. This is possible because the class-bit plane is isotropic for the inverse form. We may thus write

    L_v=(1+y)ℓ+xD

with ℓ affine on the six residual coordinates and D affine in all coordinates. Indeed at x=0 the two slices specify the first term. Shear w by D to remove the last term.

Suppose first ℓ=0. Then M_v is affine and (1) gives at least 360+p+5a. This exceeds the printed F price plus allowance except at 3072 and the row 3232 with F list 02021111. In both rows R has rank two. We can add at least 84 for J. On x=1 the radical is L_u. If its weight there exceeds 32 it is at least 48 by the quadratic formula and adds at least 7·16. Otherwise L_u is the indicator of a five-flat. On its complement the paired constant discrepancy is B since L_v=0. Each of the three avoiding hyperplanes gives four B errors, with multiplicity two, as in the line proof. This finishes the two rows.

For nonzero ℓ the J zero-class price increases by at least 224 in dimension one and at least 112 in dimension two, by counting the new affine projection of weight at least 32 and the doubled polar projections in the union. Thus only 3072 and 3112 need consideration. A constant one would give the entire zero class and is impossible. In these two rows Q has rank four, the two independent zero-class polars are R and Q, and R has rank two. The space of residual coordinates has four variables carrying Q and two radical bits. We claim the slope of ℓ is among the four coordinates carrying Q.

At 3072, R and Q+R are complementary pairs of Q. Among their two copies each, differing by ℓ, at least one pair of copies attains minimum weight on both. Indeed a departure for both types would add another 2·16·14/4=112, exceeding the remaining 80. Hence the slope lies in the plane of R or of Q+R since biased quadratic words depend only on the coordinates of their polar images. At 3112 there are only 40 units left. Both copies of R attain minimum and so do both copies of at least one of Q,Q+R (two departures would add 2·8·14/4=56). Thus the slope belongs to R's image and to the image of Q or Q+R. In the latter case it belongs to Q's image too. Otherwise write R=ℓs at top degree, with ℓ outside Q's coordinates. Since Q+R has rank four, the plane of R must meet the four-space of Q and we may take s in it. Writing Q=sz+ij in paired coordinates gives Q+R=s(z+ℓ)+ij, whose image does not contain ℓ.

We now have M_v=yℓ and M_u=R+xU+yV in top degree for some linear forms U,V. In the eight-coordinate space the polar q can be written Q+xz+yt in paired coordinates. This follows by splitting off the nonsingular four-space of Q, since the residual radical has dimension two. At 3112 and at 3072 if ℓ is in R's plane, qM_u M_v=qxyℓU is decomposable or zero. Indeed the three forms x,y,ℓ are mutually orthogonal for the inverse symplectic form, so the restriction of q after killing these and U has rank at most two when all four are independent. At 3072 if ℓ is in the complementary pair, write Q=R+ℓs. Direct expansion gives

    qM_u M_v=xyℓ R(z+U),

also decomposable or zero. Therefore (1) gives at least 288+p+5a. This exceeds 272+80 and 256+40 respectively.

## The two rows with zero printed F price

These are 2688 and 2912, with allowances 576 and 352. Both L_u,L_v have zero residual polar and L_w has residual polar Q. The product M_u M_v in top degree is divisible by xy, so (1) gives at least 192 in all circumstances. Let N count nonzero affine radical labels among the three nonzero J classes. Each adds at least 168 or 112 according to row. If L_u,L_v are not both zero on the zero class, the J price also increases by at least 224.

Consequently N≥1 with a nonzero extra label on class zero is impossible, as is N=3. When class zero has L_u=L_v=0 and N=1 or 2, take x=0,y=1 to have vanishing radical. The preceding shear gives L_v=0 globally. Now (1) gives at least 360. For N=2 this is enough. For N=1 in the first row we need more than 408. If λ≠T, it differs by a nonzero affine function on at least one class, contributing p+5a≥32+4·12=80 there by the scalar counts. A constant difference costs more. If λ=T, use the factor seven in (1) to get 420.

Suppose N=0 with L_u,L_v not both zero on class zero. The 2912 row is already excluded by 224+192. In the 2688 row, if these two labels are dependent on class zero, arrange L_v=0 there. Shearing again gives L_v=0 globally and 224+360 suffices. If independent, no affine combination can be constant one, as this would cost 896 on that class instead of 336. Denote the class-zero restrictions by U,V. There are three affine projections of weight 32 and four copies of Q of minimum weight 24. Their sum divided by four gives a union of at least 48, so the additional J price is at least 336. Two departures among the Q copies would add 2·8·14/4=56, impossible with 192. Therefore the slopes of U,V both lie in the image of Q, by taking differences among at least three minimum copies.

Since xL_u+yL_v=0 globally we have

    L_u=(1+x)U+yW,      L_v=(1+y)V+xW

for a common affine W. Indeed the first two residual affine restrictions on the axes are specified by U,V and the vanishing of the corresponding radical labels. The remaining correction terms yW and xW may initially use different affine forms, which agree on x=y=1, so one affine form serves on their union. Shear to remove W. Then qM_u M_v=qxyUV is decomposable or zero by the orthogonality argument above. Now 336+288 suffices.

Finally let N=0 with both extra labels zero on class zero. Clear L_u,L_v simultaneously. Then M_u,M_v are affine. The J price is at least 644, leaving at most 436 for F. By (1), p+5a≤76. The bit λ+T is quadratic, so if nonzero its weight must be 64 by the quadratic formula. But a minimum six-flat has at least 24 active indices, by the restricted rank of T. Thus λ=T. Now the F price is at least 420. Moreover K=1 since otherwise at least 64 active indices have odd parity, costing at least 448.

There are at most 16 spare units and B has weight at most 47. With w=0 the entire J slice is constant B. Thus the uv coefficient Y of Z divided by eight at w=0, reduced modulo two, has weight at most 47+2. As in [the line comparison](off1088.md#coupling-with-the-odd-half), each nonzero value where B vanishes consumes at least six spare units. Since Y is quadratic or lower it vanishes, and U+Y is affine by divisibility in X+Z. Thus H is affine, and E has quartic top C, giving weight at least 46. This contradicts the 436 ceiling since E'=E. This eliminates the plane case.
