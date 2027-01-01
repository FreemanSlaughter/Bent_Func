# Weight 1152, a triple with a common left factor

Use [the single-triple notation](simple.md) and [class types](fixed6.md). Assume γ=0 and both mixed matrices are of the form α⊗b(x) with the same nonzero α, so by coordinates the polynomials are

    δ(v) + v₁ b(x)·u + L₁(x)v₁ + M(x)·(v₂,v₃) + H(x)·u + B(x).

We exclude the three pairs of class lists (J,F) equal to (0A,AA), (AA,0A) and (0AAA,0AAA). This covers the one-dimensional case where just one image reaches zero and the two-dimensional case, since the b coordinates have dimension two.

## Two sections

Put D=H+b, W=(D,M), K=B+L₁ with subscripts J and F as needed. On v₁=1 the function has linear label W and constant K. On v₁=0 it has weight fraction 1/2 when H≠0 and otherwise at least 1/4 by the two-bit bent quadratic δ(0,v₂,v₃). Thus writing |·| for the nonzero count on x,

    j ≥ 8 + |W_J|/4 + |H_J|/8 + |W_J=0, K_J=1|/2.                  (1)

The lower bounds on j for class lists 0A, AA, 0AAA are respectively 16.5, 19, 17. For 0A use the [triple estimate](z2.md) with labels (L₁+b·u,M), one of whose polars involves u. For the other two put a=|W_J|. Then |H_J|≥|b_J|−a. When a≥24 the claim follows at once. When a=0 use |K_J|≥8 by [the six-bit support facts](radical6.md). The only other case is a=16 since any two independent quadratic components have union size at least 24 by summing the three weights and halving. Its support is a four-flat, so K_J has at least three ones outside it. This proves both bounds.

Write d,e for the nonzero counts of D_F on inactive and active indices, h,k for the corresponding counts of H_F, and q for the largest active multiplicity of any nonzero value of H_F. Here h denotes a count of labels. In units of one 32-point cell the total F cost including the available charges is at least

    f = 7/2 + (2d+h)/8 + (5(36−k)+6(36−q))/56.                      (2)

The first two terms use the two sections on inactive indices. For active indices with H_F=0 the zero-frequency sign coefficient has magnitude at least 1/4, since the v₁=0 half has magnitude 1/2 and the other half zero or one. This gives 5/56 per such cell. The P mismatch in [the triple calculation](simple.md) adds 3/28 whenever H_F differs from a fixed target. Indeed the coefficients of P containing all three v and one u arise from the constant array of degree-four coefficients in X/8 plus H_F. The mixed term times δ vanishes and no product of the other terms creates those coefficients. The target zero would charge 5/56 or more on every active index. This is impossible since the three pairs have J lower bounds as above and inactive F lower bounds 7, 5 and 5.75 respectively. For these last bounds the inactive zero classes have sizes at most 0, 16 and 10 respectively by the counts in [the varying γ calculation](gamma6.md). Hence the target is nonzero and (2) follows.

## Scalar comparison

The [finite check](check_left6.cpp) uses three scalar projections by the nonzero linear functionals λ on the two bits. For each λ the scalar functions λD_F, λH_F, λD_J, λH_J have a common polar of half-rank i. Each nonzero half-rank contributes at least 3(32−32/2^i) to 2|λD_J|+|λH_J|. At half-rank zero use |λb_J| instead. Sum these three lower bounds and divide by 16, then add eight, to obtain a second bound on j from (1).

For each of λD_F and λH_F enumerate the possible inactive and active counts by [the scalar formula](simple.md). Their difference λb_F has known counts. When F has types AA the projections have inactive counts 12,16,28 with λb_J weights 32,32,0, respectively. For 0A the two nonconstant projections coincide and the third vanishes, while λb_J has weights 32,32,64. For 0AAA all three projections are nonconstant on each side, so it suffices to allow 12 or 16 independently on F. Each nonconstant scalar affine bit has total weight 32.

On each side a triple of counts of two bits and their sum satisfies the triangle inequalities and has total at most twice the side size. Use these conditions for both pairs with their known difference, and then across the three projections. Also impose the rank triangle inequality. The vector counts d,e,h,k are half the corresponding projection totals and q is k minus the least active H_F projection count. Testing j+f≤361/14 gives only the first class pair, with

| Half-ranks | d | e | h | k | q | Remaining allowance |
|---|---:|---:|---:|---:|---:|---:|
| 0,0,0 | 0 | 0 | 28 | 36 | 20 | 4/7 |
| 1,1,0 | 4 | 12 | 28 | 36 | 28 | 3/7 |
| 1,1,0 | 6 | 10 | 28 | 36 | 30 | 1/7 |

## A shared peak

On D_F=0 each inactive occurrence of M_F≠0 costs an additional 1/4 in (2). On active indices with D_F=0 the sign has a peak of magnitude 1/2 at the frequency (0,M_F,0) in the coordinates (v₁,(v₂,v₃),u). Indeed H_F=b_F≠0, so just the v₁=1 section contributes there. Hence M_F=0 costs 1/4 at each such active index by the zero-frequency charge. There is no other zero-frequency charge already in (2) on these rows.

In the first row each M_F component has at most two inactive ones. The scalar formula gives only zero or T for such a component, so all 36 active cells share a peak.

In the other two rows |H_J|≥16 by the nonzero polar and j<17. Thus |W_J|<28. The affine projection of D_J must vanish, so D_J has just one scalar component R, of weight 16. Every M_J component independent modulo R has at least eight ones outside R by summing its weight and its weight after adding R. Two independent components modulo R would have union at least twelve outside R by applying this to their three combinations and halving. Thus some nonzero combination of M_J lies in the span of R. The corresponding combination of M_F differs from a combination of D_F by an affine function. On D_F=0 at most one inactive index can have M_F nonzero. Since a nonzero affine function has at least twelve inactive ones and d≤6, this affine difference must vanish. Consequently on D_F=0 the M_F label has at most one nonzero value. Among at least 24 active indices there at most one can have M_F=0. This gives at least 23 identical peaks.

In each case use the common-frequency bound on 23 or more cells. Its charge is at least (9·23−32√23)/28>4/7. This contradicts the table.

## One varying bit, common right factor

The same check also treats (0A,AA) and (AA,0A) when the common factor is on the right. Write β=(1,0). In suitable coordinates the two mixed terms are t′v₂u₁ on 0A and (v₁+t v₂)u₁ on AA, where t and t′ are the same nonconstant affine bit up to a constant. Put b=t′β or β respectively. Use the same D=H+b as before. Independently in each cell we may take the first v coordinate to be v₂ for the first polynomial or v₁+t v₂ for the second, preserving δ. Equations (1) and (2) still apply, with M on AA now (L₂+tL₁,L₃) and K=B+L₁. In particular D remains quadratic or lower with the same polar components as H. The P charge is evaluated in the original coordinates, where the same calculation of the quartic coefficients applies.

For J of type AA use j≥16+|D_J|/8 from (1), since |H_J|≥64−|D_J|. This gives at least 18 if D_J is nonzero. When it vanishes, every one of K_J costs at least 1/4 extra, giving j≥18 also. For J of type 0A retain j≥16.5. As before target zero is impossible. In the scalar comparison order the functionals as the first coordinate, the sum, and the second coordinate. The inactive projection counts of b_F are 28,28,0 for AA and 12,12,0 or 16,16,0 for 0A. The projection weights of b_J are 32,32,0 for 0A and 64,64,0 for AA. The same [check](check_left6.cpp) leaves only J of type 0A with the following rows.

| Half-ranks | d | e | h | k | q | Remaining allowance |
|---|---:|---:|---:|---:|---:|---:|
| 0,0,0 | 0 | 0 | 28 | 36 | 36 | 16/7 |
| 0,1,1 or 1,0,1 | 4 | 12 | 28 | 36 | 24 | 0 |

In the second row both D_J and H_J have a rank-two projection. Their affine projections given by the half-rank zero column differ by t′, so at least one vector has weight at least 32. If |D_J|≥32 then j≥8+32/4+16/8=18. Otherwise |H_J|≥32 and |W_J|≥16. When the latter equals 16, (1) adds another 3/2 from the quartic K_J off this four-flat, since on 0A the first v coordinate is fixed. Otherwise |W_J|≥24. Both possibilities give j>16.5.

It remains that H_F=β identically. Then D_J and H_J are affine and one must vanish, since if both are nonzero (1) gives j≥20. Let C′ be the label L₃ in each polynomial. It is a component of M on both sides. If C′ has rank at least four then j≥18, improving to j≥19 at rank six. Indeed when D_J=0, (1) gives j≥12+|C′_J|/4. When H_J=0 it gives j≥16+|C′_J on t′=0|/4. Restriction to this hyperplane drops rank by at most two, so these counts are at least eight or twelve in ranks four or six, respectively. Rank six is excluded by j+7 alone. At rank four at least four inactive ones of C′_F occur by the scalar formula, adding at least one, impossible.

Thus C′_F has rank at most two. If nonzero its inactive count is at most nine by the allowance and the extra 1/4 charge. By the scalar formula this forces rank two, weight 16 and at least four inactive ones. On the active side with C′_F=0 we have a peak of magnitude 1/2 at frequency (0,L₂+tL₁,0) on v and zero on u. This frequency remains the same in the original coordinates. If C′_F vanishes identically there are 36 such indices with allowance 16/7. Otherwise there are at least 24 with allowance at most 9/7. If m of these N indices have peak at zero, charge

    m/4 + (9(N−m)−32√(N−m))/28.

Here the two frequencies are measured on disjoint groups. The expression increases with m for N≤36. Even at m=0 it exceeds the respective allowances for N=36 or N≥24. This concludes the one-bit cases.
