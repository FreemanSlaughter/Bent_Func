# Independent residual free polars on the varying line

All ten independent rows of [the line test](bal_line.md) are impossible. After excluding six of them directly, we use joint parity constraints on the four with residual triples 30,12,21 or 30,13,31, two rows each.

Use the same notation. The first residual type is that of V in R=V+z since c=1 throughout the ten rows. Write U,W for the residual polars of the two other projections and keep Q for the rank-six index polar on the common seven-dimensional direction. Let d be a nonzero radical vector of Q. Use units of 1/56 with ceiling 6256. The [verifier](check_bal_line.cpp) asserts the numerical floors used below.

## Types 12 and 13 in the first position

Here U,W both have type 12. Each uses two symplectic covectors annihilating d. Indeed adding the form drops the rank of Q by two, so rank additivity splits Q into that pair and its complement. Thus V=U+W also annihilates d and has symplectic trace zero on the six-dimensional quotient. By trace we mean the sum of coefficients on the three standard pairs, which equals the inverse pairing of the two factors for a rank-two form. This excludes type 12 for V.

For type 13 the global V on x has the same rank two as its restriction. Its global factor plane therefore restricts bijectively onto the residual one. In particular the two factors annihilate d. On covectors annihilating d, the inverse pairing of q is the inverse pairing on the quotient applied to their restrictions. This follows by extending a six-bit symplectic basis by the pair containing d. Hence the global pair is isotropic as well. This contradicts the global type 13 of R, which requires adding the pair to q to drop the rank from eight to six.

## Type 22 in the first position

There is one row and c'=0. Its minimum j is 72. The global test leaves no extra unit in j. Indeed its inactive and frequency price is at least 33 in j units, and the four-mask test requires at least 28 parity units of 12 at j=72. More precisely the active zero group has size 68 and its chord charge brings the price above 33.67. The total margin is below three units of 1/56, with at least 32 paid for each further unit of j since at most two parity points per unit can be recovered.

Both V and q+V have rank four globally and on restriction. Hence V cannot annihilate d. Otherwise d lies also in the radical of the restricted q+V. For a form whose rank does not drop on restriction, each radical vector of the restriction is a radical vector globally, as seen by intersecting the global radical with the hyperplane. This would make d a radical vector of q.

On the paired J half the radical label has rank four, so this half costs at least 44. On the zero half consider the two free labels of polars U,W, of types 12 and 13. Their sum has polar V. Their weights and the weight of their sum give at least (32+32+48)/4=28. Equality requires both rank-two labels to be minimum. Since U annihilates d and V does not, a factor of W is nonzero on d. Choose its avoiding hyperplane and then an avoiding hyperplane from U. Their intersection is a five-flat on which Q has rank four, since the first restriction has rank six and the polar images of U,W are disjoint. Both labels vanish on this flat. At either z setting the constant retains a nonzero fourth part, so at least two more units occur. This rules out the row.

## Type 21 in the first position

There are two rows, differing only in c'. The residual V is the sum of two disjoint pairs U,W. As V has type 21, a third disjoint pair D completes the split Q=U+W+D. On the two halves write the inactive labels in a basis with polars (U,D) and (W,D), respectively. This follows by replacing the first projection P by P+R on the second half.

The weights in the two halves are exactly 32 for each of these labels. For the projections with t dependence this follows from the global counts 80,112. For R the sum is 64 and each weight is at least 32. Thus the corresponding zero sets are three-point sets on their own pairs, extended over all remaining coordinates. Each half has 72 common zeros.

Here j≥80, and the 112 inactive nonzero labels cost 1568. The mixed coefficient of the active parity word has fourth part UD or WD on each half. The quadratic correction has degree at most three after graph substitution there. Thus the price includes at least 16·12 from parity by degree. This leaves

    6256−56·80−1568−16·12=16.

Consequently the inactive constant E vanishes on both common zero sets, since each error costs 28. Write H for the residual polar of the z coefficient of A. On both halves the fourth part of E is Γ(Q)+QH.

On the first half, choose coordinates so the two minimum labels themselves are the products on the U,D pairs. Every monomial of E contains one of these pairs. Indeed setting either factor of each pair to zero makes E vanish, which forces the coefficient of any monomial avoiding both pairs to vanish. In the fourth part the terms not containing U or D are precisely W times the terms in H crossing the U,D pairs or connecting either pair to the radical coordinate. Thus all these terms in H vanish. Applying the same reasoning on the second half with W,D gives H supported on the four U,W coordinates plus a multiple of D.

On the first common zero set the active free label is (0,1), and the active constant agrees there with the z coefficient of A. Test this frequency against the actual sign on these 72 indices. The sum of the normalized Fourier absolute sums of the signed indicator and its modulation by q is at most nine. To see this, extend from the first half and remove affine signs. The D factor is a three-set with norm 3/2. On the U,W block there are three U settings with W unrestricted. For one of the two signs the W quadratic coefficient vanishes. The three rows each have norm one as affine signs extended from a flat. For the other sign the two-bit W quadratic is nonsingular. At each of four W frequencies its normalized transform is half a signed three-set on U, hence has norm 3/4. Thus each block norm is at most three and the radical contributes only an affine sign. This proves the bound. The [frequency price](balvar8.md) is now at least 18·72−128·9=144 in addition to the parity charge. This is impossible.

## Type 30 with c'=0

In this row R=T exactly by the global counts, so the remaining inactive label P has residual polars U and U+Q on the two halves. The verifier gives either j≥90 or a combined j and f price of at least 111 before the parity charge. The inactive count of P is 80.

Write G=Γ(Q)+QH as above. The two sixth parts UG and (U+Q)G sum to QΓ(Q), which is nonzero. Thus the inactive errors counted by (1+P)E have weight at least two on at least one half. Also, at either fixed v the u difference of active parity has these same two sixth parts. Indeed its leading part comes from the active label times the active constant, by [the first difference calculation](balzero6.md). This forces at least four parity points in total. The two alternatives respectively give

    56·90+14·80+28·2+12·4 = 6264,
    56·111+12·4 = 6264.

Both exceed the ceiling.

## The four rows of type 30 with both lines missing zero

Now R=T. We use all eight x coordinates and denote the global polar of q by q as well. Let H be the global polar of the z label in A. On the residual seven-space, the checker forces type 23, 32 or 33 for H. Thus the global half-ranks of H and H+q are at least two, with at least one at least three.

Complete the v,z pair separately for the two values of u. Let e be the mean over u of the inactive weight of F as a function of x, and b the mean weight of the corresponding completed discrepancy in J. The inactive value of F is independent of v since R=T. The two prices are 28e and 56·64+28b. On each side the two words in x, indexed by u, have fourth part

    f = Γ(q)+qH.

For F the difference of the two words is P on z=q. For J the difference is the u label on z equal to q plus an affine function, obtained from the vanishing of its v label. In either case the two residual halves have difference words of polars U and W=Q+U. Its mean weight contribution is half the weight of this difference, plus the weight of either word where the difference vanishes. On each half the latter word has fourth part G=Γ(Q)+QH. In residual expressions we use H for the restricted polar.

**Claim.** Both e and b are at least 46. If the global types of H,H+q have half-ranks two and three in either order, both bounds become 48. In this exceptional situation the restricted H must involve the radical of Q. Otherwise H and H+q retain their ranks on restriction yet have a common residual radical vector, impossible as in type 22.

It suffices to consider minimum difference words on both halves. For types 12,21 the weights are at least 32 and 48, and for 13,31 at least 32 and 56. Any nonminimum weight is at least 64, already sufficient. In the minimum case the words depend only on the coordinates spanning their respective polar images. We work up to affine translations on each half.

### Residual types 12 and 21

Write Q=ab+Y, U=ab and W=Y, with Y a sum of two paired products on four coordinates y, and w a radical coordinate. Write the quadratic H on the five y,w coordinates as H₀(y)+wL(y). On the first half the difference vanishes on three settings of a,b. Each of these five-bit sections has top

    D = Γ(Y)+YH₀+wYL.

If D is nonzero, this adds at least six errors to the starting 40. On the second half, consider the coefficient of ab on the ten y with Y=0 and both values of w. The coefficient there is H₀+wL plus an affine term, since it differs by a multiple of Y and affine terms before restriction. Each one gives an error. If L is nonzero, then D is nonzero by injectivity of wedging Y on linear forms and the second half contributes at least four more, since a nonconstant affine function of y has at least four ones on Y=0.

Take L=0. Between the three first-half sections the cubic differences are Y times the differences of the two linear coefficients of a,b in H, combined according to the section changes. More precisely a change by (i,j) gives cubic Y(iHₐ+jH_b), where Hₐ,H_b are the linear forms on y,w paired with a,b. If either involves w, some pair has difference weighing at least six. Indeed its two w sections differ by Y plus an affine function. When D is nonzero the third section adds at least two. When D is zero, H₀ is neither zero nor Y as a polar, and the coefficient test on the second half adds at least two. This last assertion follows from twice the restricted weight being at least 4+4−6 for each w, by adding Y. Thus any involvement of the radical gives at least eight extra errors.

It remains to get six extra errors for D=0 with no w terms. A nonzero Hₐ or H_b gives at least four in a pair of sections by the cubic minimum and at least two on the second half as above. If both vanish, H₀ and H₀+Y have equal rank. Their four-coordinate Pfaffians differ by 1 plus the coefficient of the volume in YH₀, hence agree. The rank-six requirement on one of H,H+Q forces that common rank to be four. The coefficient test now gives at least 6+6−6=6 on the second half, counting both w values. This proves the claim here.

### Residual types 13 and 31

The starting contribution is 44. Write U=ab, and choose the first-half coordinates so the difference word is ab. On the three avoiding sections, if the fourth part in the five remaining variables is nonzero we gain at least six. If any two of the sections have nonzero cubic difference we gain at least four. Otherwise G is divisible by U in the exterior algebra. Indeed the three settings affinely span the pair, so all terms containing just one of a,b vanish as well.

In this last case WG=QG is the six-dimensional volume on the paired coordinates, since QΓ(Q) is this volume. On the second half multiplying a word by one plus the difference word therefore gives a nonzero sixth part, adding at least two.

Moreover, divisibility by U forces H to annihilate the radical d. Both a,b divide QG and hence annihilate d. Contract G with d to see that U divides Q times the linear form H(d,·). If the latter form were nonzero, take it as the first paired coordinate. Its product with Q has only that one linear factor, since the remaining two pairs form a rank-four polar whose product with any nonzero linear form on their four coordinates is nonzero. This is a contradiction. The claim follows.

### Simultaneous differences and the triangle of zeros

We apply the [two parity tests](gram8.md) at each fixed u, with the varying free bit now v. The initial bill is at least

    56·64 + 28(e+b) ≥ 6160.

This allows at most eight parity points across the two settings. Write Eᵤ for the inactive word in F, Hᵤ for its z label before substituting q (polar H), and Dᵤ for the completed discrepancy in J. Modulo sixteen the v coefficient in X has the form

    4(z+q)+8(L'+zY),

where L' has fourth part Γ(q) and Y is at most quadratic. Put V*=L'+q+qY and O=1+q+Hᵤ+Y. Here K=0 everywhere in the simultaneous difference test. Thus on active indices the v difference of parity is V*+Eᵤ+O, and on inactive indices with Eᵤ=0 it is V*. The active difference has fourth part q times the polar of O. It must vanish in degree four, since otherwise we would need at least sixteen parity points.

The kernel of wedging with q on two-forms is the span of q. This follows by inspecting the mixed terms between pairs, then the coefficients on two complete pairs. Hence a nonzero O would have weight at least 120, while every one outside Eᵤ costs a parity point and

    wt Eᵤ ≤ 2e ≤ 2(2672/28−46) < 99.

Thus O=0. In particular the polar of Y is q+H. This is also the polar of the corresponding coefficient in Z−r by the order-four divisibility used in the triangle test.

Now the v and z labels of J have polars q,H. At every x with Dᵤ=0 the three zeros form a triangle. Take the edge in the z direction. Its parity difference W₂ and the word W₂+Dᵤ have fourth parts

    Γ(H)+Γ(q)+(q+H)H = Γ(H+q),     Γ(H),

respectively. For a polar of rank four, six or eight use the weight bound g=16,32 or 46 for a word with its divided square as fourth part. These follow from degree, four six-bit sections with the [Gram bound](gram8.md), and the eight-bit Gram bound respectively. By adding the two weights, at least

    (g(H+q)+g(H)−wt Dᵤ)/2

edges have difference one on Dᵤ=0. Each forces a parity point in J. Summing over u gives total price at least

    3584+28e+16b+12(g(H)+g(H+q)).

For global half-ranks two and three in either order this is at least 3584+44·48+12·48=6272. Otherwise the sum of the g bounds is at least 62 and the price is at least 3584+44·46+12·62=6352. Both exceed 6256. This completes the independent case.
