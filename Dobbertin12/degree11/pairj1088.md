# Rank eight, weight 1088, affine F and paired J

Use [the constant case](const1088.md), with F=A+M·w, J=B+L·w+w₁w₂ and three internal bits. Let h be the dimension spanned by the values of M. The scalar case already excludes h≤1. The [finite comparison](check_pairj1088.cpp) leaves 27 rows for h=2 and eight rows for h=3. The further comparisons below reduce these to 25 and five. In particular when M has three independent polars one scalar projection must equal T. The rows give necessary conditions only.

## Scalar rows

Use the scalar rows and all rank, count, trace and bias tests of [the weight-1024 enumeration](cubic1024.md) with t=136, applied to every line P,R,P+R of scalar projections. Add the following checks.

* A projection H of weight 64 and rank two, including after adding T, is the indicator of a six-flat. Test the remaining projection R on that flat, obtaining the counts by intersection with H on each side of T. The restricted half-ranks of R and R+T are at most three and each drops by at most two. The same restricted ranks result after adding H. The restricted T has half-rank three for type 13 of H and two for type 14, according as the plane of defining linear forms is symplectic or isotropic. Test the rank triangles and six-bit quadratic biases. When the ranks of the two restricted forms sum to the rank of T there and neither bias vanishes, the normalized biases multiply to that of T by polar splitting.
* Each group of fixed values for P,R on a side of T has size zero or at least four by the degree-six minimum. If a group is empty then qPR=0 at top degree, with q the polar of T. Consequently the top C+PR has no linear factor, since multiplying by q gives the divided cube qC with no linear factor.

## Bounds on j

Put D=B+L₁L₂. Then

    j = 64 + wt(L₃)/4 + wt_{L₃=0}(D)/2.

Suppose the polar span has dimension at most two. If L₃ is nonzero then j≥88 unless its weight is 64. In that case on each of the three hyperplanes avoiding that six-flat the two remaining polars restrict to dependent forms, so D has top C there. Splitting the hyperplane into two six-flats of rank six gives at least sixteen ones. Each point off the six-flat is counted twice, giving j≥92.

For L₃=0 and dependent paired polars use j≥87 from the weight-46 bound. For independent paired polars P,R the top C+PR depends only on their plane. Use the following bounds, all at most 87.

* The [paired comparison](const960.md) gives j≥76 except for types 22,31,31 and 22,42,42 where we use 72.
* Use 79 if a linear factor is excluded, by the empty-group test above or the [pencil list](pencil8.md). If one polar has rank two use 80 by fixing one factor, giving sixteen ones on each of two seven-flats.
* When q belongs to the plane apply the [twisted quartic bounds](twisted8.md) to C+qP. For type 13 use 32 as in [the balanced comparison](constbal8.md). For type 14 use 46 since the top is the divided square of q+P. The latter observation also applies to triples 14,31,31 and 14,41,41. Indeed the other two forms after addition of q have rank two and rank-two sum, so their exterior product vanishes.

In polar dimension three try every nonzero projection as the polar of L₃. Again take 88 unless L₃ has weight 64. In that case use 80, improved to 86 if any complementary plane has C+PR with no linear factor by either test. Indeed on the three avoiding hyperplanes the same quartic part is obtained for any such basis, since the exterior polar restricts to zero. This gives at least eight ones per hyperplane with multiplicity two. Also use at least 84 if two polars differing by the exterior polar both have type 31 or 41. After adding q their two factor planes meet in a line belonging also to the exterior factor plane. On the hyperplane avoiding L₃ defined by this shared form one paired polar restricts to q. The top C+qR remains nonzero since multiplying by q gives a nonzero six-form there. This supplies eight ones even on that single hyperplane.

## The F comparison

Use the [frequency charges](const960.md) and the ceiling 3264/28. Include half the inactive nonzero-label count and, in the two cases 13,31,40 and 14,40,41 with a projection T, the inactive zero-label additions of [the plane comparison](plane1088.md). For a nonzero active label of multiplicity s use the bound with √s, improved by the chord estimate of the plane comparison when h=2. For the zero group use s/2, improved to 18s/28 for s≤8. Indeed each occupied frequency can contribute at most s/2 to the correlation and already costs four in the numerator. These bounds retain 3/14 per active parity error π.

For each projection plane use the parallel-plane test from the same comparison, including the count identities on both sides of T. Minimize the number p of active ones of PR+U, the paired coefficient of π, without any extra price for Z. At either setting of the remaining bit U is quadratic or lower. Thus at least 2p errors occur over the two settings together, giving an additional 3p/7.

When h=3 there are seven planes to test. If the remaining allowance is below 64·3/14 the internal cubic coefficient of π vanishes on the active set. It is affine there, since the sign of an affine internal function contributes zero to this coefficient after division by eight. A nonzero affine restriction has at least 64 active ones. Without a cubic, at each x the seven paired coefficients are the evaluations of one alternating form on the seven nonzero bivectors, all decomposable in dimension three. A nonzero form gives four ones and forces at least two π errors. Thus we can also charge 3/28 times the sum of the seven minima.

In this last test minimize p+d instead of p, where d counts U ones on the inactive zero group of the projected pair, by the [parallel-plane count identity](plane1088.md). The affine cubic coefficient vanishes globally since it vanishes on the active set. Thus the paired coefficient is independent of the third bit, including on inactive indices. For an inactive nonzero label there is just one plane on which the projection is zero. On one slice F=0 throughout, so a U one forces at least one X/8 parity charge, worth 3/14. At a full zero label, either F=1 throughout, costing one, or the paired bits are those of the quadratic internal parity X/8. Four nonzero paired bits then force two errors, again allowing 3/28 per occurrence. No inactive error is charged separately when h=3.

## Enumeration

For h=3 two independent affine components are impossible. Their common zero set contains at most forty inactive indices by restricting T to a six-flat of rank at least four. This gives at least forty inactive units on top of j≥87. Enumerate the other cases up to changes of basis. Take the affine component first if present and otherwise a least row. Take the next two basis rows successively least outside the preceding span, breaking ties by lexicographic comparison of the full list. A constant-one component is impossible by its inactive cost. For each side the count of a nonzero label m equals one fourth the sum of the seven scalar weights with sign positive at projections taking value one on m and negative elsewhere.

    c++ -std=c++17 -O3 check_pairj1088.cpp -o pairj
    ./pairj

Each line gives h, the floor on j, the sum of the minima in the last parity test, and the 2^h−1 scalar rows in binary mask order as ik.u.v. The last two numbers of a scalar row are inactive and active counts. The checker rounds frequency charges down and uses integral units of 1/28000.

## Further exclusions

For h=2 the row of types 13,31,40 has j≥80 and the same F groups as the [13,31,40 comparison](plane1088.md). The inactive base is 14 and the 100-point frequency cost is at least 520/28. The three six-flat error counts are odd, with room for only four errors in total. Thus each is one, and the absolute transform bound 2320 from that comparison suffices. For 22,22,40 use the [four-bit block comparison](plane_end.md). Its only J requirement is j≥78+δ for this row, covered here by 79.

For h=3 the row with affine projection and a projection T has inactive scalar sum 224. Use the [affine-projection bounds](space1088.md), which concern F alone. Its inactive zero-label group adds four units and the active derivative adds 48/28. This exceeds the allowance even without the projected parity test, since the base cost is at least 80+28 and the largest active group has size 64, costing 128/28.

Among rows with three independent polars and a T projection, the one with three rank-two projections has the same F data as the first list of [the three-dimensional comparison](space1088.md). Use its disjoint six-flat argument with j≥86 in place of 84. The row with four projections of type 22 is its fourth list, with the same basic cost 3192/28. Its 48-point group argument uses only F beyond this cost. These two exclusions leave three rows with independent polars, all with a T projection, and two rows with dependent polars.
