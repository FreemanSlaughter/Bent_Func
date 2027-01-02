# A cubic obstruction to concentrating on the minority signs

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

In the even case of rank two with p=512, **D≤404**. This removes the last positive-rank case at weight 912. The proof strengthens the negative-product bound by 1152 units of slack, independently of the weight.

Use the four-point fibres parallel to V=im Ξ. Shift the odd nine-flat of the spectrum to a subspace by modulating r and Y₁ by the same character as in the [projection argument](upper712.md#even-spectrum-with-512-odd-quotients). This preserves C. Suppose the sign product is negative on every fibre. On each fibre call the unique point of the less frequent sign the minority point. We prove that **at least 24 points of C lie off the minority points**.

## A small error would have to vanish

Use coordinates x on nine bits and z,t on V. Write

    q=f+zl+tm+zt,         A=R+zP+tQ,

where f,l,m have respective degree bounds 3,2,2 and top parts R,P,Q. Since A^[3] is the volume on x, comparison of its coefficients gives the exterior identities

    R^[3]≠0,       PR^[2]=QR^[2]=0,       PQR=0.

On each fibre the minority indicator is the Boolean product (z+m)(t+l), by completing the product in q. Put U=Δ_zΔ_t C on the nine-bit quotient. By the [integer lift](upper960.md#the-two-minimum-directions) we have

    U = lm+f+H,     deg H≤2.

Indeed the mixed coefficient in the integer sign of q is −2 modulo four, and after removing this constant and dividing by four its reduction modulo two is lm+f+l+m. The corresponding mixed coefficient from Y₁ contributes only terms of degree at most two after the same adjustment, since all coefficients of order at least five vanish modulo eight.

Consider the error word

    E = C+(z+m)(t+l)U.

Let n count the points of C other than the minority points. The mixed coefficient of E vanishes, and each of its two single coefficients on x has weight at most n. In fact on any fibre with no error off the minority point, E is identically zero. These single coefficients have degree at most four. For example the z coefficient of C at t=0 has fifth part PR. The corresponding coefficient lU=lm+lf+lH has the same fifth part. The calculation for t is identical with m in place of l.

If n<24, both coefficients vanish by minimum weight 32 on nine bits. Now E depends only on x. Its degree is at most six, since lmU=lm(f+1+H) has seventh part PQR=0. Every nonzero value of E costs three points off the minority positions. Hence on nine bits E has weight below eight, forcing E=0.

## Why exact concentration is impossible

If E=0, evaluate at z=t=0 and compare sixth parts. With B=lm as a Boolean product and B₄=PQ, this gives

    R^[2] = (Bf)₆ + PQ H₂.

Multiply by R in the exterior algebra. The left side becomes the nonzero volume R^[3]. The last term vanishes by PQR=0. The part of (Bf)₆ from disjoint monomials contributes zero too, since it is B₃R+PQ f₂ before multiplication by R, and RR=0.

The only remaining contributions use a four-set from B₄ and a triple from R meeting in one coordinate i. The second triple, from the exterior multiplication by R, must be disjoint from their union. For fixed i the parity is the volume coefficient of

    (i_{eᵢ} B₄) R^[2],

where eᵢ is the coordinate direction. Indeed the two triples are an unordered disjoint pair covering the complement of the four-set with i removed. Exactly one contains i, which determines the first triple uniquely. But the displayed product is zero for each i. By the product rule the contraction of PQ is a sum of a multiple of P and a multiple of Q, both killed by R^[2]. This contradicts R^[3]≠0 and proves n≥24.

## The strengthened inequality

In the [fibre comparison](upper712.md#using-the-small-slack), a negative-product fibre costs at least 48 per point off its minority position. The [checker](check_directions920.py) obtains minimum costs 0,64,112,144 for zero through three such points by direct substitution. The independent spectral charge still applies. Thus

    12(41216−84D−65c) ≥ 28(256−D/2)+1152.

If D≥408 then [the rank-two digit and derivative bound](plane920.md) gives c≥104. Already at D=408 and c=104 the available 2208 is less than 2608. Increasing D only increases the shortfall. For positive product the [original bound](edge920.md) requires at least 24c≥2496. Since the [contraction identity](edge920.md) forces one of these constant products and D is divisible by four, D≤404 follows.
