# The two ten-variable quartic classes after the minimum

Let the fourth part of a Boolean function B on ten bits be the divided square of a nonsingular alternating form, with no higher terms. In addition to the [minimum class](quartic10.md), **each of weights 260 and 264 has exactly one affine class**. The equivalences preserve the specified alternating form. The comparison here is computer-assisted.

In each row take three even subsets S,T,U of disjoint blocks of the indicated sizes. They supply ten binary coordinates. Define m by ordinary integer arithmetic.

| Weight | Block sizes | m |
| ---: | --- | --- |
| 260 | 7,3,3 | (&#124;S&#124;+&#124;T&#124;+&#124;U&#124;)/2−2 |
| 264 | 5,5,3 | (&#124;S&#124;+&#124;T&#124;−&#124;U&#124;)/2 |

In both rows a representative B is given by

    B = [m ≡ 0 or 3 modulo 4],     Q = m mod 2.

In a block of size n the first n−1 coordinates are free, with the last their parity. The half-size of the subset as an integer polynomial begins with the sum of the free coordinates minus their pair products. The coefficient of degree j≥2 is (−2)^(j−1)/2. Thus Q has nonsingular polar given blockwise by the matrix with diagonal zero and every off-diagonal entry one. Each of these even-dimensional matrices is its own inverse. Further,

    2m−3 ≡ (−1)^m + 4B   modulo 8.

The left side has coefficients of degree at least four divisible by eight. The integer sign on the right contributes four times the divided square of the polar in degree four and zero at larger degrees modulo eight. Thus B has precisely the asserted fourth part. The weights follow directly by counting even subsets by size.

## Signed comparison

For the sign r of any quadratic having this polar and its dual sign s, define

    D(a) = s(a) Σₓ B(x) r(x) (−1)^(a·x),      Σₓ r(x)(−1)^(a·x) = 32s(a).

For fixed r the transformation is invertible. Suppose the observed and target words have signed transforms D and D₀ in their respective coordinates, and D(b+La)=D₀(a) for all a, where L takes the target inverse polar to the observed inverse polar isometrically. Then the words are affinely equivalent.

Indeed put M equal to the inverse transpose of L. This is an isometry on the original spaces. Choose h so that the observed sign evaluated at Mx+h equals the target sign times the character of slope Mᵗb, up to a constant sign. This is possible since the two quadratics have the same polar after the linear substitution, and translation gives every slope by nonsingularity. In the transform at b+La, substituting Mx+h gives the desired target character of slope a. The constant sign and the character at h cancel against identical factors from the dual sign. Thus the observed word evaluated at Mx+h has target signed transform D₀ and equals the target word.

## Finite check

The [program](check_form10.cpp) repeats the enumeration of [the first weights](quartic10.md), reducing the upper limit for the sum of the four section weights to 264. For each record of weight 260 or 264 it computes D in standard paired coordinates. The four signed section sums are placed at the corresponding frequencies of the last pair. A separate calculation computes both target transforms directly by Walsh transforms on 1024 entries.

The unique maximum of D is 80 or 92, respectively. Use its position b as origin. To find a basis, take the thirteen positions of value −88 or −72 in the first case, and −84 or −68 in the second. Group the resulting difference vectors from b by nonzero pairing with the first member of a group. Order groups by decreasing size and omit the last vector of each. The program checks the three sizes, the complete pairing matrix on the ten selected columns, and all 1024 equalities D(b+La)=D₀(a). The pairing matrix is nonsingular, so the columns define an invertible isometry L. Thus no assumption about the grouping method or about uniqueness of a histogram is needed.

All 545988 records at weight 260 and all 906120 at weight 264 pass. The previous [section argument](quartic10.md) gives completeness. This classifies J at weights 520 and 528 on eleven bits since J then ignores the radical direction.

## An integer lift

In the rank-ten normalization write r for the sign of T, and χ=r(−1)^m, a signed character. Then

    χ Z = d + 8P,      d = 2m−3,
    χ X ≡ χ − d + 4(F+J)   modulo 8.

Here P is integer valued, with P modulo two of degree at most four. Indeed the coefficients of degree five or higher in χ Z are divisible by sixteen and the same holds for d by the integer expansion above. The normalized Fourier transform of d is supported at fourteen positions with magnitudes 1/2. Expand each subset size as half the block size minus half a sum of coordinate characters, noting that all thirteen characters are distinct. At B=0 we have d=(−1)^m except at the single empty triple in the first row, where d=−7. Thus away from that exception the parity cost on J=0 is the weight of P modulo two there, using the [usual parity charges](const960.md).
