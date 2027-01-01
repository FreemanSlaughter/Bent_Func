# Sixteen ten-bit quartics at weight 288

Let B have degree four and weight 288 on ten bits, with fourth part the divided square Γ(Q) of a nonsingular alternating form Q. There are **exactly sixteen affine classes**. In [the representative list](model288.hpp) the quadratic is the sum of the five adjacent pairs, and the quartic is the sum of all products of two whole pairs plus the indicated monomials. Each mask selects the variables of one monomial starting with bit zero, and a zero terminates the list.

## A light nonsingular eight-flat

We show that a restriction to some eight-flat with nonsingular polar has weight at most 62. As in [the cutoff at 284](cut284.md), if this fails, each such eight-flat has weight at least 66, congruent to two modulo four. Every hyperplane splits into two such flats, so it has weight divisible by four between 132 and 156. Let H be the unnormalized transform of B as an indicator. On nonzero arguments H is divisible by eight and has magnitude at most 24.

Suppose no magnitude 24 occurs. Write F=H/8. By Parseval

    Σ_{a≠0} F(a)² = 288·736/64 = 3312.

The set S of nonzero arguments with F odd has size at most (4092−3312)/3=260. For normals a,b pairing to one under the inverse polar, the flat where both vanish has weight

    72+2(F(a)+F(b)+F(a+b)) ≡ 2 mod 4.

Choose two distinct orthogonal nonzero a,c outside S, possible since each orthogonal hyperplane contains 512 points. Of the 512 b pairing to one with a, exactly 256 belong to S by pairing b and b+a. Of the 256 b pairing to zero with a and to one with c, another 128 belong to S by pairing b and b+c. This is impossible.

Hence choose |H(a)|=24. Write vₐ for the vector representing a under Q. The lighter hyperplane P has weight 132. Splitting by any b with b(vₐ)=1 gives equal parts, so by Fourier inversion B on P is constant along vₐ. On the quotient we obtain an eight-bit quartic or lower word of weight 66. Its nonconstant indicator coefficients have the form

    ±(H(b)+εH(b+a))/4,

where ε is the value on P of the a character and b is orthogonal to a, independent of it. Their magnitudes are at most 12 and are two modulo four by evenness of weights on seven-flats. Therefore the maximum is at most ten and must reach ten by 66·190>255·6². At equality the original magnitudes are 24 and 16. Choose b from that pair with magnitude 24. Its lighter hyperplane intersects P in weight 56 since the signs of H(b) and εH(b+a) agree.

On the intersection B ignores both vₐ and v_b by the preceding argument applied to each parent hyperplane. They are tangent to the intersection by orthogonality. The six-bit quotient has weight 14 and degree at most four since it is a restriction to an affine complement. Its nonconstant indicator coefficients are signed sums of four nonconstant H values divided by sixteen, the arguments forming a coset of the span of a,b. Each magnitude is at most six. Equality would require four magnitudes 24 and alignment of all signs. The two terms indexed by c and c+a alone would then give magnitude twelve on the eight-bit quotient of P, impossible. Thus every magnitude is less than six and two modulo four by evenness of weights on five-flats. This contradicts 14·50>63·2².

## Enumeration and additional symmetries

Use the [four-section enumeration](quartic10.md), [eight-bit section cache](form280.md) and [signed matching test](form284.md) with total 288. These cover 21891 parameter sets by 16 full scans. Within one scan let l be the smallest weight. List all sections through (288−2l)/2. The first three sections in nondecreasing weight order must lie in this list. Each first section weighs at most 62, the second satisfies w₁+3w₂≤288 and the third w₁+w₂+2w₃≤288. As before the polar of the fourth section is forced and all 512 affine options are tested.

The [checker](check_form288.cpp) adds a further reduction. For each first section f try all affine maps x↦x+Q₈(x,v)v+s for nonzero v and any translation s. Keep maps preserving f on all 256 points. They preserve the eight-bit alternating form Q₈. Applying a retained map to every section preserves the prescribed ten-bit fourth part. It permutes the section list since every section differs from f by a quadratic or lower word.

Encode the difference from f by 28 quadratic, eight linear and one constant coefficient. Substitution acts linearly on these 37 bits. The program computes its columns by differences of the substituted monomials at the origin. Take all second sections up to the orbits of the retained maps. Among maps fixing the chosen second section, discard a third section if one such map gives a strictly smaller encoding. This leaves at least a minimum of each orbit and uses no assumption of transitivity. All ties in the weights of the first three sections are allowed.

For each resulting ten-bit word, use [signed inversion](form10.md) to compare its signed transform D with the representatives. The invariant Σ(D⁴+D³) distinguishes all sixteen by direct evaluation. As [the fourth part determines Q](form276.md), this also distinguishes them under arbitrary affine equivalence. To certify membership, the program additionally matches all 1024 signed entries under an affine map preserving every basis pairing, exactly as at 284. It finds 87632 records including repetitions. Compile with GNU C++17, optimization and assertions enabled beside check_quartic8.cpp and model288.hpp.
