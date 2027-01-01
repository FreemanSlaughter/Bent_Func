# The two remaining phase records of P10

**P10 is excluded.** In the [zero nine-flat calculation](pencil672.md), two records remain with quadratic mask and coupling covector (830736384,16) and (4320397312,17). A weighted count on seventeen eight-flats excludes both. We also give a separate test of compatibility of cubic coefficients in the case that stopped the earlier fourth-part comparison.

## An integer certificate

Use the [phase notation](phase576.md). The absolute phase spectrum is 1024 copies of 64 and 1024 zeros in each case. Thus the even parameter D satisfies

    b ≤ floor(4(D−295)/3),     e ≤ 1920−4D.

By the [nine-flat test](pencil672.md) the inactive weight A on the zero nine-flat is at least 32. Indeed A=0 would give c≥256, and every nonzero quartic there has weight at least 32. Hence D≥320.

Use the zero-based row numbers of the [cut enumeration](corecuts672.cpp) on the ten-bit model P10 in [pencil672.py](pencil672.py). There are 570 rows. Assign weights to seventeen of them as follows, with the others zero.

    row   19 126 127 512 513 518 519 525 531 538 545 548 550 557 561 563 566
    p      2   7   7   3   1   3   1   2   2   2   2   4   4   2   2   2   2

The maximum weighted multiplicity of a point is 16. On each cut all eight phase polars have rank six. On row 512 the [pair comparison](high640.md) gives e≥528. Thus D runs from 320 to 348 in steps of two. For each cap 1920−4D let y be the seventeen lower bounds on the inactive weights given by the [rank-six comparison](last624e.md), without any coupled-direction improvement. Necessarily p·y ≤ 16b. For both masks the excess over sixteen times the upper bound on b is, in order,

    496, 448, 416, 368, 320, 288, 240, 192, 160, 240, 192, 160, 112, 64, 32.

All are positive. This proves the exclusion and leaves 16 classes with a zero nine-flat.

## A separate test at A=32

Let K be the fourth part of the weight-32 section. In the notation of the [volume search](pencil672.md) the four odd sections Cᵢ have fourth parts Fᵢ=K+Γ(Pᵢ), and each has weight at least 48. Each mask has 31 candidate volumes K in the triple intersections. Sixteen pass the individual costs and inactive sixth-part test. For every one of these, the inactive cost outside the zero label is at least eight. Since b+c≤246 this gives c≤206, so every section has weight below 64.

For every one of the resulting Fᵢ the kernel of exterior multiplication on linear forms has dimension two, and the contraction map has rank six. By [Kasami–Tokura](cubicfactor.md), the only possible word of weight below 64 with these invariants is of weight 48, a product of two affine factors and a rank-four quadratic on their common support. Indeed the two-pair quotient gives this type. The larger quadratic ranks have larger support dimension for the top, the sum of two disjoint k-fold products for k≥3 has at most one remaining factor, and a single volume has four factors.

Take a basis a,b of the kernel and solve a∧b∧Q=Fᵢ for a quadratic Q. Use as a reference the cubic part of the Boolean product abQ. Include as corrections every contraction of Fᵢ and every cubic top of abℓ for ℓ linear. Indeed a translation brings the two affine factors to their linear levels and changes the cubic part by a contraction. The quadratic on their common support then has the prescribed polar since exterior multiplication by a∧b is injective on the quotient by these forms. Its difference from the reference restriction is affine. The checker allows every such difference, even if the resulting word has the wrong weight.

Finally, the xor of the four cubic parts is prescribed. In Y₁=(−1)^q+4C modulo eight the integer coefficients of order five vanish modulo eight. Summing the four restrictions kills the contributions of degree at most four to the cubic part modulo two after division by four in the fifth difference. Equivalently, take the alternating difference in the two labels and the three cubic coordinates. The sign contributes the products of distinct monomials in the four quadratic phase restrictions. The linear term of the sign expansion contributes no cubic on a section. Affine changes of the phase leave the fifth part unchanged. For all sixteen choices the prescribed sum lies outside the sum of the four affine spaces. This check concerns A=32 only.

Run `bash verify_p10_672.sh` with NumPy 2 and GNU C++17. It checks [the weighted certificate](check_p10_672.py) first, then the cubic calculation.
