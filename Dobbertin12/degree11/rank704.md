# A derivative bound eliminating 202 nine-coordinate classes

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Of the 221 nine-coordinate boundary and high-section classes at 704, this argument excludes **135 boundary classes and 67 high-section classes**. The [other 19](exceptional704.md) have a seven-space where the cubic part vanishes. The exclusion below uses ranks, binary linear algebra and scalar bounds, with no phase-orbit enumeration.

## Uniform distance from quadratics

On an n-space let A be a cubic part and r(h) the polar rank of its contraction by h. Every word f with this top satisfies

    (2^n−2 wt f)² = Σ_h Σ_x (−1)^(f(x)+f(x+h)) ≤ Σ_h 2^(n−r(h)/2).

Indeed each inner sum is quadratic. This bounds the distance of **every** completion to affine functions. Round weights up to multiples of four at n=8 and to the original weight modulo eight at n=9. The latter is valid since changing a quadratic or lower term preserves the sign sum modulo 16. In the sign expansion only three disjoint triples can cover nine coordinates with three factors, and fewer factors give multiples of 16 after summation.

Apply the bound on the nine-bit quotient x and on each hyperplane direction with normal a. For h in that direction the restricted rank drops by two exactly when a is in the image of the contraction. Indeed quotient by its radical. A hyperplane containing the radical cuts the symplectic quotient by one dimension, and otherwise maps onto it. Write μ and k(a) for the respective weight floors. Check whether A vanishes on a seven-space by testing exterior multiplication of each hyperplane restriction by linear forms for injectivity. A nonzero kernel element means divisibility by that linear form, equivalent to vanishing on its kernel.

The [transcript](rank704_checks.txt) gives tag, μ, minimum k, number of hyperplane directions with a noninjective test, least sum of k over a line a,b,a+b, and the full autocorrelation bound. At each of the 202 rows with no such direction,

    μ≥160,     min k≥56,     min (k(a)+k(b)+k(a+b))≥176,     A^[2]≠0.

Run `bash verify_rank704.sh` for [ranks](rank704.cpp) and [scalar checks](check_rank704.py), and the [six-flat test](flat704.md) for the small derivatives used below.

## Defects and the three phase types

Use the [defects](phase576.md) with D=d₀ even, b the inactive weight of B and c=wt C. Here the quotient T has weight 176. Thus

    D≥309+3b/4,     e=4d₁=3c+4z₁,     144≤e≤1920−4D≤680.

For the upper bound use the [spectral inequalities](../spectral/cubic.md). In the two full-coupling cases below all phase magnitudes in units of 32 are integers xᵢ. Their sum of squares is 4096. The third divided power vanishes by divisibility of the nine-bit sign sum 160 by 16. Thus the number of odd entries is 0, 1024 or 2048. In the latter two cases use e≤1664−7D/2≤579. For D≤512 this is also at most 1920−4D, and larger D is impossible. In the all-even case a selected entry loses xᵢ²/2−xᵢ from the bound 1920−4D. In the other two cases the loss from 1664−7D/2 is at least (max(0,xᵢ−2)²−(xᵢ mod 2))/4. These follow directly by subtracting the actual contribution from each spectral inequality. An unselected entry has at least the same loss.

Write z,t for the two periods of T. Up to affine terms either the phase q ignores at least one of them, or it has a split pair q=p(x)+zt after shearing, or q=p(x)+zλ(x)+tν(x) with independent linear slopes. A phase with a period has transform on at most 1024 positions and hence e≤1920−4D by Cauchy–Schwarz. Two periods give at most 512 positions and e<144. In either full case the transform is divisible by 32 by summing the pair first. This gives twice nine-bit sums divisible by 16 or four times seven-bit sums divisible by eight.

Use the [integer lift](b21_672.md). B and C are respectively the second digits of the monomial sums of T,q plus corrections of degree at most four with equal fourth parts. In particular Q, the coefficient of zt in B, has degree at most two. It costs at least wt(Q on T=0) in b. If nonzero, the distance floor gives

    b ≥ (wt Q+μ−176)/2 ≥56.

## One unused direction

Suppose q=p(x)+tλ(x) with λ nonzero. On the ten-bit quotient by z set J=Δ_z B and F=Δ_z C. Both are cubic or lower with quadratic or lower difference. The [paired moment](common704.md), valid without bentness on the quotient, gives

    5048−30b−9e ≥ wt(J on T=0)+9 wt(1+J on T=1)
                 ≥ 9 wt(T+J)−8b.

Thus wt F≤c<192. If nonzero its weight is 128 by the cubic gap. Then wt(T+J)≥2μ−128≥192 by restricting T+J+F to the two t levels. But 27·128+9·192>5048. If F=0 then wt(T+J)≥320, giving c≤80. Now C ignores z, and on this quotient its t slope has fourth part λ∧A. The sum of the slope on the two parallel λ levels, identifying them by translation, has cubic part A restricted to their direction. Its weight is at least k(λ). Therefore c≥2k(λ)≥112, impossible.

## Split pair

For q=p+zt the zt coefficient R of C is p+Q up to affine terms by the lift. Thus c≥wt R≥160. A nine-bit magnitude x=|hat p|/16, using signs, occurs four times in the phase in units of 32. Here x≤12 by μ.

If Q has weight at least 192 then b≥88 so e≤416<480. A nonzero lighter Q is the indicator of a seven-flat. The sign of Q times a character has four normalized Walsh coefficients of magnitude 1/2. Therefore

    3c ≥ 768−12 Σ xᵢ

over four nine-bit positions. At b≥56 the even-entry cap is at most 512. Combining the fourfold losses with the last lower bound requires a cap at least the minimum over even x of 768−48x+16(x²/2−x), which is 640. With odd entries the cap is at most 432, already too small.

When Q=0 take x at the character in R. Then wt R≥256−8x. With odd entries the necessary inequality 768−24x+max(0,x−2)²−(x mod 2)≤579 fails for every integer x from 0 to 12. With all entries even we need

    768−24x+4(x²/2−x) ≤ 1920−4D ≤680.

Only x=6,8 work and both cost 672. Thus D≤312, b≤4 and c−wt R≤2.

Write each correction as a polynomial in z,t. Each of the two single-bit coefficients of B is cubic or lower, costing at most b/2 on zeros of T since Q=0. By the [small cubic test](flat704.md) each is zero or T. The corresponding coefficient of C differs by at most a quadratic since the split pair contributes only to the mixed term in the second digit. Outside R each such slope costs two whenever nonzero, so has weight at most one there. Add R if necessary to make it quadratic or lower. Any nonzero result has weight at least 128, so its sum with R has weight at most wt R−128+2<160, impossible. Both slopes of C are therefore multiples of R by constants.

Translate z,t by constants to remove both slopes. Now C=C₀+ztR. Every point of C₀ contributes at least two beyond the baseline wt R, yet its sixth part A^[2] is nonzero, requiring at least eight points. This excludes the split pair.

## Two independent slopes

For q=p+zλ+tν write L=span(λ,ν). Now R=Q+λν up to affine terms. For a nonzero direction h of the pair let a=h₁λ+h₂ν. The slope Fₕ of C evaluated from the origin of the pair has degree at most four on x, with fourth part a∧A. Indeed the mixed term R contributes only degree at most two to this slope. Wherever R vanishes the fiber is affine. The three slopes there contribute either zero or two ones in total, at most the weight of that fiber.

For Q=0 apply the [small cubic and peak comparison](flat704.md). Otherwise b≥56 gives D≥352 and c≤170. If R=0, take the difference of Fₕ on the two a levels, identifying by a translation. Its cubic part is A restricted to the hyperplane direction. Hence wt Fₕ≥k(a), and summing gives c≥176.

The only other possible R is a seven-flat indicator. Its normal plane M differs from L, since equality would make Q affine and nonzero, of weight at least 256. The odd fibers cost at least 128. Consider any pair of the three even levels of M. Their union has one nonzero normal u in M. For each a distinct from u restrict Fₕ to this union and difference across the a levels within it. The resulting seven-bit word has nonzero cubic part by the no-vanishing test. This costs at least 16 in the sum of the two slope weights on the pair. The three pairs have different normals u, so at least eight of the nine comparisons apply. Each even level was counted twice. Therefore c≥128+8·16/2=192, impossible.
