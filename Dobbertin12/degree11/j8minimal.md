# Balanced varying rank eight at 560 with V=0 and wt P=184

In the [rank-eight model](rank8_560.md) write x for the eight bits, y for the pair, Q=y₁y₂, L=σ₂(x), b=1+σ₃(x)+σ₄(x), B=b+LQ. Use T=q+z with q=L+Q+η and M=Δ_z F=L+φ, for affine η and affine φ depending only on x. Use the X correction P=(v−2+4M)/8 modulo two and the two corrections V of the sparse Z lift as in [the model checker](j8base.py). We exclude **V=0 and wt P=184 together**.

## P and the active correction

Write λ=η+φ. The sum-channel congruence gives P=b+Lλ modulo quadratics. Indeed v≡2−4M+8P and Z₀+Z₁≡−4(−1)^η S modulo sixteen, with S≡L−2b modulo four. Their sum has no coefficients of order three or more modulo sixteen.

Every y section of P weighs 46 by the [eight-bit table](quartic8.md), and all four sections have the same cubic part, hence coincide. Thus λ depends only on x. Choose h and a bit s such that λ=L(x)+L(x+h)+s. Then

    P=b(x+h),   q=L(x+h)+s+Q+φ.

This follows since the derivative of the top of b gives the product of the polar of L and its contraction by h, so b(x+h) has the required cubic part. Use again uniqueness at weight 46. By negating X, which adds T to F and preserves the corrections below, we can take φ linear.

Write D=F₀+qM, U=D+P and π=(a−2(−1)^(D+M))/8 modulo two, with a the active X value. Since F₀+B is quadratic or lower, U+φQ is quadratic or lower. Thus U on fixed y has a common polar g. Put π′=π+PU. On each y section we claim

    π′ = [x=h] + Γ(g)  modulo cubics in x.                           (1)

As in the [modulo-sixteen comparison](bal544.md), put H=F₀+B and E=(G₀−1+4B)/8 modulo two, with G₀ the lifted c₀. Then

    π=E+(B+q)H+Γ(pol H)+(1+q)(P+MF₀)   modulo cubics.

The formula remains true with the polar and the congruence taken on a fixed y section. Substitute H=H₀+U with H₀=B+P+qM. For U=0 the [checker](check_j8minimal.py) compares the formula with [x=h] in orders at least four, trying both Q values, both s and all h and φ up to simultaneous permutations of eight coordinates. Only the weights of h, of the mask of φ and of their intersection matter for this enumeration. For general U the additional terms of π′ are Γ(g) and the product of U with

    B+q+H₀+(1+q)M+P = q+M,

which is affine. This proves (1).

## Punctured weights

Use the integer channel bounds from [the shared checker](j8base.py) and the extra two inequalities

    |Σ (6−16P)v′|≤51200,   |Σ (1−2P)u′|≤18112,

where u′=(−1)^M u and v′=(−1)^M v. Indeed (−1)^L v′ and (−1)^Q u′ are respectively the X sum and difference channels up to signed characters. The two bounds are the absolute Walsh sums on ten bits of the relevant multipliers, unchanged by translating x since L is quadratic. The [certificates](j8minimal.json) give wt π outside P at most eleven.

Translate x so that h=0, making P=b. At least one of the four rows of π′+[x=0] then has at most two ones outside b. On eight bits this word is quartic or lower and is orthogonal to every monomial of degree at most three. The checker forms the columns of those evaluations. The 46 columns on b have rank 45 and sum to zero. The remaining 210 columns have distinct nonzero images modulo their span. Thus the chosen row is zero or b.

Every other row differs from that one by a cubic or lower word by (1). A nonzero such word has at least sixteen ones outside b. Indeed b consists of the vectors of weights zero through two, seven and eight. Identify the space with nine bits modulo the all-ones vector, by appending a zero as ninth bit. Thus b consists of zero, the nine singleton classes and the 36 pair classes. A hyperplane and a five-flat meet it in at most 30 and 16 positions respectively. To check these numbers the verifier assigns nine labels in dimensions one and three respectively, spanning the label space and summing to zero, up to permutation. For each assignment it counts the multiplicities of zero, the nine labels and their 36 pairwise sums together. By [Kasami–Tokura](cubicfactor.md), below 64 the cubic word is a five-flat, a sum of two such flats of weight 56, or a word of weight at least 48 contained in a hyperplane. At 64 or higher at least 18 points lie outside b. This proves the lower bound.

Consequently for a constant j we have

    π = [x=0]+P(U+j).

The integer checker imposes zero outside P and weight four for π+P(U+j). It excludes j=1 and gives 228≤wt U≤315 for j=0.

## The last 628 records

Now Γ(g)=0 by (1), so g has rank at most two. If its rank is two, each section of U has weight 64,128 or 192, hence all have weight 64 by the upper bound 315. Each indicates a coset described by the same two independent covectors. If g vanishes, the total weight forces either a single constant-one section or two nonconstant affine sections with the others zero.

Permute the nine coordinates above and the four y values independently. The first permutations preserve b and L, as L takes the same value on complementary weights j and 9−j. The latter permutations are affine and thus change Q by at most an affine word. It suffices that these transformations preserve the counts and spectral absolute sums used below. Every covector on the eight bits is an even mask on nine coordinates. For a plane of covectors, choose two masks with the two smallest weights among the three nonzero masks. Their two weights and intersection size determine the ordered pair up to permutation. The verifier generates these pairs, using one zero mask in the one-dimensional case. For rank two try every multiset of four coset labels. In the affine case try each unordered pair of distinct slopes in the plane or the common slope of a line, with both constants free. This produces 628 records, counting repetitions.

Classify the X positions by (D,π,P). Of the 24 histograms the local comparisons with the prescribed counts exclude eighteen. The remaining 26 records in six histograms also use, for integer masks A constant on the eight classes and θ nonnegative,

    Σ(Au′+θc) ≤ Σ max(|hat((−1)^Q A)|,32θ),
    Σ Av′ ≤ Σ |hat((−1)^L A)|.

The first follows by the disjoint spectra in the difference channel and the flat spectrum of the rank-ten sign of q. The second uses the sum channel alone. The permitted character shifts thus leave the bounds unchanged. Integer verification excludes every record. Run check_j8minimal.py with j8minimal.json and j8base.py beside it.
