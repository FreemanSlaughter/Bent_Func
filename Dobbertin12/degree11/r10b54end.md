# The last pair of total half-rank at least nine

For balanced T we exclude (i,j)=(5,4) at every auxiliary weight. Together with [the opposite pair](r10b45.md) and the biased results this gives **i+j≤8 in all cases**.

We continue the [preliminary bounds](r10b54.md), with exactly the same local states and notation. On X define

    H=(−1)^m(x+y),      K=(−1)^(m+q)(y−x),
    U=(H−2)/8 mod 2,    V=(K−2)/8 mod 2.

In particular V=f+U+qm. The fourth parts of U,V are the divided squares of the polars of m and m+q, respectively, of ranks ten and eight. We already know

    wt U≥260,   wt V in {184,216},   wt U+wt V<480.

The next two bits, taken modulo two after integer division, are

    A=(H−2+8U)/16,       B=(K−2+8V)/16.

## A sparse correction

The integer coefficients of x+y and y−x of order at least five are divisible by 32. This follows by taking a difference on the radical or adding twice one slice as in [the two-channel argument](r10pairs.md). A signed character multiplying either word preserves this divisibility, since it only shifts the underlying Fourier support.

The word A has degree eight with top the fourth exterior divided power of the polar of m. Indeed modulo 32 the integer x+y equals

    2(−1)^m − 8(−1)^m U + 16 A.

The first term contributes nothing above order six. The second term equals −8U+16mU, whose degree-eight part comes from lifting the XOR of the quartic terms of U modulo four. In paired coordinates the contribution counts decompositions of four whole pairs into two groups of two, hence is odd after division by 16. There are no higher terms. Thus **wt A≥12** by the affine moment argument in [the constant-one proof](genone.md). Explicitly, the Gram matrix on affine monomials has rank ten, its constant evaluation row giving a nonzero vector in the radical.

For any quadratic m₀ with the same polar as m let r=(−1)^m₀. If an integer d has coefficients of order at least five divisible by sixteen and d≡r(1−4U) modulo eight, put

    E=(r(1−4U)−d)/8 mod 2.

Then A+E has degree at most four. Indeed it equals the reduction of

    ((−1)^(m+m₀)(x+y)−2d)/16.

This works equally with B,V,m+q,y−x in place of A,U,m,x+y. In using these identities arbitrary simultaneous affine changes of the ten coordinates are permitted, with the new affine terms included in the quadratic signs.

## Removing the first two weights of U

At wt U=260 or 264 use the [two normal forms](form10.md). Write n for their displayed integer m, and take m₀=n modulo two, d=2n−3. The function d has normalized spectral absolute sum seven, and twice d has the asserted order divisibilities, by expanding each coordinate of the even subsets as a half constant minus half a character. The values of rd are as follows, obtained by binomial counting.

| wt U | 1 on U=0 | −7 on U=0 | −3 on U=1 | 5 on U=1 |
|---:|---:|---:|---:|---:|
|260|763|1|233|27|
|264|760|0|236|28|

Thus wt E=28, so wt A≥28 by the quartic minimum distance 64. The normalized Fourier coefficients of x+y have magnitude at most one, giving Σ Hrd≤7168. Since H≤34 and H≥−22 on U=1 by the residue modulo sixteen, the table implies

    Σ H(1−4U) ≤ 7168+8(34+27·22) = 12192.

The first integer inequality below forces a strictly larger value. Thus wt U≥268, and wt V=184.

## Four equal sections

Put O=wt(B on V=0) and I=wt(B on V=1). The remaining five integer inequalities below give

    O≤21,    4<I<180,    and if O≥20 then 48<I<136.

Since V has weight 184 it consists of four identical copies of the [symmetric eight-bit minimum](sym1024.md) by the [small-section argument](r10b45.md). Write V₀=1+σ₃+σ₄ on the eight free coordinates. Each copy has support on Hamming layers 0,1,2,7,8. In these coordinates the polar of m+q is that of σ₂, so use the second version of the sparse correction with n=⌈wt(x₈)/2⌉−1, m₀=n modulo two and d=2n−3. By checking the nine possible weights one gets

    B = R + indicator[x₈=0],    deg R≤4.

All four sections of R are equal. To see this, any difference of two sections is cubic or lower, and a nonzero such difference D satisfies

    2 wt(D outside V₀)=wt D + wt(D+V₀) −46 ≥ wt D ≥32,

by the eight-bit quartic minimum. If two disjoint pairs have distinct members they cost at least 32 outside points in total. The only remaining nonconstant pattern has three equal sections and one different. Their binary sum is then a nonzero quadratic or lower word, of weight at least 64, which again costs at least 32 outside points. Both contradict O≤21.

On the common section, R therefore has at most five outside points. The [checker](check_r10b54end.py) proves that only zero or five are possible. With zero, R is zero or V₀, giving I=4 or 180. With five, after toggling the origin there are exactly ten or 36 ones on V₀. Then O=20 and I=40 or 144. Both alternatives contradict the bounds.

For this short comparison write the 163 monomial evaluation vectors through degree four on eight bits, arranging the 46 inside points first. Binary elimination from the most significant bit leaves a single basis vector supported inside, the indicator of V₀. Reduce each outside unit vector by the outside pivots and retain its outside syndrome and inside correction. Distinct outside pairs have distinct nonzero syndrome sums, and no singleton syndrome is a pair sum. Thus no outside word of weights one through four belongs to the projection. To get all weight-five choices match triples with pairs by syndrome. The inside corrections add to one possible filling, with its complement the only other. The program checks all resulting weights after toggling the origin.

## Integer certificates

For each of the 27 simultaneous form records, let a,b,c,d be the four Gram floors in [the preliminary comparison](r10b54.md). Use the following list of upper bounds on sums, each term restricted to its stated side except the two Parseval rows. The checker uses x,y,f,g,m,u on each side and v=f+u+qm in binary arithmetic.

| Local term | Upper bound |
|---|---:|
| (x+y)², (x−y)² | each 1024² |
| X count, Z count | each 1024 |
| −[q=x=0] on X | −1 |
| −u on X, −v on X, −v on Z | −260,−184,−184 |
| −(f+qm mod 2) on X | −d |
| −m on Z | −496 |
| −f,−u,−(f+u mod 2) on Z with m=0 | −a,−b,−c |
| 32(−1)^q(x−y)−(x−y)² on Z | 0 |

These are precisely the earlier Parseval, origin, degree and occupied frequency bounds. For the first comparison append −A with bound −28. For the others append −U,−A with bounds −268,−12 and, in the last two, minus the outside count with bound −20. The objectives in order are H(1−4U), −O, I, −I, I, −I, with count objectives interpreted by their local indicators.

For each certificate the checker adds its positive scale times the objective to the given combination of local terms and verifies pointwise nonnegativity. Negative multipliers occur only on equalities. The negative combination of the upper bounds divided by the scale therefore gives a lower bound on the summed objective. The checker tests all six strict comparisons by integer multiplication. Run with Python 3.10 or later alongside check_r10pairs.py.
