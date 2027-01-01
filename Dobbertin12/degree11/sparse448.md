# Sparse lifts for low-weight label words at 544

Use the [switched coordinates](switch544.md) with v≠0, u=448, so q=Q+M and M=L+ℓ with ℓ=β(e)+v·y. Suppose

    F₀ = A + LQ + c(e) + Mφ(e),

where φ is affine and c has weight **one, three or five**. Then the branch is impossible for either n. There is no assumption on H,V,D or K. We use the [sparse comparison at 532](switch.md) with a choice of several lifts in the weight-five case.

## Choosing the lifts

Let E be the support of c and write p for the sum of its points over the binary field. Let c₀ denote the indicator of p, and write a=p+1111, so c₀(e)=δ(e+a). Since F₀+B is quadratic or lower, c+δ+Lφ is quadratic or lower as well. Also c+c₀ is quadratic or lower, since its support has even size and zero vector sum. Thus φ differs from L(e+a)+L(e) by a constant. Indeed the cubic part of δ(e+a)+δ(e) is the contraction of the four-variable volume by a, equal to the cubic part of L(e)(L(e+a)+L(e)) by expansion. Multiplication by the nonsingular quadratic part of L is injective from linear to cubic parts.

Use σ=(−1)^z, χ=(−1)^ℓ, d=2⌈wt y/2⌉−3, and S=L−2δ over the integers. For a word h which is either zero or the indicator of one point of E, take

    R = (2L−1)(1−4c+8h),
    X* = χ(1−d) + σ(−1)^φ (1+χR),         Z* = χ(d−2σS).

We have Z* congruent to Z modulo eight as before. The identity 1−d≡2Q+4A modulo eight gives χ(1−d)≡2Q+4A+4ℓQ. Also 1+χR≡2M+4c modulo eight. Since ℓ=L+M this proves X*≡2q+4(F₀+zM)≡X modulo eight.

Choose h so that at every frequency the normalized coefficients of X* and Z* are either both integral or both strictly half-integral. To see that this is possible, first use R₀=(2L−1)(1−4c₀) in place of R. The normalized spectra of 1−d and d on y have the same eight positions of magnitude 1/2, by the coordinate sign expansion. Moreover

    (−1)^φ R₀(e) = ±(2S(e+a)−1).

The six half coefficients of 2S are unchanged in magnitude and position by subtracting one, since its constant coefficient is 1/2. Thus multiplication by σχ supplies matching half coefficients as well. The remaining term σ(−1)^φ adds an integer coefficient.

The normalized e coefficients of R−R₀ are one fourth of the character sums of

    (2L−1)(c₀−c+2h).

They are either all integral or all strictly half-integral. Indeed the displayed word has even sum and its reduction modulo two has zero vector sum, so changing the character changes the sum by a multiple of four. If h=0 already gives integral coefficients, use it. Otherwise **any** singleton in E can serve as h, since each changes all sums by two modulo four.

## A low-weight obstruction

Let N=2048, and write X=X*+8P and Z=Z*+8V over the integers. At each frequency exactly one normalized coefficient of X,Z is nonzero, of magnitude 1/2. For the two normalized lift coefficients x,z one has

    x²+z² ≥ max(|x|,|z|)

by the common integrality type. Parseval therefore gives

    64 Σ(P²+V²) = ‖X−X*‖²+‖Z−Z*‖² ≥ ‖X‖²+‖Z‖² = 512N.

The two quotient parities together form a word of degree at most four in twelve bits, using the twelfth bit to select the half. Indeed the spectra of the individual differences have half-integral or integral coefficients, so their multilinear coefficients in orders at least five vanish modulo sixteen. For their sum, X*+Z* has integral normalized coefficients. The normalized coefficients of X+Z are ±1/2. At order four, each multilinear coefficient of X+Z is 16 times the sum of 128 such signed halves, an integer sum. Thus the sum of the differences vanishes in order four modulo sixteen as well. Both parity words have degree at most four and their sum degree at most three.

All absolute quotient values are at most three since |X*|≤10 and |Z*|≤5. Let w count odd values and b count absolute threes on the two halves together. Comparing the squares with four per entry gives 3w≤8b. If w=0 all entries have magnitude two by the square bound, impossible at a zero of X since |X*|<16. Thus w≥256 by minimum distance, and **b≥96**.

Absolute threes occur only on X and require |X*|≥6. The following are upper bounds per e label.

| Label | Points with magnitude at least six | Such points in any affine hyperplane of (y,z) |
|---|---:|---:|
| Outside E | 1 | 1 |
| In E with h=0 there | 17 | 17 |
| At the singleton h | 69 | 52 |

The [short integer checker](check_sparse448.py) runs over all 63 nonzero v and both offsets, with the three multipliers 1, −3 and 5. To match its signs, absorb 2L−1 into χ and change z by a constant on that label if necessary. The hyperplane test checks both levels of all 127 nonzero normals.

Consequently b≤69+4·17+11=148, so w≤394. By [Kasami–Tokura](../spectral/zero.md) the only possibilities are a minimum word of weight 256, supported on an affine 8-flat, and weight 384, supported inside an affine 10-flat. The latter requires b≥144. If the containing flat projects onto all 16 labels, at most 64 points lie on any one label, so b≤64+4·17+11=143. Otherwise at most eight labels occur and b≤69+4·17+3=140. Both fail.

## The affine 8-flat

Suppose first h=0. If at most eight labels occur, b≤5·17+3=88. If all occur, each has capacity 16 and b≤5·16+11=91. Thus the singleton choice of h was necessary.

For |E|≤3, a projection of the 8-flat onto at most two labels gives b≤69+17. At four labels the section at h has dimension six, so on the X half it lies inside an affine hyperplane of (y,z). Thus b≤52+2·17+1. At eight or sixteen labels one gets respectively b≤32+2·17+5 or b≤16+2·16+13. All are below 96.

Finally let |E|=5. For each j in E use h supported at j. Each resulting parity support must be an affine 8-flat. Relative to the unadjusted quotient word at h=0, the parity changes at precisely the 128 points of label j on the X half. Write w₀ for the weight of the unadjusted word and nⱼ for its X weight at label j. Then

    256 = w₀+128−2nⱼ.

The five nⱼ have a common value t. Hence 5t≤w₀=128+2t and t≤42. Each adjusted affine flat meets its own X label in 128−t>64 points. An intersection of affine flats has power-of-two size when nonempty, so the flat contains that entire X label. It has room for only one further coset of the same seven-dimensional direction. This gives b≤69+17<96, the final contradiction.

Run `python3 check_sparse448.py` with the standard library.
