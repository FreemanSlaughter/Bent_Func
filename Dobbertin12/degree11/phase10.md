# A forced symmetric translate in the quadratic phase of degree nine

Assume a balanced twelve-variable Boolean function has Walsh peak at most 72 and degree nine. This section treats the quadratic phase only. We reduce it to a splitting of the symmetric minimum on ten bits.

Use the [coupled obstruction](../spectral/coupled.md), [degree-nine reduction](../spectral/degree9.md) and [rank-two exclusion](../spectral/rank2.md). Thus Y=W/8 has parity the last coordinate. On the odd half the phase (Y₁−1)/2 modulo two has degree at most three since all coefficients of order four and higher in Y₁ are divisible by four. Under our hypothesis Y₁ agrees modulo four with the sign r of a quadratic of rank ten. Normalize to five paired products, with radical variable z. On the even half 4 divides Y₀. The words

    H₀=Y₀/4 mod 2,     H₁=(Y₁−r)/4 mod 2

have degree at most four and their fourth parts sum to the divided square of the polar. Write b,c for their weights, z₀,z₁ for the numbers of positions Y₀=0 and Y₁=r respectively. Use [the lower bound](../spectral/zero.md) and [the upper bound](../spectral/upper.md) giving 256≤c≤536. Both b,c are multiples of four by sign expansion.

## Second moment

Take K, δ, e and G₊,G₋ as in the rank-two exclusion. The two subscripts index the values of z, so that G=(9−rY₁)/4 lies in {0,1,2,3,4} and has parity H₁. Then

    L = G₊+G₋ = (4+Kδ)/8,   0≤δ≤2,   e=Σδ,
    3(b+c)/4+z₀+z₁ = 480−e/2,     28e≥768−c.

Here 4 divides e. Indeed the half-sum u₀ on the physical ten-flat supporting the transform of r is supported exactly where δ=1. Its transform is twice the sum of the corresponding even-half Y values, divisible by eight. Thus the sum of u₀ is even on every flat of codimension at most two, by the character expansion of the indicator. This gives even intersection with every quadratic support, including the negative set of each row of K. Hence Kδ≡e modulo four and the integrality of L proves the claim.

Let u count the positions where both G values are odd. Since g²=4g−3[g odd]−4[g=2] over the five possible values,

    4(512+4e)−3c−4z₁+2u ≤ ΣL² = 256+4e+16Σδ² ≤ 256+36e.

Substitution yields

    18e ≥ 3b−128+4z₀+2u.                                      (1)

Always z₀≥1. When b<256, Kasami–Tokura as used in the lower bound gives b=0,128,192,224,240. Then z₀ is at least 64,32,16,8,4 respectively. Indeed H₀ vanishes on a flat through zero of respective codimension at most 0,1,2,3,4. In the minimum case kill one affine factor. At the other three weights, after any common factors the normal form is a sum of j disjoint paired products or of two disjoint products of j coordinates, with j=2,3,4 respectively. Kill a common factor if zero at the origin. Otherwise the paired case uses a maximal singular space through the given singular point of the split quadric. For two products, either kill a factor in each or identify the two lists if all factors are one there. On this flat 1+Y₀/8 modulo two is the zero indicator, of degree at most five by the integer character expansion and nonzero at zero. Apply the minimum distance bound.

## Testing a translate

For shifts a put Jₐ=H₁+H₀(·+a) and let w be their least weight. Their mean weight is μ=b+c−bc/1024. Each has the top of the [ten-variable calculation](quartic10.md) on the quotient by z. The [integer check](check_phase10.py) first uses the preceding bounds, discarding u, to obtain w≤floor μ≤536, with floor μ=536 possible only for b=0. In each test e may be replaced by its largest permissible multiple of four, since all the tests ask for lower bounds on e.

If w<532, a minimizing word descends to a word B of weight w/2. On B the total of L is at least the intersection of Jₐ with H₁, of size (w+c−b)/2. In particular

    2w+4(c−b) ≤ Σ B Kδ ≤ p e + R,

where (w,p,R) is one of (464,12,0), (520,32,96), (528,44,96). The upper bounds use the positive tails of the signed transform in the ten-variable calculation, with δ≤2.

For w=532 take transverse sections of weights 232 and 300. Their difference has weight 256, so the second section has only 162 points outside the first B. This gives

    4(w+c−b)−8·162−4·232 ≤ 12e.

For w=536 we have H₀=0, c=536, e≤28. A transverse section of weight 232 would require 4·232≤12e, since L≥1 there. Independence of z would require 12·268≤44e+312, since L≥2 there. Otherwise take sections of weights 260 and 276 intersecting in 140 points. On the smaller section L is at least one plus the intersection indicator, requiring 4·260+8·140≤32e+96. All three inequalities fail.

## Independence of the radical

Write D for the difference in z. The shifts giving independence of Jₐ from z are exactly those matching DH₀ to DH₁ by translation. If either derivative is nonzero, this set is empty or a coset of the period group of a nonconstant word, since c≤536 excludes constant one for DH₁. Thus if 2μ<532+w then both derivatives vanish and (1) applies with 2u=c. Indeed otherwise at least half the shifts give weight at least 532.

After this test the surviving b<256 possibilities have b=192,224,240, w=464 and c<368. A common affine factor of H₀ would force H₁ on each of its two parallel hyperplanes to have the prescribed divided square in degree four. The polar has rank at least eight there. Four eight-flats on each hyperplane give c≥8·46, a contradiction. In the only remaining normal form b=240 the support of the translated H₀ lies in the union of two seven-flats. Each meets the minimizing Jₐ in at most 94 points. Indeed projection to the ten-space gives a six-flat counted twice or a seven-flat counted once. The [large frequency bound](quartic10.md) for B gives respective upper bounds 2(232+10·48+5·8)/16 and (232+6·48+8)/8. But (w+b−c)/2>188.

The integer check now leaves 183 pairs, all with w=464, c≤316, b+c≤604 and μ<532−68/8. Thus the period group of DH₁ has index at most four, since the minimizing shift matches the derivatives and every unmatched shift costs at least 532. If DH₁ is nonzero it therefore occupies exactly one affine eight-flat in the ten-space, by c≤316. On that flat the symmetric minimizing word has at most 2(232+3·48)/4=188 points by its Walsh spectrum. Off the flat it has at most b+c−512≤92 points, since each matched word uses 256 points over the flat. This contradicts w=464.

Hence both H₀,H₁ descend to ten bits. In particular b,c are divisible by eight, by the sign expansion on ten bits, and 2u=c in (1). This leaves 47 numerical pairs. After translating H₀ and changing affine coordinates, the resulting ten-bit words A,C satisfy

    A+C = 1+σ₃+σ₄,    wt A=b/2,    wt C=c/2.

Here σ denotes elementary symmetric functions on ten bits.

The exact ranges in the check are 256≤b≤336, 256≤c≤312 and 536≤b+c≤592. The [splitting obstruction](split10.md) excludes even the larger box of all integer pairs satisfying these three inequalities. This completes the quadratic-phase exclusion.
