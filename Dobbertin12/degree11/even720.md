# A necessary vanishing subspace for two periods

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** In the [degree-nine reduction](../spectral/cubic.md), suppose the residue T has weight w≥720 and is invariant under translations by a plane. On the nine-dimensional quotient its cubic part A must vanish on some seven-dimensional subspace.

Consequently **at weights 720, 752, 784, 816, 848, 880 and 912, T needs at least ten essential coordinates.** This eliminates all cases with two or more periods at these weights without classifying any residues or phases. At multiples of 32 the theorem still forces every such quotient to be quadratic or lower on the four translates of a seven-space.

To see the consequence, put s=w/4, the weight on the quotient. A sign sum on nine bits divided by eight has parity equal to the coefficient of the third divided power of A, by the [covering count](rank704.md). Thus if w is 16 modulo 32 the coefficient is one. Yet if A vanishes on a seven-space, each of its triples in adapted coordinates meets one of two specified coordinates and no three can be disjoint.

## The three distances

Suppose for contradiction there is no such seven-space. The following lower bounds apply to arbitrary additions of quadratic or lower terms, including affine changes of origin.

* The weight on nine bits is at least μ=128. It is at least 132 if w is 16 modulo 32.
* On any hyperplane of these nine bits the weight is at least 56.
* On any seven-flat it is at least 16.

Indeed the [Kasami–Tokura forms](cubicfactor.md) strictly below twice minimum weight in degree three have a linear factor in the cubic part or are sums of two disjoint triples. The former vanish in codimension one and the latter in codimension two. On eight bits the disjoint triples weigh 56. The nine-bit rounding uses the same parity as above. At weight 720 set μ=132 and otherwise use μ=128. Also w is a multiple of sixteen by the sign divisibility on nine bits.

Write the two periods as z,t. Use the [correction notation](phase576.md) with c the weight of C and b the weight of B where T vanishes. We have

    D ≥ 1+7s/4+3b/4,    4 divides D,    e≥3c.

Divisibility of D by four follows from the [support parity](family712.md). Even phase spectra are forced by the [uniform odd exclusion](common704.md#a-uniform-odd-spectrum-exclusion) since A has a nonzero radical. At w=720 the third divided power is nonzero, hence b≥4 by the [affine Gram bound](upper968.md), so D≥320. At all larger weights D≥324. The [spectral bounds](../spectral/cubic.md) give

    e ≤ 1792−7D/2,    c≤224.

Indeed for an even phase spectrum with zero parity weight, 1920−4D is stronger in this range.

## An unused period

Suppose the phase q ignores one period z after removing affine terms. Write q=p+tλ with p on the nine-bit quotient. The linear form λ is nonzero, since a phase ignoring both periods has Walsh support of size at most 512. By Parseval its absolute Walsh sum in units of 32 is then at most √(512·4096), which is less than 128+4D+144.

Apply the [paired moment](common704.md#the-moment-without-any-bentness-assumption) with U=Δ_z B and V=Δ_z C on the ten-bit quotient. The two are cubic or lower with difference quadratic or lower. With j the number of |Y₀|=2 entries and z₀ the number of zeros, the same computation gives

    17368−70s ≥ 22b+28c−wt V+9 wt(U+T)+12j+40(z₀−1).

Here the term from replacing D by 7s/4+3b/4+j/2+z₀ costs 20j, offset by at most 8j in the paired square estimate. The left side is 4768 at s=180 and at most 4488 thereafter. Since c≥wt V the only possible weights of V are 0 and 128. Moreover wt(U+T)≥2μ−wt V by restricting U+T+V at the two values of t.

If wt V=128, the right side at s=180 is at least 22·4+27·128+9·136=4768. Equality forces b=4, j=0 and z₀=1, giving D=319, impossible. At larger s the right side is at least 27·128+9·128=4608. If V=0 then C repeats on z. Its slope on t has fourth part λ∧A by the [lift identity](rank704.md). Differencing that slope across the two λ levels on the nine-bit quotient gives a word with cubic part A restricted to ker λ. Therefore c≥2·56, and even 28·112+9·256 exceeds 4768.

## A split quadratic pair

If the phase contains zt we can shear the two periods to put q=p+zt preserving T. Write Q and R for the zt coefficients of B and C. By the [split pair comparison](rank704.md#split-pair), R=p+Q up to an affine term and deg Q≤2. In particular c≥wt R≥μ. There is no odd spectrum by the [uniform odd exclusion](common704.md#a-uniform-odd-spectrum-exclusion). Since a split pair doubles all nine-bit Walsh magnitudes, the third divided power of A vanishes and w≥736. Thus the parity weight of the phase spectrum in units of 32 is either zero or at least 1024. Also

    b ≥ (wt Q+μ−s)/2

since each Q=1 fibre on a zero of T costs at least one. If Q has polar rank at least six then wt Q≥224, giving D≥388 and e≤368, impossible.

For polar rank 2k with k=0,1,2 use the normalized Walsh transform of the sign of Q times the affine correction. It has 4^k entries of magnitude 2^(−k). With x the corresponding magnitudes of the sign of p in units of 16, we have 3c≥768−24·2^(−k)Σx. Each x occurs four times in the full spectrum in units of 32. As in [the spectral loss estimate](rank704.md#defects-and-the-three-phase-types), charge each such group of four a loss L(x)=2x²−4x when parity weight is zero, or L(x)=max(0,x−2)²−(x mod 2) otherwise. The cap before this loss must be at least

    min_x (768 − 24·2^k x + 4^k L(x)),

with x even in the first case. The three minima are 672,640,576 in the first case and 576,528,416 in the second, by completing the square or trying 0≤x≤32. But the respective caps are 1920−4D and 1664−7D/2 with D at least 324,352,376 for k=0,1,2. The latter floors follow from wt Q≥128,192 for k=1,2 and the bound for b. Every minimum exceeds its cap.

## Two independent slopes

There remains q=p+zλ+tν with λ,ν independent. Write L for their span, Q and R for the mixed coefficients as before. Here R=Q+λν modulo affine terms, by the [two-slope calculation](rank704.md#two-independent-slopes). The bound b≥(wt Q+μ−s)/2 still holds.

If R is nonzero then **c≥192**. Indeed wt R≤224, and a positive quadratic weight is either 128 or at least 192. In the former case R indicates one level of a plane of normals M. The other three levels have affine C fibres. For each of the three nonzero pair directions the corresponding C slope on the core has fourth part a∧A, where a runs over the three nonzero forms in L. Take any two of the three affine-fibre levels, whose union is a hyperplane with normal u in M. For a≠u difference the slope across its two a levels there. The result has nonzero cubic part on seven coordinates, costing at least 16 points in the original slope. At least eight of the nine comparisons apply if M differs from L, each level being used twice. This gives c≥128+8·16/2=192. For M=L we have two cases. If Q is nonzero it is affine and has weight at least 256, giving D≥396, hence e≤406, which permits c≥128 only narrowly. In this case the six comparisons already give c≥128+6·16/2=176, impossible. If Q=0 use the [three-level argument](flat704.md#nonzero-restriction). The pair of cubic parts of the two slopes on each of the three levels is a fixed pair plus (λP,νP) with P the nonzero restriction of A to their common direction. Thus at least two levels have a nonzero cubic slope, each costing at least 2·16 beyond the odd fibres.

If R=0 then **c≥168**. Difference each slope across the two a levels on the whole core. Each costs at least 56 by the hyperplane distance. Summing works because on affine fibres the three nonzero direction differences together have weight at most the fibre weight, as in the preceding comparison.

For Q nonzero the lower bound wt Q≥128 gives D≥348. Thus c≤191 and R=0. For Q=0 we necessarily have R nonzero. We now treat both cases by following all three period derivatives.

### Transverse comparisons

For each direction i in the period plane other than zero denote the corresponding slope of q by a. Work on the ten-bit quotient by i, with the remaining period bit denoted y. Choose U to be the lighter of ΔᵢB and ΔᵢB+T. It weighs less than 256. Otherwise [the cross-correlation bound](cross704.md) forces the cubic part on an a level to be zero or a single volume. Here that part is the eight-bit restriction of A extended by y, with distance at least 112 from quadratic or lower words by doubling, impossible. This cited bound requires invariance along i and a nonzero phase slope, with no condition of essential dimension ten.

With V=ΔᵢC and p' the phase at a chosen origin of direction i we have

    V=U+σp'+J,    σ=a+ε,    deg J≤2,

where ε indicates whether T was added. A constant term in the derivative of q can first be removed by multiplying the phase sign and Y₁ by the same character. Take v₀,v₁ to be the weights of V on the two σ levels. For any shift transverse to them let 2k be the polar rank of the corresponding difference of U on a level. The [transverse inequality](dc704.md#the-inequality) gives

    32D ≤ 8192+512·2^k + 4v₁+8v₀,         v₀+v₁≤c.

In particular U cannot be zero. In that case v₀=0 since otherwise v₀≥128 and v₁≥112. Now k=0 and 8704+4·224<32·320. If wt U=128 it indicates a seven-flat on ten coordinates. If a is in its normal span, U is quadratic or lower on the σ levels, so again v₀=0 and we have k≤1, impossible since 9216+4·224<32·320. Otherwise take a transverse shift preserving the seven-flat. Then k=0. When Q≠0 we already have D≥348. At w=720 with Q=0 the word U is independent of y, so it is a duplicated six-flat indicator on the nine-bit core. Its sum with the core T is cubic of weight 4 modulo eight and thus weighs at least 132 by Kasami–Tokura. Consequently b≥2·(64+132−180)/2=16. Thus D≥328 at 720, with the same floor for w≥752, but 8704+8·214<32·328. For w=736 the third divided power vanishes and the phase is even by summing out the two periods. The parity weight in units of 32 is then either zero or at least 1024. Hence c≤208 and 8704+8·208=32·324. Equality would require v₁=0, impossible since the restriction of U has a simple cubic top whereas that of A has no linear factor.

### Alignment and contradiction

In the Q=0 case, each slope E of B from the pair origin and its sum with T have core weights at least 96 by the preceding result. Thus each costs at least (192−s)/2 inactive core points. The sum of the three costs is at most b because B has affine fibres. At w=736 this gives b≥12 and D≥332. At w=720 one of E and E+T on the core weighs 4 modulo eight and so at least 132, giving b≥3(96+132−180)/2=72. At larger weights D≥332 from w alone. Thus **D≥332 in either Q case**.

The [low-weight forms](cubicfactor.md) for U are now a sum of two disjoint triple indicators, or an affine factor times a quadratic of rank at least four. The disjoint case has weight 224 and b≥224−s since U was chosen lighter, so D≥352. Some transverse shift moves just one triple, giving k≤1. This contradicts the transverse inequality since c≤186 and 9216+8·186<32·352.

In the factored case the supporting hyperplane must have normal a. Otherwise a transverse shift tangent to the supporting hyperplane gives k≤1, and v₁≥64. Indeed the restriction of the cubic part of U has a linear factor, whereas the restriction of A does not, so V on that side has degree three. At D≥336 we have c≤205, and 9216+8·205−4·64<32·336. At D=332, Q=0 and w must equal 736. Thus the parity weight of the phase spectrum is zero or at least 1024 by the vanishing third divided power, giving c≤197. Again 9216+8·197−4·64<32·332.

We have proved **alignment for all three choices of i**. Consequently U is quadratic or lower on each a level, so v₀=0 as before. For Q=0, on the single odd level of C the derivative V is nonzero for each i since it has slope R=1 in y. Thus each σ must equal one on this level. But the three U words evaluated at the pair origin are quadratic or lower on each common level. Their sum is (Σε)T, since the B fibres are affine. The cubic part of T on each common level is nonzero, forcing Σε=0. Hence the three σ sum to zero, a contradiction.

For Q≠0 we have R=0, so Q indicates one common level, say H. Since ΔᵧU=Q, each supporting hyperplane passes through H in the nine-bit core. At the pair origin the three U words sum to Q+(Σε)T. Again Σε=0 by the nonzero cubic restriction. On each of the three other common levels exactly one supporting hyperplane is present. There the sum vanishes, and ΔᵧU=0, so all three U words vanish identically there. On H each U has exactly one value one in every y pair. It follows that wt U=128, already excluded. This proves the theorem.

The [one-period argument](one_even720.md) proves a related necessity on the ten-dimensional quotient. Run `python3 check_even720.py` to reproduce the [arithmetic checks](even720_checks.txt).
