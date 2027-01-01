# Removing the all-even phase in 24 ten-coordinate models

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Among the [high-section models](high704_models.txt) with ten essential coordinates, **h72, h73, h75, h76, h78 and h109 are excluded**. The other 18 require precisely **512** absolute phase coefficients congruent to 32 modulo 64. Use the definitions, hypotheses and checks in the [common-period argument](common704.md). Then run `bash verify_even704.sh` for the [additional checks](even704_checks.txt).

Only P=0 needs to be removed. On the ten-bit core write q=p+tλ with λ a nonzero linear form. The two nine-bit sections of p each supply the corresponding Walsh magnitudes twice, multiplied by two. Let x be a nine-bit magnitude divided by 16. These are nonnegative even integers. For each such x, the bound e≤1920−4D loses x²−2x from the two occurrences, by the [spectral inequality](rank704.md#defects-and-the-three-phase-types).

## Cost of an arbitrary quadratic modification

If a nine-bit section of p differs in v places from a quadratic of polar rank 2k, then the sign of the quadratic has normalized Walsh magnitudes 2^(−k) on 4^k positions. By correlation,

    3v ≥ 768 − (24/2^k) Σ x

over those positions. If c≥v+H, the cap 1920−4D must therefore be at least

    3H + min over x even of [768 + 4^k (x²−2x) − 24·2^k x].

These minima for k=0,1,2 are 600,576,512. The variables need not be equal since each summand is bounded separately.

Write U=ΔₜB and V=ΔₜC. We can add T to U by toggling the affine selector σ=λ+ε in V=U+σp+Q and adjusting the quadratic Q. Take the lighter choice, of weight at most 176+b. We have c≥160 by the [slope bound](common704.md#the-even-spectra-in-the-24-high-models), whose proof uses only the evenness of the spectrum in units of 16 and capping below 160. In particular D≤360, b≤68 and the lighter weight is at most 244.

Pair the two λ levels by translation by h with λ(h)=1. The sum of the paired V values equals the selected section of p plus an affine term and the derivative of U, so its weight v is at most c. Use [Kasami–Tokura](cubicfactor.md) for U.

* For a factored word of weight at least 192 we have b≥(192+136−208)/2=60 by restricting to its supporting hyperplane, as in the common argument. The weight cannot reach 224 by the same inequality. Thus D≥354, leaving at most 504. Every derivative of the product of an affine factor with a quadratic of rank four has rank at most four, since it uses only five linear coordinates. The required 512 is impossible.
* For a sum of independent triples, U has weight 224. If U+T weighs below 256 it cannot have an affine factor. Otherwise on its zero hyperplane T would equal the restriction of two independent triples. The restricted cubic can be completed to weight at most 112 on nine variables. Indeed in dimension six take the two independent indicators and repeat, and after a dimension drop the surviving two volumes have intersecting supports and hence a common factor, or one volume vanishes. These forms have a completion of weight at most 112 as well. This contradicts the checked minimum 136. Thus wt(U+T)≥224 and b≥48, giving D≥346 and cap 536. Choose h acting on at most one triple. If λ uses an outside coordinate we can fix both triples, otherwise vary one coordinate appearing in λ. The derivative has rank at most two, requiring at least 576.
* For a seven-flat, b≥29 by the Walsh count below. Thus D≥332 with cap at most 592. If λ lies outside the three defining normals' span, take h preserving the flat. The affine minimum 600 is too large. Otherwise U is quadratic or lower on either λ level. On the unselected level V must vanish, since a positive weight costs at least 128 and the opposite level at least 136. Thus c≥v+4(1+r) as in the [common proof](common704.md), with r≥3. The derivative rank is at most two. We now need at least 576+48>592.

The seven-flat check uses the [earlier inversion](flats_h10_688.cpp) with core weight 352 and cutoff 28. It runs over all three-dimensional spaces of normals. Equivalently the eight counts on the cosets are obtained by applying the order-eight Walsh matrix to the eight corresponding coefficients of the indicator and dividing by eight. None reaches 100.

## Zero derivative on the inactive set

It remains to consider U=0 after the possible toggle. The same vanishing argument gives c≥v+4(1+r), now with affine modification only, so the cap must reach 600+12(1+r). For h109 all even slopes have r=9 and this exceeds 680. Otherwise the [syndrome check](common704.md#the-zero-possibility) gives b≥12 and D≥318. Since r≥3 this leaves only equality at D=318, b=12, z₀=1 and j=0.

Put X=Y₀/2 and write S for the inactive B support. As in the [endpoint comparison](upper952.md),

    X² = 16 − 7T − 12·1_S − 16·1_{Z}

with Z the unique zero of Y₀. The first three terms are invariant in t. At any Walsh frequency with dual t bit one the right side has magnitude 16. But X is the Walsh transform of a ternary integer word divided by eight, so the transform of X² is 32 times its autocorrelation. This contradiction finishes the P=0 branch.

Finally P=512 requires nonzero third divided power. On ten coordinates this is detected by restricting to hyperplanes and testing the weight modulo eight. Every coordinate nine-space is among the hyperplane directions, and translations preserve this residue. The [checker](check_even704.py) lists the six models where all tests vanish.
