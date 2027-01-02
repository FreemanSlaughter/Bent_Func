# The 19 exceptional nine-coordinate classes

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

These are the 19 rows with positive fourth column in the [rank transcript](rank704_checks.txt). Together with the [202 other classes](rank704.md), this excludes all 221 nine-coordinate boundary and high-section classes. Use the notation and three phase types in that proof. Here μ≥144, k(a)≥32, the three-direction sum is at least 136 and A^[2]≠0. The common cubic part A has no linear factor by the [six-flat calculation](flat704.md).

## An unused direction

Let J,F be the two slopes in the unused direction z. If wt F=128 then

    5048 ≥ 22b+27·128+9(2μ−128),

so b≤6. The t slope of J is quadratic or lower on x and costs at most b on the zeros of T. If nonzero it costs at least (128+μ−176)/2≥48. Thus J ignores t. Its weight on the zeros of T on nine bits is at most three, so J is zero or T by the [small cubic test](flat704.md). This contradicts wt F=128 since J+F is quadratic or lower on ten bits. A nonzero quadratic or lower word there weighs at least 256, and any quadratic correction of T weighs at least 2μ.

If F=0 then J is quadratic or lower. If nonzero it costs at least (256+2μ−352)/2≥96 in b. But 22·96+28·48+9·288>5048. Thus J=0. The paired moment gives

    30b+28c+36z₁+12j+40(z₀−1) ≤ 5048−9·352 = 1880.

Here j counts the active exceptions of magnitude two and z₀ counts even-side zeros. Since c≥2k(λ) as in the preceding proof, only b70 can remain. There c≥64 gives b≤2 and z₀≤3. Since (1+T)B has degree at most nine on eleven bits it cannot have weight one or two, so b=0.

In low-to-high bit order the model is

    T=[a=b=c=0]+afh+i(de+(1+a)g).

Through every zero passes an inactive five-flat. At a=0 fix d at its given value and use the affine coordinate g'=g+de. The equation is (1+b)(1+c)+ig'=0. Each singular two-by-two matrix lies in a two-space of singular matrices by fixing a nonzero kernel vector. Take e,f,h free as well. At a=1 the equation is fh=ide. When both vanish fix one zero factor in each. When both are one impose f=d=e and h=i with b,c,g free. This proves the claim. Adding the two periods now gives an inactive seven-flat through an even-side zero. On it Y₀ takes only 0,±8. The zero indicator 1+Y₀/8 modulo two has degree at most five by the integer Walsh divisibilities, hence weight at least four, impossible.

## Split pair

Repeat the [split calculation](rank704.md#split-pair) with μ≥144 and x≤14. For wt Q≥224 we get b≥96 and e≤392<432. For weight 192, b≥80, D≥370. The cap with odd entries is at most 369. With even entries the sign of Q has sixteen coefficients of normalized magnitude 1/4. Averaging the sixteen peak comparisons gives the necessary cap

    min over even x of 768−96x+64(x²/2−x) ≥ 576.

Indeed wt R≥256−2 Σ xᵢ by correlation. The even minimum occurs at x=2 and exceeds the available 440.

For weight 128 we have b≥48 and D≥346. The even-entry comparison gives 640>536 as before. With odd entries the necessary cap is at least the minimum of 768−48x+4(max(0,x−2)²−1), equal to 524>453.

For Q=0 the all-even argument is unchanged. In the other case the bound 768−24x+max(0,x−2)²−(x mod 2)≤579 requires x=13 or 14 and the left side is at least 576. This leaves at most three extra units in e and forces D=310. Thus b≤1 and c−wt R≤1. As before both single slopes are multiples of R by constants. Indeed a nonzero quadratic supported except for at most one point inside R would give a correction of weight at most 226−128+2<144. The same nonzero sixth part finishes the proof.

## Two independent slopes and the phase comparison

Keep the notation q=p+zλ+tν, L=span(λ,ν), and let Q,R be the zt coefficients of B,C. The [three-level argument](flat704.md) handles Q=0, including when A vanishes on the direction annihilated by L. For Q nonzero we have b≥48, D≥346, c≤178. If R is nonzero then wt R=128 and c≥128. If R=0, the three slope bounds give c≥136. Thus e≥384 in either case.

For verification run `bash verify_rank704.sh`, the six-flat test and `bash verify_exceptional704.sh`. The [driver](check_exceptional704.py) groups the 19 cubic parts into ten types with explicit checked substitutions using the [cubic equivalence checker](cubictop704.py). The phase test uses only the cubic part and these uniform inequalities. By the [same orbit method](period704.md), use verified generators preserving the cubic modulo lower terms. The [generator](gen_t672.cpp) is compiled with CUBIC_ACTION and INDEPENDENT704. It keeps precisely the case of two independent slopes, taking one cover of slope planes and reducing core quadratic terms by products with slopes, translations and the stabilizer action. The shear of z,t by core linear forms, changes of pair basis and translations preserve the direction of the period plane. Independent translation of the phase half translates C as well, so a nonzero R is still an indicator of an affine level with the same normals.

The [filter](exceptional704.cpp) tests the spectral cap at D=346 and the [pair floors](high640.md) on parallel eight-flats where the phase is quadratic or lower. Such directions are obtained by adjoining the two periods to a six-space where the cubic vanishes. They need no inactive section for the pair comparison. Use eight cuts first, the [support moment](moment688.md) and then the remaining cuts. For each cubic type the [transcript](exceptional704_checks.txt) gives the number of cuts, the mask count before and after each step, the least surviving lower bound for e and the least punctured floor below. All survivors have **e≥480 and phase peak 64**. Therefore b≤68 and Q is a seven-flat indicator, since larger weights force b≥80.

If R is nonzero its normal plane M is distinct from L and meets L in one line. Indeed their two exterior products sum to the polar of Q, of rank two. Choose that common normal in three ways and another modulo it in 254 ways outside L. For each of the four levels use the [punctured moment inequality (2)](moment688.md#deleting-a-flat) outside the corresponding odd fibers. These fibers already cost 128. In every case the exterior cost exceeds 50, violating c≤178. This leaves R=0.

## The 25 remaining levels

Now Q indicates one of the four levels of L. For every normal plane with basis a,b and every level i, the [rank checker](rank704.cpp) counts the inactive points z on that level by Walsh inversion. Require

    max(480,3(k(a)+k(b)+k(a+b))) ≤ 1920−8 ceil((1236+3z)/8).

The 25 rows at the start of the transcript give model, a,b,i,z, three-direction sum, cap, nullity below and the flag for vanishing of A on the seven-space. All have z=64. Thus c≤162 and only four inactive B ones are available outside that level.

Write B=B₀+zE₁+tE₂+ztQ. On X={T=Q=0}, any nonzero slope pair costs two. Evaluate the 130 monomials through degree three on X. The driver checks that the unit vectors have distinct nonzero syndromes modulo this image. Hence no nonzero word of weight at most two lies in it. Both Eᵢ therefore vanish on X.

**Fifteen levels with nonzero restricted cubic.** The kernel just computed has dimension at most ten. It contains the eight-dimensional space of Q times affine functions, and also T outside that space. Thus some nonzero combination E of the slopes equals εT+Q times an affine term, where the expression means E=εT+Qℓ with ℓ affine. As in the [slope identity](flat704.md), the corresponding slope of C on all four levels is

    F=(a+ε)p+Qℓ+S,      deg S≤2,

where a is the corresponding nonzero form of L. The term Qℓ is affine on each level. The formula holds for the sum of the two slopes since R=0. Its weight is at most c/2≤81. If S is genuinely quadratic on the common seven-space, the two unselected levels cost at least 32 each and both selected levels at least 16 each. Otherwise each selected level costs at least 56 since its phase transform has peak at most 64/4=16. Neither is possible.

**Ten levels with zero restricted cubic.** The three levels outside Q have T weights 32,32,48. Each of the two lightest supports is an affine five-flat within the seven-space. The program checks their normal spaces intersect only in L before restriction, so in the seven-space the two normal planes are disjoint. Each Eᵢ is supported inside T on both levels. Its common cubic part is divisible by both two-dimensional volumes, hence zero. Indeed on each level a supported cubic is a product of the two affine equations with an affine function. All slopes of C are now quadratic or lower on each level by the slope identity.

The four quadratic phases on the levels have rank six by peak 64 and summation on z,t. As proved in [the zero-restriction argument](flat704.md#zero-restriction), their polars are distinct and at most one of the four restrictions of C₀ to z=t=0 has zero fourth part. A level with nonzero slope pair costs at least 2·32 in c. A level with zero slopes and nonzero fourth part costs at least 4·8. Thus at most two levels have nonzero slopes. Every nonzero combination has nonzero fourth part a∧A globally, so at least one level carries slopes.

If a slope F is supported on a single level, its fourth part is λν times the quadratic part of its restriction there. If just one level carries all three slopes, at most 98 remains there, so each of the three weights must be 32. If two levels carry slopes, at least 32 is needed on the empty levels. Thus each occupied level costs at most 66. Its three slope weights must be 32,32,0 in some order. Since no slope vanishes globally, two distinct slopes each occur on just one level and have weight 32 there.

In both cases take two independent such slopes. In coordinates with A=λV+νW+λνu, where V,W are two-forms on the seven other bits, two independent combinations of V,W have rank two by the minimum quadratic weight 32. Thus A uses at most 2+2+2+1=7 coordinates, contradicting its nine-dimensional support. This finishes the last levels.
