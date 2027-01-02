# Ten classes at weight 728 with minimum nine-flat weight 112

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Use the [notation at 712](high712.md) for the cubic auxiliary word T, successive minimum weights m,r,t, sections U,W,V and pair and slope parameters k,ℓ. At weight 728 and m≥288, r=112 gives [ten affine classes](high728_models.txt) before phase tests. They are disjoint from the [twenty classes with r=96](net728.md). The argument below excludes every cut with r>112.

| m | r | Records | Classes |
|---:|---:|---:|---:|
|288|112|3|1|
|296|112|74,760|6|
|304|112|640|2|
|312|112|76|1|

Run `bash verify_high728.sh` to reproduce the [checks](high728_checks.txt) with Python 3, NumPy 2 and a C++17 compiler. The [checker](check_high728.py) applies the same section and moment filters as at 712, tests weight and peak for every generated representative and uses [affine comparison](equiv672.cpp) at constant Walsh coefficient 592. The counts for the first two sections in the transcript refer to choices surviving partial Walsh tests.

## Eliminations above r=112

The peak on T is 1456−4m. For m≥320 the opposite sign sum 2m−432 exceeds this peak, so any period of U would persist to T, impossible since the weight is 8 modulo 16. We use the [period and sign sum arguments](high680.md) repeatedly.

**Eight-bit weight 56.** The cases r=136,140 are already impossible in V. At r=144 the opposite eight-bit sum 80 exceeds the peak 64 on V. Thus the two periods of the first word A persist. The opposite nine-bit sum in U is 160,144 or 128 and exceeds the respective peak 64,80 or 96, so the periods persist again. The cut (336,148,56) was excluded [at 712](high712.md) within U alone.

At (344,152,56) the first two sums are 144,64. Their difference attains the peak 80 in U, so the other two sums are equal and both 64. Each of these three words of sum 64 has zero pure polar and one mixed slope as in the [eight-bit comparison](high712.md). Indeed a pure frequency on either triple already has magnitude 48 on A. Two independent mixed slopes would leave a nonzero cubic on the four-flat where constancy is required. The three rank-one coupling matrices sum to zero, so either all use the same extra coordinate or all use the same slope. The first gives a period. In the second case each of the three magnitudes 64 repeats at that common slope. Parseval on the two labels would require 3·64²≤80².

**Eight-bit weights 64,68,72.** Let h be the lightest seven-bit hyperplane weight in the eight-bit section. It is even and strictly below half. At t=64 the peak of V is at most 56 and h≥18. The [low-weight classification](cubicfactor.md) gives a factor at 24 or 28, impossible since 64<3h, or disjoint triples at 28 with a coefficient of magnitude 24 above the bound 16. At t=68 the peak of V is at most 48, giving h≥22. The same [argument at 712](high712.md) excludes 24,28 and 32.

At t=72 the peak of V is 32, so h≥28. Weight 34 would give peak eight, impossible by Parseval. At h=32 the bound 16 on seven-bit coefficients gives a minimum six-bit weight of 12 or 14. A factor would require 32≥3·12, and disjoint triples at 14 have a coefficient of magnitude 12 above the bound eight. At h=28 only disjoint triples are possible. The period persists to the eight-bit word, V and U since the opposite sums are 40,80,144 and the respective bounds are 32,32,48.

**The cut (336,144,48).** The weight-48 word has a zero seven-flat by the factor case. The other three seven-bit sections of V are quadratic or lower, each of weight at least 48 and thus exactly 48. Their sums are 32. The three nonconstant label coefficients on V reach 96, the peak of U. Hence the other four sums in U are equal and each is 32. All seven nonconstant label coefficients of U now equal 96. The full bound 112 leaves only 16 on W. Its sums total 240 and inversion puts each in [16,44]. As quadratic sums they must be seven 32s and one 16. On the sixteen labels the quadratic polars depend linearly on the four label bits and exactly one has rank six, the others at most four. A nonsingular principal six-row minor there gives a Pfaffian of degree at most three and weight one on four bits, impossible.

**The cut (328,128,32).** Use the [single triple section](high704.md) with five extra bits. The checker gives U sums 192,64,64,48 in order and W sums 48,48,64,64 up to permutation. At two label frequencies U reaches 144, the full peak. Hence W is constant on label pairs differing by 3. The polar P at label 3 of U has rank four. Each 64 has rank at most two and each 48 has rank four, by the [sign sum formula](nine648.md). The two forms at 64 in U sum to P, as do the two at 64 in W. Their supports must all lie in the four-space of P by equality in the rank triangle inequality. They generate the entire family of polars, so the Pfaffian on this space would have weight three on three bits and degree at most two, impossible.

### The last cut (320,128,32)

The bounds give sums 192,64,64,64 on U and one of the three multisets (16,64,64,64), (32,48,64,64), (48,48,48,64) on W. Write x for the first triple and y for the five extra bits. As at [704](high704.md), label the eight words by z with the first triple indicator at zero, and let P_z be the polar on y and D_z the image of its radical in the x covectors under the mixed matrix. Put k=rank(P_z)/2 and ℓ=dim D_z.

The sum over all eight labels of the second divided powers of P_z vanishes because its entries are quadratic in three labels. Each nonzero divided power is a volume on the four-dimensional support of a rank-four form, equivalently the dual of its radical vector. Sign sum 48 requires rank four and sum 64 requires rank at most two. This determines the following cases up to linear changes of labels and y covectors a,b,c,d,e. We can permute the sums in W arbitrarily.

1. With sum 16 at label 4 and all other nonzero labels of sum 64 there can be no rank four. Thus P₄ has rank two by the sign table. As [at 704](high704.md), if j is the dimension of the polar span, choose the first 3−j axes for the kernel and use the forms ab,ac,ad in order as needed, or ab,ac,bc for the second type at j=3. Any label change fixing 4 and preserving the kernel can be implemented, since every basis change in the polar span is induced by a change of y. This use of label changes is legitimate even if it changes U, as only the full peak is tested.
2. With sums 48,32,64,64 at labels 4 through 7 the two smaller sums must both give rank four with the same support. Since P₄=P₂+P₆=P₃+P₇, each summand has rank two on this same support. Take P₂=ab, P₆=cd. Then P₁=P₂+P₃=P₆+P₇ is zero or a decomposable form whose support meets both disjoint planes, so P₁=0 or ac.
3. With sums 48,48,48,64 the three rank-four forms have distinct radicals since their three dual vectors sum to zero. Each is P₇ plus one of P₁,P₂,P₃, so all four summands have rank two. Take P₁=ab, P₂=ac by their rank-two sum. Their joint three-space meets the support of P₇ trivially, else all rank-four supports would be the same. Hence P₇=de.

The [finite check](check_last_high728.py) uses the following table. The last column gives the magnitudes on nonzero x-only frequencies. Summing over y leaves a signed sum on a (3−ℓ)-flat with factor 2^(5−k). In the constant cases the transform is supported on D_z. A three-bit cubic with sum six has one negative sign, and a two-bit word with sum two has one negative sign. These give the remaining entries. At sum 64 the option (0,0) would shift a magnitude 192 to a nonzero frequency, impossible.

| Sum | (k,ℓ) | Nonzero x frequencies |
|---:|---|---|
| 16 | (1,3) | 16 everywhere |
| 32 | (2,1) | 32 on D_z |
| 48 | (2,0) | 16 everywhere |
| 64 | (0,1) | 64 everywhere |
| 64 | (0,2) or (1,1) | 64 on D_z |

For each assignment of D_z up to the indicated changes and changes on x, try all sign choices at each such frequency, including magnitude 64 at label zero. Require that some choice there has label transform bounded by 176. In the first case this gives fourteen possible sets of labels of magnitude 64 at one frequency. Apply the [mixed matrix and linear term enumeration](high704.md) to the remaining assignments. Specifically solve the linear equations sending the radical into D_z, take independent common radical columns up to basis changes since a period is impossible, and quotient the other columns by these and by shifts of y linear in x. Verify the exact images. Clear internal quadratic pairs in x by translations linear in the labels. Try linear terms summing to zero modulo y translations affine in the labels. Each constant is forced by its positive sign sum.

In order, splitting case 2 by P₁=0 or ac, the [counts](last_high728_checks.txt) of slope assignments are 52,71,204,12 and the counts of mixed assignments are 1,0,4,18. No completion passes the full peak test.

## Disjoint triples at r=112

A factor would give m≥336. Thus the first nine-bit word is A on two triples x,y, with three free bits p,q,t. For m=288 the [seven-bit reduction](class688.md) gives U=A+u(1+x·y). Apply the [quotient enumeration](high704.md) with sum 144 on W and bound 304 on T. Full use of the three bits requires 2k+ℓ=3. Three slopes would give at most 128, so k=ℓ=1. Take each slope up to inverse-transpose changes on the triples and interchange. Its magnitude on the seven-bit U quotient is at most (304−144)/8=20. Remove quadratic pivots given by core translations on W and products of the slope with core forms by a shear. For each remaining correction, sum the two shifted seven-bit Walsh coefficients with either relative sign. The required magnitude is 72 after removing the pure pair. Take the linear offset modulo the slope, choose the sign and test the full peak.

### A pair in U at m=296,312

Write the two words in U as A and A+pq+R. At 296 we have R=0 as [at 712](high712.md). At 312 the sum 112 forces one pair and no radical slope, leaving sum 28 on the two triples. After clearing internal pairs by translations, exactly 49 cross matrices work. They are all rank one with a unique affine completion each. Hence take the cross term x₁y₁ with linear mask 9 and the required constant.

The two words on W have pure polars differing by pq. Their possible sums are in the [transcript](high728_checks.txt). Use the [normalizations at 712](high712.md).

* With one paired side put it first. The pair is pq and the coupling is pf+qg+tL. The slope L is nonzero, else t is a period. This leaves paired sums 32,64,96 at m=296 and 96 at m=312. Unless the unpaired side has sum 64, the columns span at most two dimensions, so take g=0. The exceptional ordering requires paired sum 96, hence a five-bit sum 24. Mixed L is impossible by the distance-six check at 712, so take L of mask 1.
* With two paired sides put the larger sum first and normalize its pair to pt and coupling to tf+qL. Here L can vanish.

At 296 normalize L to 0,1,9 as applicable. Each projection of f may be represented by 0,1,2 within its triple. When g is needed use 0,1,2,3,4 on the first triple and 0,1,2 on the second under the stabilizer of L and f. At 312 preserve the first covector in each triple and allow interchange. Thus L has representatives 0,1,2,9,10,18, and each projection of f uses masks 0,1,2,3,4. These lists include each covector in the span of the fixed covectors and at least one outside.

Clear internal pairs by translations on W, remove linear terms of paired coordinates by translating them and take the core linear term modulo L by translating the radical. Try all 512 cross matrices and remaining linear terms. Add pq+R and each affine word for the other section. Constants are forced by positive sums. Test the full transform.

### A slope in U at m=304

The second sum in U is 128. As [at 712](high712.md) the pure polar vanishes and there is one mixed slope C=x₁+y₁ coupled to p. On W the two sums are 96,80 or 112,64 or 128,48. Their pure polars coincide. If both vanish, only 128,48 is possible. The coupling ranks are at most two and exactly three respectively, with a rank-one difference. Thus the first slope space has dimension two and is contained in the second. The cubic vanishes on the direction space of the first four-flat, since its restriction must allow sum 16 there. It must then vanish on the direction space of the second three-flat, incompatible with sum six on three bits.

With a pair on both sides, sum 112 has no radical slope and 64 requires one. Sum 96 requires a pure radical slope by the distance-six check. Sum 80 has either no slope or a mixed slope since a pure one would require sum 20 for a single triple plus a quadratic on five bits, excluded by the sign table. Thus the radical slopes differ. The radical direction must have p-coordinate one, so normalize it to the p axis preserving the p covector. Use the pair qt, clear its two mixed columns by common shifts and its linear terms by translations affine in the internal label, preserving U. Clear internal pairs on x,y in the second word of U and the first of W by core translations linear in the two labels.

In the first word of W use slope masks 0,1,2 under the stabilizer of C and interchange. Try all cross matrices and affine offsets for this word and the second of U, taking core linear terms modulo their slopes. The fourth quadratic correction is fixed up to affine terms by the other three. After summing out q,t the peak bounds are 80 on U and 120 on T with U sections counted twice in the latter comparison. Check the full peak 240 as well.
