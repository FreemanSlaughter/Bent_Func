# The two disjoint-triples models at 608

We classify and exclude the residue words T of weight 608 whose smallest section has weight 224 and is a sum of two disjoint triple indicators. These are H and I of the [608 list](nine608.md). All arithmetic on words and forms is binary unless otherwise specified.

## Classification

Choose the section label u so that on u=0 we have

    T₀ = δ(x)+δ(y),

where δ is the zero indicator on a triple and four more bits are free. On u=1 the word T₁ differs from T₀ by a quadratic or lower word. The two sign sums on ten bits are 576 and 256. At every nonzero ten-bit frequency the two absolute coefficients sum to at most 2·608−4·224=320 by minimality, since the full transform uses both their sum and difference.

Split off k nonsingular quadratic pairs on the four extra bits of T₁, shift the pairs to remove mixed terms, and let ℓ further bits couple to independent affine forms of x,y. Uncoupled bits have no linear term by the nonzero sign sum. Summing over these four bits restricts x,y to the common zero set of the coupling forms and bounds the absolute sign sum by 1024/2^(k+ℓ). Thus k+ℓ≤2.

Every nonzero linear combination of the coupling masks uses both triples. Indeed T₁ has a sign coefficient of magnitude 256 at that mask, whereas T₀ has magnitude 192 at a mask using just one triple. Now equality k+ℓ=2 would require the residual word to be constant on the common zero set. But on its direction both projections to triples are surjective and have different kernels, since the direction has dimension at least four and their kernels intersect trivially. Thus the two pulled-back cubic volumes are nonzero and distinct, as their contraction kernels differ.

If ℓ=0, the remaining six-bit sign sum has magnitude 16·2^k. By independent translations of the two triples its word can be written as δ(x)+δ(y) plus a bilinear form and an affine word. Indeed translation of a triple indicator changes its quadratic part by an arbitrary contraction of the volume. The sign sum of the bilinear-plus-affine word is divisible by eight, by the quadratic formula. Inserting the two indicators subtracts twice the two axis sums and adds back four times the sign at the origin. Each axis sum is divisible by eight, so the result is 4 modulo 8, impossible.

Thus k=0 and ℓ=1. Normalize the coupled term to z(1+x₁+y₁) by linear changes in the triples and, if necessary, adding u to x₁. Changes on the second label leave an arbitrary quadratic correction there. On x₁+y₁=1 we have a five-bit word of sign sum 256/16=16 and weight eight. Its two four-bit sections at x₁=0,1 are quadratic or lower with polars A,B summing to

    Q = x₂x₃+y₂y₃.

Both weigh four and have rank two. Indeed, if one vanished the other would have rank four and weight six or ten, and the four-bit quadratic minimum is four.

Write A=αx₂x₃+βy₂y₃+M, with M a two-by-two mixed block. The zero Pfaffians of A and B give αβ=(1+α)(1+β)=det M. Thus α+β=1 and M has rank zero or one. Adding u to both x₁,y₁ exchanges A,B, and independent basis changes on the two remaining pairs reduce M to 0 or x₂y₂. Each weight-four word is an indicator of a plane. Their normal spaces are complementary since A+B is nonsingular. Hence simultaneous translation of the four variables on u=1, realized by multiples of u, puts both supports at any desired translates. Take the representatives

    T = δ(x)+δ(y)+u[z(1+x₁+y₁)+e(1+x₂)(1+y₂)],    e=0,1.

Indeed the two sections on x₁+y₁=1 have just the indicated polars and weights. A remaining quadratic difference vanishing on that hyperplane is its defining affine factor times an affine word, absorbed by shifting z. Three bits remain free. The checker verifies the weights and the two distinct spectra. At magnitudes 64,192,320 the nonconstant coefficient counts are 216,21,18 for H and 192,57,6 for I. All other nonconstant coefficients vanish.

## Phase cover and initial test

Use the notation B,C,b,c and the [phase enumeration](phase576.md), with core bits in order x₁,x₂,x₃,y₁,y₂,y₃,u,z from least to most significant. The same derivative symmetries, free-variable reduction and quotient by contractions apply. With S the partial sums of the decreasing absolute Walsh magnitudes of the odd sign r, we have

    d₀ ≥ 267+3b/4,    d₁ ≥ 3c/4,
    d₀+d₁ ≤ S(1024+d₀/2)/128−32.

Indeed the basic defect is 7·608/16=266 before the mandatory zero. The [minimum exclusion](../spectral/minimum.md) gives c≥48. For each even c use the largest admissible even d₀ starting at 268 to bound b. The earlier generator's test at d₀=254, d₁=36 is a relaxation by monotonicity. The checker verifies monotonicity on the scan, failure at d₀=1000 and c<384. The bound continues to decrease since each further two units of d₀ add at most 64 to S by Parseval.

## Inactive sections and fourth parts

Enumerate the 97,155 three-dimensional normal spaces on eight bits and retain the cuts having an inactive five-flat. Each has just one, found by a signed sum of Walsh coefficients and checked directly. Include the three free bits to obtain eight parallel eight-flats.

On the inactive flat let a be the B weight and on the parallel flats let dᵢ be the C weights, summing to c. Use the [class J comparison](nine576j.md). These nine restrictions are quartic or lower, with fourth parts K for B and K+Gᵢ for C, where Gᵢ is the divided square of the polar of the odd phase on section i. Below 32 the available weights are 0,16,24,28,30. For fixed c use the eight half-ranks to find the least possible a for which the eight individual minima on dᵢ sum to at most c. The [cost program](nine608hi_cost.cpp) uses the class J table directly. It packs the counts of half-ranks zero through four in base nine.

We need b at least each such floor, and at least their weighted sum divided by the maximum weighted incidence. Compute each point's ordinary incidence in the inactive flats. In H give weight 14 to the 117 flats of maximum point incidence 62 and 13 to the other 216. The maximum weighted incidence is 832. In I give weight 3 to the 96 flats of minimum incidence 16 and weight 4 to the 48 with minimum 28 and exactly 24 points of incidence 45. Ignore the rest in the sum. The maximum is 96.

Finally, if a divided square occurs at most t times in a given cut, at most t of the C words there can vanish. Thus c≥16(8−t), with t the largest multiplicity. The tests give the following numbers of phase records, allowing repetitions.

| Model | Cover | Preliminary spectrum | Defect | Incidence | Multiplicities |
|---|---:|---:|---:|---:|---:|
| H | 7644 | 5766 | 5695 | 914 | 104 |
| I | 252618 | 188445 | 187488 | 84547 | 1597 |

For 87 and 1544 records respectively, the resulting upper bound m on c is below 160. The [checker](check_nine608hi.py) finds a cut excluding each by the following two tests.

* If a C word vanishes then all fourth parts are Gᵢ+Gⱼ with j fixed. Charge each nonzero difference at least 16, or 24 if its exterior multiplication rank on linear forms exceeds four. Indeed weight 16 requires a volume.
* Otherwise c≥128. In any pairing of the eight labels charge eight more for every pair whose difference has multiplication rank above twelve on two-forms. Two weight-16 words would give two volumes, each of rank six in degree two. The checker tries pairings i with i XOR h for nonzero h.

Both lower bounds exceed m on the selected cut. No classification of general fourth forms is needed.

## The remaining spectra

The remaining 17 and 53 records all have 1024 absolute coefficients of 64 and the rest zero, with c≥112. Hence d₀+d₁≤480. For brevity call a cut of type j one in which **all eight** polar half-ranks equal j.

In each model two records ignore one free bit and are bent on the quotient. The [pair moment](typeii512.md) yields

    30b+27c ≤ 6728.

Indeed increasing the basic defect from 224 to 266 subtracts 40·42 from 8408. As there, the active-pair term on the right counts the pairs on T=1 and is nonnegative. Thus c≤248. The checker finds integer multiplicities on type-three cuts whose sum times 24 exceeds 109 times their largest point incidence. For c<128, 128≤c<192 and 192≤c≤248, respectively, one dᵢ is at most 0,16,24. The inequality a+dᵢ−adᵢ/128≥32 gives a≥32,24,16 respectively after rounding to the weight list. Therefore b is strictly greater than 109 times 32/24, 1 or 16/24, respectively. The pair moment permits at most 123,109,51.

For the remaining 15 and 51 records the fourth-part tests above exclude c≤156. The original incidence scan leaves only 192,194,256 above 156. At 192 or 194 the spectral bound gives b≤92. On type-three and type-four cuts one dᵢ is at most 24. Hence a≥16 on type three and a≥38 on type four by the class J comparison including its exceptional pairs. For all 27 records requiring this test, all in I, integer multiplicities give a sum of these floors exceeding 92 times maximum incidence. To find both kinds of integer certificates the checker repeatedly selects a cut maximizing floor divided by the sum of point prices 2^j, where j is the point's multiplicity so far. Only the final exact inequality matters.

At c=256 we have b≤28. Each type-four cut has a section with dᵢ≤32, hence a≥28 including the exception (28,32). All 28 points must belong to every such inactive flat. Their intersection has size at most eight, checked on the core with a factor eight for the free bits. This completes both exclusions.

Run in this directory with GNU C++17, Python 3.10 or newer, NumPy 2 or newer, and assertions enabled.

    g++ -O3 -std=c++17 check_phase576.cpp -o /tmp/phases608
    g++ -O3 -std=c++17 nine608hi_cost.cpp -o /tmp/cost608
    python3 check_nine608hi.py /tmp/phases608 /tmp/cost608
