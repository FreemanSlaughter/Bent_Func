# The disjoint-triples model at weight 624

We classify the case in which a lightest hyperplane section has weight 224 and is a sum of disjoint triple indicators. The only affine class has representative

    T = δ(x)+δ(y)+u[ab+(1+x₁)(1+y₁)],

where δ is the zero indicator on a triple, x,y are triples, u,a,b are independent bits and two bits are free. Equivalently, in new coordinates it is ABC+Aab+Bcd+Cef. This is class E of the [624 list](nine624.md). We reduce it to 39 phase records for the final comparison.

## Classification

Place the lightest section at u=0 and take T₀=δ(x)+δ(y). The parallel section T₁ differs from T₀ by a quadratic or lower word, and its sign sum is 1024−2(624−224)=224. As in the [classification at 608](nine608hi.md), split off k nonsingular pairs on the four extra variables, shifting the pairs to remove mixed terms. Let ℓ remaining bits couple to independent affine forms on the triples. A free linear term on any uncoupled bit is impossible by the sign sum. Summing over the four extra bits restricts x,y to the common zero set of the ℓ forms. The residual sign sum on 6−ℓ bits is 224/2^(4−k)=14·2^k. Thus k+ℓ≤2.

For k+ℓ=2 the residual weight is 2^k on 4+k bits, less than the cubic minimum. For k=0 the weight on at least four bits is odd, impossible by degree. Hence k=1 and ℓ=0. Take ab as the pair and require sign sum 28 on the six remaining bits.

By translations of the two triples on the second label remove internal quadratic terms of the correction. These translations extend affinely by adding multiples of u, and suffice since contraction of a triple gives all internal pairs. Up to its constant the remaining word is

    δ(x)+δ(y)+xᵗMy+α·x+β·y.

Let H be the sign sum without the two indicators. Restoring them changes the sum to H−16[α=0]−16[β=0]+4 by summing on the two axes and adding back the intersection. This must be ±28. Here H is zero or ±2^(6−rank M) by summing first in y. If either mask vanishes then H is nonnegative, and if both vanish H is positive. The only possibility is both masks nonzero and H=−32, giving −28 before the constant. Thus M has rank one. By independent changes in the triples take the mixed term as x₁y₁. The masks must be x₁ and y₁ for H to be nonzero, and the constant is one. This gives E. The [checker](check_nine624e.py) verifies weight 624 and maximum nonconstant Walsh magnitude 352, hence minimum section weight 224.

## Phase cover and first comparisons

Use B,C,b,c,z₁,e from [the phase comparison](phase576.md). Distinguish these weights from coordinate letters. With S the sums of the largest absolute Walsh magnitudes of the phase sign,

    d₀ ≥ 274+3b/4,    d₁=e/4,    e=3c+4z₁,    c≥48,
    e ≤ S(1024+d₀/2)/32 −128−4d₀.

Here 7·624/16=273 before the mandatory zero. The upper bound decreases with even d₀ by Parseval. Scan from 274 through 1000 and check monotonicity and failure at the endpoint. Initially ignore z₁, bounding b for each even c. The [generator at 576](check_phase576.cpp) applies a weaker first test at d₀=254,d₁=36. Use the same phase cover, with x₁,x₂,x₃,y₁,y₂,y₃,u,a,b in this order starting from the low bit. Use the derivative symmetries of T, the free-variable reduction, and the quotient by shears and contractions as there.

The checker enumerates all 788035 three-dimensional normal spaces on the nine core bits. The 127 with an inactive six-flat each have just one. Adjoin the two free coordinates to get inactive eight-flats, each in a cut into eight parallel sections. Let A be the 127 by 512 incidence matrix on the core. Select the 108 rows containing some point of total incidence 16. The maximum column sum in the selected rows is 27.

For each cut write a for the B weight on its inactive section, dᵢ for the eight C weights, and hᵢ for the half-ranks of the eight phase polars Pᵢ. The [class J comparison](nine576j.md) supplies the section weight list and necessary pair tests on (a,dᵢ). It also gives fourth parts K for the inactive B word and K+Gᵢ for the C words, with Gᵢ=Γ(Pᵢ) the divided square. The [cost helper](nine624e_cost.cpp) finds the least possible a from the eight individual minima for dᵢ and the upper limit on their sum. Each floor must be at most b, and the sum on the selected rows must be at most 27b. For a cut on which the largest multiplicity among Gᵢ is m at most m sections can vanish, giving c≥16(8−m).

| Phase cover | Generator test | Defect | Incidence | Multiplicities |
|---:|---:|---:|---:|---:|
|150571|132035|131534|76267|20514|

Use the [small-weight comparisons at 608](nine608hi.md) on the fourth parts. For each record the checker finds a cut excluding all c up to the smaller of 158 and its current upper limit. If a word is zero, charge each nonzero difference at least 16 or at least 24 when its multiplication rank on linear forms exceeds four. Otherwise pair labels differing by a fixed nonzero mask. Two words of weight 16 have a sum of multiplication rank at most twelve on two-forms. Thus a pair exceeding that rank costs at least 40, and every pair costs at least 32. This leaves 3011 records with c≥160.

## Counting the positions with Y₁=r

The cost of a section of weight d with z positions where Y₁ agrees with the phase sign r is 3d+4z. Use the following lower bounds for z, using zero in unlisted cases.

| Phase rank | d | z at least |
|---:|---:|---:|
|6|0|4|
|8|0|10|
|8|16|5|
|8|24|3|
|8|28|2|

For zero words use the [zero indicator bound](../spectral/zero.md) on nonsingular sections. On a nonsingular six-flat a zero C word gives at least one such position by the degree-six coefficient. For rank eight any affine hyperplane where C vanishes therefore contributes at least two, by splitting along a complement to its restricted polar radical. With two independent affine factors in the support condition, the three hyperplanes opposite to their prescribed values and their sum contribute at least three in total, since no point occurs more than twice. By Kasami–Tokura this applies at weight 24 and at weight 28 of the two-factor type. All words at weight 28 have at least one such factor.

For weight 16 in rank eight use coordinates where C indicates the four-flat x₁=x₂=x₃=x₄=0. Consider the integer expression reduced modulo two

    V=1+(Y₁−r−4C)/8.

Off that flat V is exactly the indicator counted by z, by the allowed values of Y₁. The integer polynomial of C has degree four in these coordinates. Thus V has degree at most six with sixth part Γ₃(P), as in the zero indicator argument. On the support of V the eight linear coordinate evaluations have nonsingular Gram matrix over the binary field. Indeed in paired coordinates the matrix exchanges the partners in each of the four pairs, and adding constants to linear forms does not change the Gram matrix by degree. The first four coordinate evaluations are independent, have even weight, and vanish on the four-flat. This gives four independent even vectors of length z, so z≥5.

Rescan the b and e bounds for each even d₀. Use the same individual minima on dᵢ, replacing their charges at rank eight by 40,64,84,90 for weights 0,16,24,28 respectively. This slightly weakens the table so the costs remain nondecreasing. Charge zero in rank six by 16. Compute the floor for a on each cut using these eight minima and the upper bound on e. Run the two incidence tests again.

## Pair comparisons

For a fourth form D let R₁,R₂ be its exterior multiplication ranks on linear and quadratic forms. For D nonzero every eight-bit word with that fourth part and no higher terms has weight at least 2+2R₁+R₂ by the [support pairing argument](nine544mixed.md). Indeed on the support, evaluations through degree two span at least 1+R₁+R₂ dimensions, by pairing successively against degrees four, three and two. The affine evaluations have dimension at least 1+R₁ and are orthogonal to this span by degree.

For any cut used below, first try each possible zero C section i. The other fourth parts would equal D=Gᵢ+Gⱼ. The checker minimizes each charge over the weight list subject to the support bound. In each selected cut the resulting sum reaches the claimed lower bound. For the case without a zero the following two pair rules suffice.

The possible fourth parts at positive weights below 32 have the following ranks, computed on the representatives by the checker. Coordinates in each row are independent.

| Weight | Fourth part | R₂ |
|---:|---|---:|
|16|abcd|6|
|24|ab(cd+ef)|10|
|28|ab(cd+ef+gh)|14|
|28|a(bcd+efg)|12|
|30|abcd+efgh|12|

These are the [Kasami–Tokura forms](cubicfactor.md). Multiplication ranks are subadditive.

**Two ranks eight.** If R₂(Gᵢ+Gⱼ)≥20 the charge of this pair is at least 164. When both weights are at least 24 each costs at least 84. A weight of 16 costs at least 68 and the partner needs R₂≥14. The partner therefore has weight at least 32 or is the two-factor type of weight 28. Both cost at least 96.

**Ranks six and eight.** If R₂(Gᵢ+Gⱼ)≥22 the pair costs at least 150. With both weights at least 24 the charge is at least 72+84. If a weight equals 16 the partner needs R₂≥16 and hence weight at least 32. The only case requiring further work has weight 16 in rank six and 32 in rank eight.

In that case the partner's fourth part has R₁≤7 by the support bound. Thus it has a linear factor. On the two levels of that factor the partner has degree at most three. If both restrictions are nonzero each must weigh 16 by the cubic minimum on seven bits, and both cubic tops are volumes. The original fourth part is then the factor times the sum of the two triples, giving R₂≤12. This contradicts R₂≥16. So the partner vanishes on an affine hyperplane, giving z≥2. The charge is at least 48+96+8=152.

## Remaining counts

Of the 3011 records, 2723 have a cut with eight phase ranks eight. For each the checker verifies a pairing by a common nonzero label difference meeting the first rule, giving e≥656. Even requiring just e≥512 in the rescan gives an upper bound of 644 whenever any values survive. Thus all 2723 are excluded.

Of the remaining 288, exactly 270 have a cut with four ranks six and four ranks eight and a pairing meeting the second rule. Thus e≥600 there. The other 18 have no rank eight and retain e≥480. For 249 of the 270 the rescan gives an upper bound below 768. For each possible remaining e bound at least 600 in these records, let Y be the vector of 127 floors and b* the associated upper bound on b. The first test seeks a nonnegative integer vector p satisfying

    pY > b* max(pA).

This is impossible by incidence. The checker chooses the next cut by an integer approximation of the ratio of the sum of the point prices 2^j to the cut floor, where j is the multiplicity so far. Only the exact final inequality matters. When consecutive floor vectors agree, use the largest b*. There are 105 comparisons. In six of them use the more general certificate with a positive integer n and a nonnegative integer row p,

    pY − 4 Σ max(0,(pA)ᵢ−n) > b* n.

Indeed each core point supports at most four points of B. The checker stores these six rows as hexadecimal digits and verifies the inequalities on the actual cuts.

The output file contains 39 records for the final test. Its eight columns give the index after the charge scan, a spectrum identifier, the quadratic mask, the number of free pairs, two free coupling masks, and the least and greatest surviving e bounds before the pair rule. All 21 records of spectrum identifier 1062 require e≥600, and all 18 others require e≥480. Run with GNU C++17, Python 3.10 or later, NumPy 2 or later and assertions enabled.

    g++ -O3 -march=native -std=c++17 check_phase576.cpp -o /tmp/phases624
    g++ -O3 -march=native -std=c++17 nine624e_cost.cpp -o /tmp/cost624
    python3 check_nine624e.py /tmp/phases624 /tmp/cost624 /tmp/final39.txt
