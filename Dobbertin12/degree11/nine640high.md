# Degree nine at 640 with residue ranks 4,6,6

Take T=zP+uQ with P=ab+cd. The six [classified models](pencil640.md) treated here use the following Q in order.

| Model | Q |
|---|---|
|U15|ab+eh+fg|
|U16|ah+cg+ef|
|U17|ag+bf+ce|
|U18|ag+bc+ef|
|U19|af+bd+ce|
|U19b|ab+ad+bc+ef|

Use the [degree-nine notation](phase576.md) and the [four-section comparison](nine608fg.md). On labels i=z+2u the four residue weights are 0,192,224,224. Denote the residue and phase polars by Zᵢ and Pᵢ, respectively, and put Gᵢ=Γ(Pᵢ). The fourth parts on B and C are K+Γ(Zᵢ) and K+Gᵢ, respectively. Write A for the weight of B on label zero, dᵢ for the weight of C on label i, βᵢ for the weight of B where T vanishes on label i>0, and β for their sum. Thus b=A+β and c=Σ dᵢ. Coordinate b in the table is separate from this count.

## Phase cover

Use the [two-stage orbit enumeration](phase608.md) with core coordinates z,u,a,b,c,… through the final displayed letter. The [generator](nine640high_gen.cpp) uses the derivative symmetries and projects first to the quadratic monomials involving neither label bit, after quotienting by coupling shears and translations. The actions on this projection are checked to be well defined. For the [defect comparison](phase624.md) use

    d₀ ≥ 281+3b/4,    d₀ even,    144 ≤ e=3c+4z₁ ≤ S(1024+d₀/2)/32−128−4d₀.

The generator tests d₀=282. The [filter](nine640high_filter.cpp) scans through 698 and applies the [joint costs](phase576.md) on the four sections. The interval suffices by Cauchy–Schwarz even with the full sum of magnitudes. With an unused coordinate and 1024 magnitudes of 64, the [pair moment](typeii512.md) gives 30b+9e≤6168 since 40·56 is deducted from 8408. With this spectrum, regardless of unused coordinates, we have 3b+e≤796, hence b+c≤265.

| Class | Cover | Spectrum | Joint | Coupled | Small | Larger |
|---|---:|---:|---:|---:|---:|---:|
|U15|118088|113587|358|348|0|0|
|U16|2147694|2026318|5103|3774|0|38|
|U17|2803509|2109826|11275|11048|4|60|
|U18|523872|440012|2610|2586|0|0|
|U19|546575|396950|3297|3297|0|0|
|U19b|537414|390598|2056|2056|0|0|

The first two columns count records through generation and the initial spectral test. The next counts records passing the joint costs. The coupled column is disposed of directly below. Of all other records, only the final two columns survive the additional incidence tests, and these are eliminated in the last two arguments. Counts refer to a cover, so equivalent cases may repeat.

## Coupled records

This column requires the indicated 1024 magnitudes of 64, all phase ranks at least six, and a free direction h coupled to a nonzero linear form in the labels alone. Write a₁,a₂ for the exterior multiplication ranks in degrees one and two of D=Gᵢ+Gⱼ. The [checker](check_nine640high.py) verifies a₁≥7 for every pair of distinct labels and

    a₁≥8,    1+a₁+a₂≥28

for every cross pair, meaning one label in {0,1} and the other in {2,3}.

Apply the [stationary-direction argument at 608](nine608fg.md) to h. The only changes are the two rank-six residue labels. For a lower bound t>0 on the two derivative half-ranks at label i, charge U₁(t)=80−128/2ᵗ and U₂(t)=U₃(t)=72−128/2ᵗ, raising the latter two values to 24 at t=1 since the two half-ranks then sum to at least three. Use zero for t≤0. If j is the nonzero label killed by the coupling, the sum of the four C derivative half-ranks is at least 2 for j=1 and 3 otherwise. At A=0 one varying section costs at least 96 if it alone varies, or two varying sections cost at least 88 each by [rigidity](last448.md), on top of the minimum of 64 on every other section. For positive A the same five half-rank scan as at 608 gives minima for b+c of 304,288 for j=1 and 320,304 otherwise, respectively without and with a C zero. Indeed at most one zero is possible and all its partners weigh at least 48 by a₁≥7.

Consequently contraction by h gives the same nonzero cubic on all eight fourth parts. The [common cubic calculation](nine608fg.md) on each pair of nonzero residue labels again gives ranks 128 and 72 before and after deleting the 56 shared cubic columns. Thus at least two B derivatives are nonzero on their inactive sets. The degree-five minimum on eight bits gives β≥16, hence A+c≤249.

* At A=32 the [invariance test](class0.md) and individual rank-eight bound force every dᵢ≥64.
* At A=48 all dᵢ≥56 by the [factor-plane comparison](phase608.md). At A=60 the [support argument](nine576gh.md) gives the same conclusion.
* At A=56 all dᵢ≥48, so they must all equal 48. Each phase polar then has rank six. The same support argument identifies each polar image with the intersection of the support space of K and the annihilator of h. For a cross pair with a₁=9 the two weights of 48 are already impossible by the common contraction and intersecting factor planes. If a₁=8, the two equal polar images give odd multiplication rank as in the support argument, again impossible.
* At A≥64 we need c≤185. Thus one dᵢ equals 32. No two can equal 32 since two volumes with a common nonzero contraction share three factors, contradicting a₁≥7. For the two cross partners the [projection bound](nine544mixed.md) gives weights at least 2(1+a₁+a₂)≥56. Thus c≥32+48+2·56=192.

All alternatives fail.

## Additional incidence tests

For every record outside the coupled column use the sixty inactive eight-flats from label 1 in the [608 calculation](nine608fg.md). For the fifteen zero planes of ab+cd, extend by five bits and join each to its four parallel translates on label zero. The [eight-flat floors](nine576j.md) sum to at most 24b−9A. Each floor is at most b. For each candidate A use the maximum and the sum divided by six of the fifteen numbers

    max(0, ceil((S−A)/4)),

where S is the sum over the four translates. Both lower-bound β₁. Check the joint section costs at that A and the pair moment when applicable. For A=0, K=0, so both products Bᵢ(1+Tᵢ) at i=2,3 have nonzero sixth part ZᵢΓ(Zᵢ) by rank six. Each costs at least eight. All survivors have four phase ranks six and exactly 1024 spectral magnitudes of 64.

## Small residuals

Here c≤148 and each difference D has a₁≥8. A zero C section forces the other three to have weight at least 56, since quartics of weights 32 and 48 have respectively four and two independent factors. If all four are positive then at least three weigh 32. This gives a cross pair of volumes. But for every cross difference the checker contracts along all nonzero directions and finds no contraction supported on exactly three covectors. Two distinct volumes would give one by killing just one volume. This excludes the small residuals.

## Larger residuals

First β≥16. Otherwise at least two βᵢ vanish by the minimum of the degree-six products Bᵢ(1+Tᵢ). On each such label

    K ∈ Γ(Zᵢ) + Zᵢ ∧ Λ².

Indeed the image of multiplication by Zᵢ on quadratic parts is contained in the possible fourth parts of quartics vanishing at Tᵢ=0, by multiplying quadratic words by Tᵢ. The checker verifies equality of dimensions. For the latter dimension take 126 minus the rank increase when quartic monomials are added to the evaluation matrix of all monomials of degrees through three at these points. Binary elimination on the three pairs of labels gives only 32 candidates in U16 and 1024 in U17, counted with multiplicity. For each the sum of the [multiplication-rank lower bounds](nine544.md) for K and all four K+Gᵢ exceeds 265. Thus A+c≤249.

Write Wᵢ for the six-dimensional image of Pᵢ. The checker verifies that these spaces are distinct, that a₁≥8 for every difference, that each cross pair spans eight dimensions, and that every triple intersection has dimension at most four. For each cross pair the difference D has support dimension eight and ranks (a₁,a₂)=(9,28). This gives two useful tests.

1. If dᵢ=0, both cross partners have weight at least 2(1+9+28)=76.
2. If dᵢ=32, both cross partners have weight at least 64. To prove this, project the nine covectors onto the eight-dimensional support space of D, identically there. The second multiplication rank of D on that space is 28−8=20, since the products involving the ninth coordinate contribute its first rank on eight covectors. A volume contributes at most six to the second rank after projection. A sum of two volumes contributes at most twelve. Thus a cross partner below 64 would have to be one of the [low quartic types](cubicfactor.md) with at least two independent factors, since the other types are sums of at most two volumes. For any nonzero factor λ of that partner, D modulo λ would be zero or a volume. But the checker tries all 511 covectors and finds at most one giving a projection of support dimension at most four.

We conclude by the possible A.

* At A=0 the four weights are at least 64. At A=32 every dᵢ≥48 by the individual comparison. At least three are below 64, since two reaching 64 would give c≥224. For each of those three the [invariance test](class0.md) applies along every radical direction of Pᵢ. Hence the volume K is supported on the corresponding triple intersection. When its dimension is four there is a unique such volume. The same multiplication-rank check on K and K+Gᵢ gives total greater than 249.
* For A=48,56,60 a C zero is impossible. A C weight of 32 would again force both words to ignore the full phase radical, so A is a multiple of sixteen by even weight on six bits. Only A=48 is possible and the six-dimensional support of K would equal Wᵢ. The Wᵢ are distinct so there is at most one such C weight. The cross test gives A+c≥48+32+48+2·64=256.
* Thus in these three cases all dᵢ≥48. At A=48 there can be at most one partner of weight 48. Indeed along any radical direction the common contraction of these two tops must vanish by the same factor-plane argument as in the coupled case. Thus K is supported on Wᵢ, and has support dimension six. The resulting bound c≥48+3·56 is too large. At A=60 even four weights of 48 are too large.
* At A=56 every dᵢ must equal 48. The support of K has dimension seven or eight by the low-weight forms. For each i some radical direction of Pᵢ therefore gives a nonzero contraction. Apply the [support argument](nine576gh.md) to that direction and the two terms K and K+Gᵢ. This part of the argument needs only a common nonzero contraction of these two terms. It gives support dimension seven for K and containment of Wᵢ in that support, impossible for a cross pair.
* For A≥64 we need c≤185. A C zero costs at least 2·76+48 by the cross test and a₁≥8 for the remaining partner. A C weight of 32 without a zero costs at least 2·64+2·32. Four weights at least 48 are likewise impossible.

Run with GNU C++17, Python 3.10 or later, NumPy 2 and assertions enabled, in the degree-eleven directory.

    mkdir -p /tmp/nine640high
    g++ -O3 -march=native -std=c++17 nine640high_gen.cpp -o /tmp/nine640high/gen
    g++ -O3 -march=native -std=c++17 nine640high_filter.cpp -o /tmp/nine640high/filter
    g++ -O3 -march=native -std=c++17 -fPIC -shared nine640high_filter.cpp -o /tmp/nine640high/cost.so
    python3 check_nine640high.py /tmp/nine640high/gen /tmp/nine640high/filter /tmp/nine640high/cost.so /tmp/nine640high
