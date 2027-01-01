# Excluding eight disjoint-triples models at weight 640

We exclude IDs 0 through 5, 7 and 8 of the [twelve models](triples640.md). The [checker](check_smalltriples640.py) uses the [phase generator](check_phase576.cpp) and [section helper](nine608hi_cost.cpp) unchanged.

## Phase cover and incidence

Use the [phase notation and covering argument](phase576.md), including derivative symmetries and reduction by shears and contractions. The core dimension is seven for IDs 0–2 and eight otherwise, using the coordinate order in the classification. With seven core bits, after generating phases, move the first coupled bit into position eight. With no coupling use an unused bit if possible, and otherwise take one coordinate of a free pair. Put any remaining free pairs first among the last three bits.

The [defect bound](nine624e.md) with basic defect 7·640/16=280 and the mandatory zero gives

    d₀ ≥ 281+3b/4,    e=3c+4z₁,    e ≤ S(1024+d₀/2)/32−128−4d₀.

Here S sums the largest absolute Walsh magnitudes of the phase sign. The generator uses the relaxed test at d₀=254 and e=144. Scan even d₀ from 282 through 1000, checking decrease of the bound, failure at 1000 and c<384. Decrease continues by Parseval since the 1025th magnitude is at most 64. Take the largest permitted b at each even c from 48 through 382 using e≥3c.

As in the [comparison at 608](nine608hi.md), enumerate the cuts by three-dimensional normal spaces on eight bits having an inactive five-flat among their parallel sections. Each such cut has just one. Adjoin the three free coordinates. Use the [class J](nine576j.md) table to bound the inactive B weight a from the eight ranks of the phase polars Pᵢ and the bound on c. Write y for the vector of floors, A for the incidence matrix of inactive sections on the core and w for the [integer weights](smalltriples640.json). Require

    max y ≤ b,    w·y ≤ b max(wA).

If the most frequent divided square Γ(Pᵢ) on a cut has multiplicity m, at most m sections of C can vanish. Thus c≥16(8−m). Counts include possible repetitions.

| ID | Cuts | Cover | Generator | Defect | Incidence | Multiplicity |
|---:|---:|---:|---:|---:|---:|---:|
|0|255|160764|113216|113216|1949|0|
|1|321|11634|7933|7906|432|88|
|2|283|65868|45748|45709|1505|51|
|3|294|3997|2901|2839|247|25|
|4|174|83102|63165|61584|4501|181|
|5|118|720063|532516|522311|247574|3003|
|7|143|252618|188445|182603|69283|1226|
|8|100|2228442|1626915|1599810|817861|7918|

Starting at ID 3 apply the [fourth-part pair tests at 608](nine608hi.md) through the smaller of 158 and the current c cap. When they exclude every weight through this threshold require c≥160. The remaining records have 1024 Walsh magnitudes equal to 64 and all others zero, and no free pair.

For an unused bit the phase is bent on the quotient. The [pair moment](typeii512.md) gives 30b+9e≤6168 since raising the basic defect to 280 subtracts 40·56 from 8408 and the active-pair count remains nonnegative. Scan b from 0 to 205. With full coupling use e≤1920−4d₀ and b≤4(d₀−281)/3 for even d₀ from 282 through 446. At 448 the bound on e falls below 144.

Require e at least three times the lower bound on c. Recompute floors by the [charge table at 624](nine624e.md) and the upper bound on e. In rank six charge a zero C word by 16, in rank eight charge weights 0,16,24,28 by 40,64,84,90 respectively, and otherwise charge three times the weight.

## Using a coupled direction twice

Consider a cut with all eight ranks six. Assume a nonzero combination ν of the three independent free coupling masks vanishes on the cut direction. The corresponding free direction h lies in every radical. As in the [final argument at 624](last624e.md), the derivative of C along h has degree at most four and fourth part T₃ν, using exterior multiplication. Indeed after a free basis change and affine modulation the phase terms involving h are hν. The degree-five terms involving h in the sign modulo eight arise from products with cubic terms. The Y₁ lift contributes no such terms. The cubic top T₃ has no linear factor, since restriction to u=0 gives two disjoint triples, a factorless form. A factor would either vanish under restriction, killing that sum, or give a factor there. The derivative therefore weighs at least 128 on eleven bits.

Write dᵢ for the eight C weights. Here c≤264. If a=0 every dᵢ is at least 32 and therefore at most 40. By [rigidity](last448.md) after adjoining one dummy bit, all eight sections ignore h, a contradiction. This gives a≥16.

**If e<624 we have a≥24.** Otherwise a=16. By the [translation comparison](last624e.md) each dᵢ is at least 24, and whenever dᵢ<32 the weight equals 24 and the section ignores its polar radical. Since c<208, at most one dᵢ can be at least 32. Even that one has weight below 208−7·24=40. The derivative then has support of size below 80, contradicting the lower bound 128.

Finally, on every cut with all eight ranks six let m be the largest multiplicity of a radical. By the [small-weight argument at 624](last624e.md), for a=24 one needs c≥224−12m, and for a=16,28,30 one needs c≥192. At a=0 one needs c≥256. Thus for e<576 and e<3(224−12m) strengthen the floor to 32.

## Counts

The columns after “Full” give exclusions by successive tests. After each floor improvement repeat the incidence test. In the final column choose additional nonnegative integer multipliers p by the greedy procedure at 608 and verify p·y>b max(pA). For identical consecutive floors check the largest b only.

| ID | Unused | Full | Charges | Coupled direction | Radical multiplicity | Extra incidence |
|---:|---:|---:|---:|---:|---:|---:|
|1|18|70|36|0|51|1|
|2|33|18|42|0|9|0|
|3|4|8|10|0|1|1|
|4|17|14|17|14|0|0|
|5|3|79|22|30|27|3|
|7|2|26|8|4|15|1|
|8|0|176|46|14|81|35|

Run with assertions enabled and NumPy 2 or later.

    g++ -O3 -march=native -std=c++17 check_phase576.cpp -o /tmp/phases640
    g++ -O3 -march=native -std=c++17 nine608hi_cost.cpp -o /tmp/cost640
    python3 check_smalltriples640.py /tmp/phases640 /tmp/cost640
