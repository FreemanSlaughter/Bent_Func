# Excluding the three disjoint triples at 592

Translate each of the three triples so that its distinguished point has all three coordinates one. The degree-nine residue model under consideration becomes

    T = x₁x₂x₃ + y₁y₂y₃ + z₁z₂z₃,

with two more free bits. Its weight is 592. The proof below excludes this entire affine class, allowing every odd phase with the same cubic part.

## Phase list and budget

Use the [phase enumeration](phase576.md) with nine core bits. In each triple the elementary additions of one coordinate to another, centered at the distinguished point, preserve T. Give the generator their linear parts, acting on covectors. These involutions suffice for the reduction. Their constant terms affect only lower terms of the quadratic difference q+T and can be ignored. As before, split off k nonsingular pairs on the free bits, retain independent coupling forms for the free radical, and reduce the remaining core quadratic modulo products involving coupling forms and contractions of the cubic part. The generator covers 2970 records. Its preliminary spectral test at d₀=254 and d₁≥36 leaves 2697. We use its executable without asking for any nine-bit cut statistics.

With the same notation b,c for the inactive B weight and the C weight, we now have

    d₀ ≥ 260+3b/4,    d₁ ≥ 3c/4,
    d₀+d₁ ≤ S(1024+d₀/2)/128−32.

In fact the basic contribution to d₀ is 7·592/16=259 before counting the mandatory zero. Also c≥80 since the three disjoint triples give a nonzero [third divided power](../spectral/cubic.md). The upper bound on d₁ decreases with even d₀ as before, so the preliminary spectral test remains valid. For each even c≥80 scan even d₀ starting at 260 to find an upper bound on b. The [checker](check_triples592.py) verifies the bounds of its scan and retains 2618 records.

## Eight-section cuts

Choose in each triple a plane that misses the distinguished point. The product with the two free bits is an inactive eight-flat. There are 7³=343 choices. Each point occurs in at most 4³=64, since in one triple a point other than the distinguished one is separated from it by four masks. On all eight parallel sections the phase q is quadratic or lower. Use exactly the [class J comparison](nine576j.md). For each cut and trial c take the minimum possible B weight on the inactive section from the eight half-ranks. Bound b below by the maximum of these floors and by their sum divided by 64. Only 173 records remain, all with upper bounds m≤162 on c.

## A quartic obstruction

For each remaining record the checker finds a cut on which the eight divided squares Gᵢ of the phase polars are distinct, together with the following obstructions. The C words have fourth parts K+Gᵢ for a common K. A positive weight is at least 16, and if below 24 it is 16 with fourth part a decomposable volume.

If word i vanishes, all others are positive. Each j such that Gᵢ+Gⱼ has multiplication rank above four on linear forms costs at least 24, since a volume has multiplication rank four. This gives the lower bound 112 plus eight times the number of such j. Each of the eight bounds exceeds m.

With all words positive at least ⌈(192−m)/8⌉ must weigh 16. In every label subset of that size the checker verifies a pair i,j for which Gᵢ+Gⱼ cannot be a sum of two volumes. Indeed multiplication on two-forms has rank six for a single volume, so rank above twelve excludes a sum. Also at multiplication rank eight on linear forms, use the [complementary-volume test](nine576j.md), including the count of thirty contractions. If m<128 then positivity by itself is impossible. This exhausts the records.

Run with Python 3.10 or newer, NumPy 2 or newer, GCC and assertions enabled.

    g++ -O3 -std=c++17 check_phase576.cpp -o /tmp/phases592
    python3 check_triples592.py /tmp/phases592
