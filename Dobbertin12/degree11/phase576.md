# Quadratic sections at weight 576

Take the [ten classes](nine576.md) of degree-nine residue words T. The following computation gives a phase cover for A through I, and eliminates F. The [derivative argument](phase576last.md) eliminates A through E.

## Phase cover

Use [the two Walsh halves](typeii512.md). With q the odd phase, r=(−1)^q, let

    B=(Y₀−2T)/4 mod 2,     C=(Y₁−r)/4 mod 2,
    b=wt(B on T=0),        c=wt C,        e=3c+4z₁.

As usual z₀ counts zeros of Y₀, z₁ counts occurrences of Y₁=r and j counts positions on T=1 with |Y₀|=2. The [defects](../spectral/cubic.md) and [minimum exclusion](../spectral/minimum.md) give

    d₀=252+3b/4+j/2+z₀,     d₁=e/4,     z₀≥1,     c≥48,
    d₀+d₁ ≤ S(1024+d₀/2)/128−32.

Here d₀ is even, hence at least 254, and S sums the largest absolute unnormalized Walsh coefficients of r. The bound on d₁ decreases with d₀ by Parseval, since the 1025th magnitude is at most 64. Both b,c are even by degree, or for b by integrality of d₀.

Use rows 1,3,4,6,7,10,11,12,13 in the model table. The first d variables are z,u,a,b,c,… in that order from the low bit, through the last letter in the model. Distinguish coordinate names from weights. As in [the earlier phase search](nine544.md), q differs from T by a quadratic or lower word. Remove affine terms by modulation. Split off k nonsingular pairs on the 11−d free variables and shift the pairs to remove their mixed terms. Couple ℓ further free variables to independent core covectors v. Necessarily 2k+ℓ≥9−d as otherwise r has at most 256 nonzero coefficients, so Cauchy–Schwarz gives d₀+d₁≤224.

The [generator](check_phase576.cpp) enumerates coupling spaces by adjoining increasing least representatives of cosets modulo the preceding span. The greedy basis of every space occurs. The [driver](check_phase576.py) supplies affine symmetries of T. Whenever a derivative in direction t is supported on a level a·x=ε for a nonzero mask a, the map

    x ↦ x+t(a·x+ε)

preserves T and is involutory by a·t=0. Detect this by comparing the absolute Walsh sum of the derivative indicator at a with its weight. The generator takes orbits of spaces under the induced covector changes, checking the count against the Gaussian coefficient.

For each retained space use binary elimination on the core quadratic monomials, ordered by increasing larger index and then smaller index. Remove products of coupling forms with arbitrary linear forms by shearing free coordinates. Remove contractions of the cubic top of T by independent translation of the odd half. Encode the remaining coefficients in their original positions by a mask g. For further reduction keep maps from the initial space to each orbit member and their inverses. Traversing an orbit edge and returning by the inverse map of the endpoint yields a stabilizer element. Use a fixed seeded selection of products of such elements. Each acts on the quadratic difference by its linear part followed by reduction, as T itself is preserved by the affine map. The choice affects only repetition. The generator visits every reduced mask or a representative in the same orbit. Each output record lists k,g,v followed by spectral data in units of 16 and the section half-ranks.

Reject records failing the defect inequality at (254,36). For each other record scan even d₀ from 254 to 698, checking failure by the endpoint. For each d₀ bound b by 4(d₀−253)/3 and e by the spectral inequality. In case the magnitudes are 0 and 64 with an unused direction, apply also the [pair moment](typeii512.md). On the ten-bit quotient put D,E equal to the derivatives of B,C along that direction. The same calculation as (1) there, with basic defect increased by 28, gives

    7288−30b−9e ≥ c−wt E + wt(D on T=0) + 9 wt(1+D on T=1)
                   + 12j + 40(z₀−1).

Thus in that case scan even b with e≤min(908−3b,(7288−30b)/9), requiring e≥144.

## Nine-dimensional sections

Use the cuts specified by the driver, fixing two independent core masks on levels where T vanishes identically. This is detected by averaging the four Walsh coefficients with signs. The cut counts are 13,7,7,7,7,6,2,2,1. Each of the four parallel sections of T and q is quadratic or lower. Let Zᵢ,Pᵢ be their polars. Write m for the weight of B on the inactive section and aᵢ for the four C weights. By [the section comparison](planes448.md) all these words have degree at most four, and for common K the sections of B,C have fourth parts K+Γ(Zᵢ), K+Γ(Pᵢ), respectively. Here Γ is the divided square.

The [cost checker](phase576bounds.cpp) uses the following necessary tests.

* All five weights belong to 0,32,48,56,60 or the even integers at least 64. For a=aᵢ at half-rank t of Pᵢ up to three require m+a−ma/256 at least 0,0,32,64 respectively. At t=4 with one weight zero the other must be 92,108 or at least 112. With both positive require m+a≥124 or the unordered exception (32,80),(32,88),(56,64).
* Charge a zero word at t=3,4 at least 8,20 occurrences of Y₁=r respectively. At t=4 charge weights 32,48,56 at least 8,6,3 occurrences respectively, weakening the last bound to keep the resulting cost monotone.
* For any two C words use [the multiplication ranks](nine544.md) of Γ(Pᵢ)+Γ(Pⱼ). If this form is nonzero with ranks r₁,r₂ in degrees one and two, the sum of the words after any translation of one weighs at least 2(1+r₁+r₂). Round this up to the weight list above. The mean aᵢ+aⱼ−aᵢaⱼ/256 must reach that value.

For each m minimize e using these charges, trying the first three weights and taking the least feasible fourth. The costs 3a plus four times the charge are nondecreasing. It suffices to try m through 124 where the individual tests impose no restrictions. Weights above 128 can be replaced by 128 since every pair threshold is at most 92 and the resulting means are at least 128. Thus for each upper bound on e we get a lower bound on every m. Bound b below by each m and by their sum divided by the maximum incidence of the inactive flats, respectively 7,4,4,4,4,6,2,2,1.

In F all points except one 32-point fiber have incidence at most two, verified directly. Thus Σm≤2b+128. In A there are two groups of six noncentral cuts as in [the thirteen-cut argument](typei512.md). Each group fixes u=0 or z=0 and runs over the six other planes in the corresponding triple avoiding its active point. The identical incidence argument gives b≥max(s,t)/4+min(s,t)/12 for sums s,t of the two groups.

| Class | Cover | Spectral test | Joint section costs | Extra incidence |
|---|---:|---:|---:|---:|
| A |327|202|6|3|
| B |1348|850|53|53|
| C |9155|6055|563|563|
| D |13077|8941|257|257|
| E |3577|2736|30|30|
| F |8279|5330|399|0|
| G |11648|7920|636|636|
| H |71746|51272|5401|5401|
| I |7672|5794|835|835|

The .short files list k,g and the coupling masks after this last column, before the [remaining tests](phase576last.md). Equivalent records can repeat. Run with GCC, Python 3.10 or later and NumPy 2, assertions enabled.

    mkdir -p /tmp/phase576
    g++ -O3 -std=c++17 check_phase576.cpp -o /tmp/phase576/generate
    g++ -O3 -std=c++17 -fPIC -shared phase576bounds.cpp -o /tmp/phase576/cost.so
    python3 check_phase576.py /tmp/phase576/generate /tmp/phase576/cost.so /tmp/phase576
