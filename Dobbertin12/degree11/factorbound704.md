# Excluding the remaining cubic derivatives below 256 at weight 704

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

For the **109 ten-coordinate boundary models**, the lighter of U and U+T has weight at least **256**. The [transverse argument](dc704.md) already removed weights below 192. We now exclude 192, 224 and 240. The main step bounds the number of coordinates of a phase section by writing it as a sum of three short words with the same cubic part. This applies even when the quadratic modification in the transverse argument has rank eight.

Run `bash verify_factorbound704.sh` with Python 3.10 or later and GNU C++17 for the [finite checks](factorbound704_checks.txt). The [checker](check_factorbound704.py) uses the [same rank computation](coupled704.cpp) with the boundary hyperplane range.

## Preliminary bounds

Use the notation and inequalities (1)–(3) of the [transverse argument](dc704.md), taking the lighter choice for U. In particular V=U+σp+Q with Q quadratic or lower. On the nine-bit level σ=i let pᵢ be the phase section, vᵢ the weight of V and cᵢ the weight of C counting both t bits. Write xᵢ for the magnitudes of the Walsh coefficients of the sign of pᵢ divided by 16 and Lᵢ for their sum. These magnitudes are integers with sum of squares 1024 on either level. They occur twice each in the full phase magnitudes in units of 32. Hence the [spectral bound](../spectral/cubic.md) gives

    3(c₀+c₁) ≤ e ≤ 2(L₀+L₁)−128−4D.

A useful consequence is that if all x₀ are even then L₁≤640. Indeed parity on a section is affine by the [Walsh expansion](dc704.md#a-pair-of-spectral-inequalities-for-p512). If at most 256 entries on level 1 are odd, sum 2x≤x²+(x mod 2). If all are odd, sum 4x≤x²+3. For P=0 we have the stronger L₁≤512.

The [common bounds](common704.md) give D even, D≥309+3b/4 and

    e ≤ 1920−4D                 for P=0,
    e ≤ 1792−7D/2               for P=512,
    e ≤ 1664−7D/2               for P≥1024.

On every nine-bit hyperplane the residue has weight between 128 and 224 and distance at least μ≥96 from all quadratics and lower words. For the 44 models admitting the possibility P=512, detected by the nonzero third divided power as in the [even comparison](even704.md), the checker also verifies 192−a+μ≥96 for either weight a on each pair of parallel hyperplanes.

A sum of two independent triples has weight 224. Since wt(U+T)≥wt U and wt T=352, it costs at least 48 inactive points. Thus D≥346 and c≤193. Choose a transverse shift acting on at most one triple, so k≤1 in (1). This fails since 32·346>9216+8·193.

By [Kasami–Tokura](cubicfactor.md) all remaining U have support in a hyperplane F and restrict there to a quadratic J of rank 2k, with k=2,3,4 and weight u=256−256/2^k. Write a=wt(T on F), j=wt(J+T on F). Then

    b ≥ m = (u−a+j)/2 ≥ u−176,      j≥μ.

The last comparison for m uses wt(U+T)≥u. Thus b≥32 and D≥334. If P=512 then b≥48 and D≥346. The caps give c≤194 throughout.

## The transverse direction

If the normal of F differs from that of σ, take a transverse shift tangent to F. The derivative of U is then the defining affine factor times an affine word, so its restricted polar rank is at most two. By (1),

    32·334 ≤ 9216+4v₁+8v₀.

If v₁ is positive it is at least 64 by the cubic minimum weight, making the right side at most 9216+8·194−4·64. Therefore v₁=0 and v₀≥184. On level 1 the two copies of C coincide and must vanish, since a nonzero word of degree at most six on nine bits would add at least 16 to c after doubling. The cubic part of p₁ equals that of U restricted there, hence has a linear factor and is nonzero by μ≥96.

Whenever C vanishes on such a level, the [nonvanishing argument](../spectral/cubic.md#a-nonvanishing-obstruction) gives Lᵢ≤256 and all xᵢ even. Indeed the two quadratic restrictions along the factor have distinct polars with equal divided squares, hence both ranks at most four. Their normalized absolute Walsh sums are at most four each, and their coefficients are divisible by 64. Thus L₁≤256. By Cauchy–Schwarz L₀≤724. But 2(724+256)−128−4·334<3·184.

This leaves F equal to one of the σ levels. The restriction of V on level 0 is quadratic or lower. If nonzero it costs at least 128, while v₁≥μ≥96. Thus v₀=0. On identifying the levels by a transverse translation, the two restrictions of Q differ by an affine word. Consequently, up to affine terms,

    V₁ = p₁ + J,
    p₀ = V₁ + T|outside F + (T|F + J).                         (4)

The second equality uses that p+T has degree at most two. Both choices of F give the same equations. Each of the three summands in the second line has the same cubic top A, and their weights are v=v₁, z=352−a and j. They are multiples of eight since the phase section has Walsh coefficients divisible by 16 and quadratic corrections preserve weight modulo eight. The derivative of U on the selected level has polar rank 2k.

## Bounding the support of the phase section

Let d be the number of essential coordinates of A, given by the rank of contraction by a vector. Choose coordinates y on these d bits and w on the remaining bits. Let f indicate whether A has a linear factor, detected by the kernel of exterior multiplication on linear forms. Such a factor is unique since μ≥96 excludes a single volume, and two distinct factors would give a volume.

For each of the three words of weight t in (4), count extra linear coordinates beyond y, ignoring affine terms. Its dependence outside y has the form of a quadratic in w plus mixed terms. If the polar on w has rank 2h, completing its h pairs by shifts linear in y gives a quadratic of rank 2h in those 2h coordinates and a remaining affine dependence on the other outside bits. If the mixed map there has rank l, the absolute bias is at most 512/2^(h+l). Indeed summing the remaining bits forces l independent affine conditions on y, and the quadratic sum costs a factor 2^h. Thus t≤192 forces h+l≤2. When h=2 and l=0 equality t=192 would require the remaining cubic sign on y to be constant, impossible. When h=1 and l=1 equality would require the remaining cubic sign on an affine hyperplane of y to be constant. In this case the mixed covector is a linear factor of A.

For t<192, h+l≤1. If h=1 there are two extra coordinates, but the normalized bias of the remaining cubic sign on y is at most (512−2μ)/512. This gives t≥128+μ/2. If l=1 the extra term is one outside linear coordinate times an affine form on y. The word then has weight 128 plus its weight on the hyperplane where that affine form vanishes. If the mixed covector is not a factor, the latter costs at least 32. If it is the factor, the latter is zero or at least 64 by the quadratic minimum weight. In particular all terms of weight below 160 with any extra dependence use the same mixed covector, and their sum needs at most one extra coordinate. For d=7 and f=1, write A as a linear factor times a polar form of rank six modulo it. Restricting along any other normal leaves a factor times a polar of rank at least four. Such a cubic costs at least 48 on eight bits by the below-double-minimum classification, which excludes weight 32 and all weights between 32 and 48. Thus an extra mixed coordinate is impossible for 160≤t<176 in this case.

Consequently the checker starts with d, adds one jointly for the interval [128,160) if f=1, and adds the following upper bounds individually.

| t | extra coordinates |
|---|---|
| 160–175 | one, or zero if d=7 and f=1 |
| 176–191 | two |
| 192 | three |
| above 192 | use all nine coordinates |

If the resulting bound n is at most seven then x₀ is all even by cubic divisibility on n bits and repetition on the other bits. At most 2^n entries are nonzero. For n≤6 this gives L₀≤256 by Cauchy–Schwarz. For n=7 sum 6x≤x²+8 over the positive even entries to get L₀≤341.

### A five-coordinate refinement

For P=0, d=5 and f=1, write A=α∧K with K of rank four on the other four coordinates. Sort the three weights in (4) as x≤y≤t. We still have L₀≤341 in the following two situations.

* x<128, y<160 and 176≤t<192.
* x,y<128 and t=192.

The only concern is when the number of coordinates exceeds seven. In the first situation this requires an outside quadratic pair in the heaviest word and a mixed term in the middle word. In the second it requires both a pair and a mixed term in the heaviest word itself. The two outside linear forms in the pair and the single outside linear form in the mixed term must be independent, since otherwise the sum already uses at most seven coordinates. Take these three as outside coordinates. Complete the pair by shifting its coordinates by affine forms in the five core bits. The other summands have at most a mixed term and cannot introduce any further pair. In the first situation the remaining cubic in the heaviest summand, after splitting off the pair and choosing the constant for a positive pair bias, has weight 2t−256<128 in the original nine-bit normalization. In the second, equality in the bias estimate for h=l=1 forces the mixed covector to be α and the remaining core sign on the side where the mixed term vanishes to be constant.

Each word of weight below 128 is confined to the five core bits. On the two sides of α the polars must be 0 and K in some order. Otherwise both restrictions are nonconstant quadratics costing at least 64 each. A mixed term in the first situation also has covector α and its restriction on the side where the mixed term vanishes must be zero by y<160. Thus it too gives polars 0 and K on the core. Changing the outside coordinates to complete the pair adds only a product of an affine function of α with a core affine form to any such mixed term, leaving both restricted polars unchanged. Summing the three contributions gives 0 on one side and K on the other. The removed pair multiplies the normalized absolute Walsh sum by two. On each side of α any remaining outside dependence is affine, so L₀≤32·2(1+4)=320 in this case.

## The cost on level zero

Since v₀=0, C on level 0 descends to nine bits. Its sixth part is the divided square of A. Let r be the rank of exterior multiplication by this square on linear forms. For r>0 the [evaluation bound](common704.md#the-even-spectra-in-the-24-high-models) gives c₀≥4(1+r). For small r we also use the following alternatives, writing H for the chosen lower bound on c₀.

* For r=0 the square vanishes, so either H=32 by the degree-five minimum weight and doubling, or C vanishes there and H=0. In the latter case a factored top gives all x₀ even and L₀≤256 by the nonvanishing argument above. For a top without a linear factor p₀ uses only the d core coordinates up to affine terms by the fifth-order argument below.
* For r=3 the sixth part is a volume. Indeed its complementary three-form has support dimension three. Either H=32, or H=16 and the quotient word has weight eight. To see this use the Kasami–Tokura classification below twice the minimum weight in degree six on nine bits. Apart from the minimum word, the possibilities have a common product times a sum of at least two paired products, or a common product times two disjoint triples. Neither top is a volume since it uses more than six coordinates. The minimum word is an affine three-flat indicator. The six defining covectors span the support of its sixth part, contained in the d core coordinates.

In the two small alternatives where C vanishes or is a doubled minimum word, its fifth-degree part has no outside variables. If A has no linear factor, the same holds for the quadratic part of p₀. In detail, use the [integer sign expansion](../spectral/cubic.md#a-nonvanishing-obstruction) modulo eight in coordinates adapted to the core. Terms in the fifth part involving two outside coordinates are given by A times the corresponding outside quadratic coefficient. After these vanish, terms with one outside coordinate are given by A wedged with the associated mixed covector, forcing that covector to vanish. For r=3 the absence of a factor follows from the nonzero divided square.

## Final comparisons

The [checker](check_factorbound704.py) collects all even directions by the two residue weights, μ, r, d, f and the third-power flag. For r>3 it suffices to use d=9, f=0 since no support saving is needed. It tries both choices for F, all k=2,3,4 and the allowed j,v in steps of eight from μ up to 512 and 194 respectively. It takes D to be the least even integer at least 309+3m/4. All comparisons weaken with this replacement. Along with the spectral caps it requires, by (1),

    32D ≤ 8192+512·2^k+4v−24H.

For P=512 it tests both choices for the section with odd entries. If that section is level 1, (2) requires 56D+48v+46H≤27776. If level 0, (2) and (3) require

    56D+48H+45v ≤ 27776,      7D+3(v+2H) ≤ 2704+48·2^k.

When available, the bound for L₀ above applies together with L₁≤512 or 640. Finally for P=0, the [quadratic twist comparison](even704.md#cost-of-an-arbitrary-quadratic-modification) gives

    3(v+H) ≤ 1920−4D−4^k max(0,X²−2X),     X=(256−v)/(8·2^k).

Indeed the first line of (4) forces average x₁ at least X over the 4^k positions of the rank-2k twist, and each costs x₁²−2x₁. Use convexity for X≥2 and nonnegativity otherwise. The [transcript](factorbound704_checks.txt) leaves no parameter list. This completes the exclusion for weights below 256.
