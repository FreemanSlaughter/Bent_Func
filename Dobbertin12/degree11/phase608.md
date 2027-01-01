# The five minimum-128 models at 608

We exclude A–E of the [weight-608 list](nine608.md). The joint section bounds alone exclude E, the model on all eleven bits. For A–D every surviving phase forces the even-side error count b to be at most 108, whereas the seven derivative comparisons force at least 112.

## Costs

Use q, B, C, b, c, j, z₀, z₁ and e=3c+4z₁ from [the computation at 576](phase576.md). With S the sum of the largest indicated number of absolute Walsh coefficients of the sign of q, the bounds here are

    d₀=266+3b/4+j/2+z₀ ≥267+3b/4,
    144 ≤ e ≤ S(1024+d₀/2)/32−128−4d₀.

As d₀ is even start at 268. The right side decreases by Parseval, so failure at 268 eliminates the phase. For each passing phase the [driver](check_phase608.py) scans even d₀ through 698, checking monotonicity and failure by the endpoint. If q ignores a free coordinate and its absolute spectrum consists of 1024 copies of 64 and the rest zero, also use the [pair moment](typeii512.md), with 40·42 subtracted from 8408 since the basic term increased from 224 to 266. Here scan even b with

    144 ≤ e ≤ min(852−3b,(6728−30b)/9).

Use x=(z,a,b), with the coordinate b distinguished from the weight. At u=0, T=zab. For each nonzero n on x, fix n·x and u, shifting the first label so section 0 excludes the active x point. Use u as the high bit. Each cut gives four quadratic sections, the first identically zero for T. Write mₙ for the weight of B on this first section. Apply the [same section costs](phase576bounds.cpp) as at 576, for each upper bound on e, to lower-bound each mₙ. Require b≥max mₙ and 4b≥Σmₙ, since each inactive point at u=0 occurs on exactly four of the seven planes.

## Phase enumeration

The [generator](check_phase608.cpp) extends the [phase cover at 576](phase576.md) by computing orbits in two steps. Core coordinates from the low bit are z,u,a,b,c,… through the last displayed variable, in dimensions d=8,9,9,10,11. As there, put k pairs on the free coordinates and couple ℓ additional free bits to independent core covectors. Require 2k+ℓ≥9−d by the same Walsh support bound. Drop affine terms. Use the affine symmetries detected by the derivative test there, together with any swap of two x positions and at most one simultaneous swap of two positions after the first four, tested directly for preservation of T.

Take coupling spaces up to these symmetries, using the greedy basis and the Gaussian coefficient check as before. On the remaining quadratic difference take the quotient by all products of a coupling covector with a linear form and all contractions of the cubic top of T. Use the stabilizer of the coupling space. An affine map preserving T acts on this quotient by the linear part of its action on covectors, since we transform the quadratic difference q+T.

For the larger models, enumerating every element of this quotient directly would be expensive. Project to the products among the final d−4 core coordinates first. In elimination prioritize these monomials as pivot columns, so their nonpivot entries are exactly coordinates on the projected quotient. All selected maps preserve the span of the first four covectors, checked explicitly, so the action on these projected entries is well-defined. Enumerate their orbits. Above one representative enumerate the remaining nonpivot coefficients under its stabilizer. The latter action is affine, including the remaining coefficients of the transformed representative as an offset. In E this splits 44 bits into blocks of 20 and 24.

At each stabilizer step keep paths from the orbit representative and their inverses. Follow such a path, take an edge and return by the inverse path at its endpoint. Products of these maps still stabilize the representative. Using only some of them can cause repetition but preserves coverage. In all cases enumerate every orbit under the chosen maps.

| Model | Cover | Spectral test | Joint section tests |
|---|---:|---:|---:|
| A | 2187 | 1553 | 14 |
| B | 5882 | 4571 | 20 |
| C | 19293 | 15297 | 306 |
| D | 28740 | 25990 | 33 |
| E | 2995 | 2929 | 0 |

For every survivor the driver verifies b≤108, absolute spectral values 0 and 64 only, a free direction h coupled to u, and phase ranks 6666 or 6688 up to order on each cut. Thus b+c≤284.

## The seven derivatives

Write m=mₙ on one cut and β for the contribution to b at u=1. We have m+β≤b. Use the [coupled-direction identities](phase576last.md) for the free direction h. The four polars of T are 0,X,Y,X+Y, with X the pair on the remaining x bits. The fourth terms of B on the first section and C on all four are K and K+Γ(Pᵢ), respectively, with Pᵢ the phase polars.

If the contraction of K by h vanishes, call the cut stationary. On the eight-bit quotient the h derivatives have degree at most two. Denote their polars by Eᵢ for B and Fᵢ for C. Then

    Eᵢ+Fᵢ=L+uPᵢ,      Σ Fᵢ=X,

for a common L. A nonzero Fᵢ costs at least 64 in the corresponding C word and at least 96 if its rank is four or more. For m<64 we have E₀=0. As at 576 let t be a lower bound on the half-ranks of Eᵢ and Eᵢ+Zᵢ for i=2,3, with Zᵢ the corresponding T polar. We may take t=3 if only one Fᵢ is nonzero, and t=2 if every partition of the four Fᵢ into two pairs has one side of half-rank sum at most one. Indeed in expressing Eᵢ from Pᵢ and F₀+Fᵢ one can exchange the latter pair for the complementary pair plus X, and adding X or Zᵢ or both to Pᵢ always leaves phase rank at least six. The two T weights at u=1 sum to 608−128=480. Thus the derivative count gives

    β ≥ (1024−480)/4−256/2ᵗ = 136−256/2ᵗ.

If m=0 then K=0, each C section weighs at least 64 and two ranks eight would give c≥312. In uniform rank six at most one Fᵢ is nonzero by [rigidity](last448.md), since 2·88+2·64>284. Then β≥104 and c≥256, impossible. Consequently each m≥32, hence b≥56 and c≤228.

For a stationary cut with 0<m<64 each C weight is positive by individual comparison. If only one Fᵢ is nonzero then m+β≥32+104>108. Otherwise c≥192. Two half-ranks at least two cost 2·96+2·32, three nonzero cost 3·64+32 and four nonzero cost 4·64. In the three-nonzero case all three must have half-rank one since 96+2·64+32>228. Thus the partition test gives t=2 and β≥72. Now b+c≥32+72+192>284.

It remains that every m<64 occurs on a nonstationary cut. The [small-weight argument](nine544five.md) applies.

* At m=32, all four C weights must reach 64 by the [invariance test](class0.md) at rank six and individual comparison at rank eight. This contradicts c≤228. Thus every m≥48, b≥84 and c≤200.
* At m=48, each C weight is at least 56. Indeed at rank six a smaller positive weight would give two forms with two independent factors each, summing to the divided square. Their factor spaces must be disjoint and contained in the image of the polar, as projection modulo a factor outside the image leaves a factorless divided square. All four factors would then divide the common nonzero cubic contraction. Rank eight follows from individual comparison. Thus c≥224, impossible.
* Hence every m≥56, b≥98 and c≤186. For m=56 or 60 the same invariance test excludes C weight 32, and rank eight again uses individual comparison. Thus c≥4·48, impossible.

All seven mₙ are at least 64. Consequently 4b≥448, contradicting b≤108. This excludes A–E.

Run with GNU C++17, Python 3.10 or later, NumPy 2 and assertions enabled.

    mkdir -p /tmp/phase608
    g++ -O3 -std=c++17 -march=native check_phase608.cpp -o /tmp/phase608/generate
    g++ -O3 -std=c++17 -march=native -fPIC -shared phase576bounds.cpp -o /tmp/phase608/cost.so
    python3 check_phase608.py /tmp/phase608/generate /tmp/phase608/cost.so /tmp/phase608
