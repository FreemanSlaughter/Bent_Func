# Phase tests on eight and nine essential variables at 672

The [transcript](core672_checks.txt) gives one row per tested phase cover. The prefix t refers to the [disjoint triples](triples672.md), b to the boundary models at minimum section weight 256 and n to the three rank-four generators at 288 in the [census](class672.md). Model i0 is the other construction of n3. Some b models use [alternate coordinates](aux672.txt), matched individually to their names by signed Walsh comparison.

The tests exclude all seventeen t models in these dimensions. Together with the [seven larger ones](high_t672.md), this eliminates the disjoint-triples case. They also exclude all four models with minimum 288. The [progress table](progress672.md) lists the remaining boundary models.

## Phase cover and caps

The [generator](phasecore672.cpp) is adapted from [the weight-656 calculation](high656hi.md). Start with T plus a homogeneous quadratic, up to affine terms. Split off k quadratic pairs on the 11−d unused bits and couple ℓ independent core slopes to the remaining bits. If d+2k+ℓ≤8 the spectral sum bound already fails by [Cauchy–Schwarz](phase576.md). Enumerate coupling subspaces up to verified core automorphisms, checking coverage against each Gaussian coefficient. Remove quadratic terms in the span of contractions of the cubic part and products of the slopes by linear forms. These arise from translations and shears. The two-stage orbit calculation uses a projection and its kernel. The generator checks invariance of that kernel. A subgroup suffices at each step, so the mask count can include repetitions.

With D=d₀, the [defect inequality](phase576.md) gives even D≥296 and

    b ≤ floor(4(D−295)/3),    144 ≤ e ≤ floor(S(1024+D/2)/32)−128−4D.

Here 294=7·672/16, the additional one accounts for a zero in the even half, and S is the cumulative sum of the largest absolute phase Walsh values. The upper cap on e decreases since the tail magnitudes are at most 64. The sum of all absolute values is at most 2048√2048, so D=1000 is more than sufficient. For a phase with an unused bit and 1024 nonzero magnitudes 64 the [pair moment](phase576.md) further gives

    e ≤ min(740−3b, floor((5608−30b)/9)).

The first pass uses only the ordinary bounds. At every nonzero record the [filter](phasecore672.hpp) computes the phase polars on the eight translates of each inactive eight-flat found by [the cuts helper](corecuts672.cpp). For each allowance the inactive floor from the [individual comparison](high640.md) must be at most b on every flat, and the sum at most b times the maximum multiplicity. In the floor table the minimum charge has stabilized at the last tabulated weight for every rank. The first pass discards infeasible allowances and checks the largest remaining e against the [pair bounds](high640.md). The columns through “pairs” are successive counts.

## Checking surviving masks

The [checker](check_phasecore672.py) restores every ordinary allowance between the pair lower bound and the largest retained cap, including different caps with identical incidence floors. For a quotient bent phase it scans every even b under the two stronger bounds instead, retaining the pair lower bound. All remaining caps here are below 768. In the transcript the columns after “pairs” partition the surviving masks.

* **Direct** applies [rank-six and coupled-direction floors](high656hi.md) before repeating both incidence comparisons. The [partner count](extra_t672.cpp) checks all subsets of size at least six.
* **Quick** uses the four [derivative bounds](finish656.md) on each coupled cut.
* **Dual** checks the [integer multipliers](core672.json). For a cut-by-point incidence matrix A on d coordinates, weights p≥0, inactive floors y and scale L=100000, one must have

      p·y ≤ Lb + 2^(11−d) Σ max((pA)ᵢ−L,0).

  Indeed each core point represents at most 2^(11−d) inactive ones. Numerical optimization was used to find the multipliers. The verification is integral.
* **Stationary** and **volumes** use [the final tests at 656](finish656.md), at the largest cap still under consideration for that mask.
* **Intersection** uses the arguments below. **Left** counts masks for which this calculation gives no exclusion. In b17 these are 9051196899729568 and 9051201194696864, both with the nine ordinary budget pairs for D=320,322,…,336 and e cap 1920−4D.

## Two final comparisons at 288

Number cuts from zero in the output of the cuts helper. On each inactive eight-flat the restriction of B has degree at most four since T vanishes there. All cuts measure the same global support of size b.

**n0, mask 598484387375120.** We have b≤30. Cuts 3 and 4 each require at least 28 points and intersect in a five-flat. Any point of the first outside the second lies in a seven-flat of the first disjoint from the second. A nonzero restriction there costs at least eight, impossible. Thus the first word is supported in the intersection. Factoring the three defining affine equations leaves degree at most one on five bits, with weights 0,16,32. None is between 28 and 30.

**n1, mask 598409341839888.** We have b≤46 and e≤632. On cuts 1,3,4,5 the eight phase polars have ranks six and eight four times each. Suppose the inactive weight on such a cut were at most 34. Each rank-eight odd section would cost at least 90 by the individual table. If all four rank-six sections had weight at least 24 the total would be at least 4·90+4·72=648. Hence some rank-six section has weight zero or sixteen. Its fourth part is zero or a volume. With the notation of the [common fourth-part test](finish656.md), the fourth part K on the inactive flat must then be Gᵢ or Gᵢ+V for one of the 200787 volumes V. The [enumeration](corevolume672.cpp) even permits a weight floor of 36 for K. Summing the eight cost floors gives minima 784,736,736,784 in cut order, all above 632. Thus each inactive weight is at least 36 by parity.

The four inactive flats have excess multiplicity Σ max(m(x)−2,0)=48, where m counts how many contain x on eleven bits. They can therefore count at most 2·46+48=140 inactive points with multiplicity, short of 4·36=144.

Run `bash verify_core672.sh` for all rows or `bash verify_core672.sh n0 n1` for the two final comparisons. Use GNU C++17 and NumPy 2, with assertions enabled. Large orbits can take several minutes.
