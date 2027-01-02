# A dual Walsh bound for a cubic phase

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

This comparison applies at every weight in the [degree-nine reduction](../spectral/cubic.md). The sum of the largest phase magnitudes bounds a correlation with a ternary word. The transform of that word has pointwise bounds as well. Combining both constraints gives an upper bound indexed by an arbitrary real multiplier vector. Its evaluation requires two Walsh transforms and a threshold comparison per step.

## Inequality

Let H denote the unnormalized Walsh matrix on eleven bits. Use the [phase notation](phase576.md) with r the sign of the odd phase, D the even defect and e=3c+4z₁. Write v for the half-difference of the two time-domain signs. The [correlation identity](../spectral/coupled.md) gives

    m = wt v = 1024+D/2,     v ∈ {−1,0,1}^2048,
    ⟨v,Hr/32⟩ = 128+4D+e,     −28 ≤ r·Hv ≤ 36.

Here · denotes pointwise multiplication. Indeed the entries of r·Hv are four times those of r·Y₁ and belong to {−28,−12,4,20,36}.

For any real vector α and any nonnegative threshold t, put Z=Hr/32−H(r·α). Then

    e ≤ Σ max(36αᵢ,−28αᵢ) + mt + Σ max(0,|Zᵢ|−t) − 128 − 4D.          (1)

To prove this, split the correlation into ⟨v,Z⟩ and ⟨α,r·Hv⟩ by symmetry of H. The first is at most the threshold term and the sum of excess magnitudes because only m coordinates of v are nonzero. The second is bounded by applying the pointwise inequalities separately to positive and negative multipliers. This proves (1). At α=0 the m-th largest magnitude gives the usual spectral bound.

The right side is affine in D with slope t/2−4. In particular if t≤8, any violation of 3c≤e at the lowest permitted D excludes every larger D. The test is unchanged under the phase equivalences used in the [phase cover](full704.md). An invertible affine coordinate transformation on r induces a signed permutation in its transform. An affine addition to the phase does the same. Carrying α along by the coordinate permutation on the r side preserves both sums in (1).

## Reproducing the comparisons

The [integer program](dual_fl704.cpp) reads a cubic top and the rows surviving the [moment comparison](moment688.md), as specified in the [phase cover](full704.md). Pass the even lower bound on D as its sole argument. The first input line is dimension 11, the number of cubic monomials and their masks. Each remaining line is a row of output from `screen_full704.cpp`. The program emits the surviving rows with the D upper bound possibly reduced. The summary after the word `dual` gives the input count, survivor count and number of survivors whose upper bound decreased.

For each mask use up to 64 multipliers, starting with zero. The threshold is the smaller of eight and the m-th largest absolute entry of Z at the minimum D. Each update uses a trial maximizing word with entries equal to the sign of Z above the threshold, zero below and a common fractional magnitude at ties. The tie magnitude distributes the remaining allowance equally and is rounded to the nearest multiple of 1/1024. The sign at zero is taken to be zero.

With the resulting vector u, at step j=1,2,… set a=⌈√j⌉. Replace α by

    [max(0,aα+r·Hu/2048−36) + min(0,aα+r·Hu/2048+28)] / a

coordinatewise, rounding toward zero to a multiple of 1/(2048·1024). Stop if the multiplier is unchanged. This choice aims to penalize violations of the pointwise bounds. No optimality or convergence claim is needed. Only (1) at the actual threshold and multiplier is used for each elimination. The implementation scales both by 2048·1024 and performs every comparison with integers. Since |u|≤1, each update increases any multiplier magnitude by at most one. With at most 64 steps, scaled sums and transforms fit in signed 64-bit integers.
