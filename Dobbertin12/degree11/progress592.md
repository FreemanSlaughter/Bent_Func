# Two higher weight bounds for Dobbertin’s conjecture in twelve variables

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Progress592.pdf) · [Run the checks](verify_progress592.sh) · [Recorded output](progress592_checks.txt) · [Previous guide](progress576.md)

A balanced twelve-variable Boolean function with nonlinearity at least 2012 would have Walsh peak at most 72. The [known construction](../lower_bound.py) attains 2010. We give computer-assisted exclusions at the lower endpoints in degrees nine and eleven. The two degrees use different residue words. **The conjecture remains open.** The proof drafts depend on the earlier reductions linked here.

## Degree nine

Use the parity halves of Y=W_f/8, with T=Y₀/2 and q=(Y₁−1)/2 reduced modulo two. By the [earlier exclusions](progress576.md) and [hyperplane classification](nine632.md), the only two possibilities at wt T=592 are the following words up to affine equivalence. Variables in a row are independent, and the remaining inputs are free.

| T | Smallest hyperplane intersection | Final obstruction |
|---|---:|---|
| abc + u(de+fg+hi) | 128 | [The factor case](factor592.md) forces a correction count b≥98 but allows at most 93. |
| abc + def + ghi | 224 | [Three disjoint triples](triples592.md) force incompatible fourth-degree parts on eight parallel sections. |

In the first case a list of 17835 phase records reduces to 13. The second enumeration reduces 2970 to 173 before the last test. The defect estimate in both is d₀≥260+3b/4, including the mandatory zero. The base term alone is 259. The resulting necessary range is

    wt T ∈ {608,624} ∪ {640,648,…,1016}.

## Degree eleven

Use [the rank-ten normalization](allranks.md) with halves X,Z of the signed Walsh transform divided by four. Put T=X/2 and J=(Z−(−1)^T)/4 modulo two. Write t=wt T and w=wt J. The count w is the number of Walsh magnitudes in {12,20,44,52}. [Earlier work](progress576.md) excludes w=560 when t=1024. At each of t=992,1056 the [two remaining models](vary560.md) have J=B+zL. Here z is the radical bit of T. The ranks below describe the polar of L.

**Rank two.** The [level scans](b2scan.md) combine a universal transform penalty with a [small-cost classification](rank2low560.md). A final [simultaneous comparison](b2dual.md) uses 192 integer certificates to exclude the last cases where the correction has weight 66 on a quadratic level.

**Rank eight.** Write M=Δ_z F and u=wt(T+M) on the ten-bit core, with F=(X−2T)/4 mod 2. The [first comparison](bias8half.md) eliminates u=768 and 512 and defines V, W=V₀+V₁ and K. At u=256 write the core as eight x bits and two y bits. Put C=wt(K on y≠11). The following arguments exhaust the remaining possibilities.

| Hypothesis | Comparison |
|---|---|
| W has an x-only cubic term | [Parallel five-flats and the odd channel](b8pure.md) |
| W≠0, no such cubic, C>0 | [The last eight records on ten exceptional points](bias8positive.md) |
| W≠0, no such cubic, C=0 | [The even spectrum projected onto the four y labels](bias8zero.md) |
| W=0 | [Joint spectral comparisons](bias8constant.md) |

The common idea behind the last comparisons is that the two sums U=X₀+X₁ and V′=Z₀+Z₁ share a fixed supply of frequencies. At every frequency their normalized transforms are a signed unit and zero, in some order. Thus for real masks g,f and unnormalized transforms,

    Σ(gU+fV′) ≤ Σ max(|hat g|,|hat f|).

This follows by Fourier inversion one frequency at a time. A choice that maximizes the contribution of X can force Z outside its allowed values. For example, in the eight-record case a signed sum on forty positions must be at least 992 from the spectra and at most 608 from the residues. In the W=0 case the two masks can be chosen separately at each point. All 5678 final trials with V=0 and all 58 with V≠0 fail.

Thus both biased cases at w=560 are excluded. The remaining degree-eleven ranges are

| t | Necessary w, step four | If J ignores the radical, step eight |
|---:|---:|---:|
|992|564–948|568–648|
|1024|564–800|none|
|1056|564–984|568–680|

## Scope and reproduction

The next weights to classify are 608 in degree nine and 564 in degree eleven. At 564 the quartic must vary along the radical. The [degree-ten cases](progress560.md) are unchanged. The [degree bound](../DegreeBound.pdf) rules out degrees through eight and balance excludes degree twelve.

Run **bash degree11/verify_progress592.sh** from the repository root with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. Keep assertions enabled and compare standard output with [the recorded run](progress592_checks.txt). The phase generator writes coverage data to standard error. These checks cover the new finite calculations. The older reductions have separate instructions. The mathematical arguments, including the use of the [Kasami–Tokura classification](cubicfactor.md), still require independent review.
