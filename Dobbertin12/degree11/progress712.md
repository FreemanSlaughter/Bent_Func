# Degree nine. Two complete classifications and a new upper bound

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**The remaining auxiliary weights in degree nine are 720 and the multiples of eight from 736 through 920.** This leaves 25 weights, down from 31 after [the calculation at 704](progress704.md). The bounds are necessary conditions. No surviving weight is asserted to be realizable.

In this reduction a balanced twelve-variable Boolean function of nonlinearity at least 2012 has Walsh peak at most 72. Its [degree-nine cubic residue](../spectral/cubic.md) T is an eleven-bit word. The numbers in this note refer to w = wt T, not the weight of the original balanced function. The proofs use finite calculations and remain subject to independent review.

## Six excluded weights

| w | Minimum hyperplane weight below 288 | Minimum nine-flat weight 96 in a lightest hyperplane | Higher sections | Total affine classes |
|---:|---:|---:|---:|---:|
| 712 | 6 + 6 | 2 | 2 | **16** |
| 728 | 9 + 34 | 20 | 10 | **73** |

Here the first summand in each low group is the disjoint-triples case, excluded by the [uniform argument at 680](nine680.md). The other summand has a nine-flat of weight 64. A lightest hyperplane of weight m≥288 cannot contain such a flat at these two weights. Each of the other three parallel flats would weigh at least m−64, giving w≥736. A zero nine-flat is impossible by divisibility since w is eight modulo sixteen. The [section cuts](nine648.md) then give the remaining columns. The joint affine comparisons remove duplicates across different lightest sections.

* At **712** see the [low sections and pencils](low712.md) and [high sections](high712.md). The [second pencil](n1_high712.md) requires a stronger defect bound.
* At **728** see the [low-section classification](lowodd712.md), [twenty pencils](net728.md) and [ten high sections](high728.md). The [eight-section calculation](net_high728.md) gives D≥348 throughout the twenty. The [four-bit fibres](fibres_high728.md) sharpen a high-section bound and identify a unique minimum inactive support on another model. That support still fails the separate phase comparison.
* The [family rank argument](family712.md) and [phase runs](phase712_runs.txt) exclude every class left by the disjoint-triples argument. In particular the comparisons include all possible quadratic parts of the odd phase.
* At **928, 936, 944 and 952**, [joint spectral bounds and empty sections](upper712.md) bypass the residue classification. At **920**, the remaining case has rank Ξ two, p=512, D=412, c=100 and b equal to 4 or 8.

## Results that apply at multiple weights

1. The [two congruences](differences712.md) determine the correction weight modulo four from the phase spectrum. They determine the parity of the number of unordered pairs at every nonzero difference as well.
2. The [fixed-row inequality](family712.md) tests all completions of a partially specified quadratic simultaneously. In the progression 712, 728, …, 952, the [2,388 classes](lowodd712.md) with m<288 reduce to 35 disjoint-triples classes and 2,353 classes with just 49 cubic parts. All are excluded. Thus m≥288 throughout this progression.
3. At 792, 808, …, 952, **every nine-flat weighs at least 96**, even if it lies outside the lightest hyperplanes. The [proof for 135 cubic parts](flatodd712.md) uses 71,413,447 nodes across 135 spaces of dimension 44. Only 256 individual spectra reach the last comparison. The same 135 parts are excluded at all weights from 840 onward, including multiples of sixteen, with arbitrary lower terms.
4. The last column of the [threshold table](phase712_bounds.txt) gives the same kind of unconditional weight cutoff for every tested cubic part. In particular all 49 low-section parts are excluded from 800 onward.

## Reproduction

Run the following in this directory with Python 3.12, NumPy 2, Bash and GNU C++17 on an x86-64 processor with BMI2. Keep assertions enabled.

```sh
bash verify_phase712.sh quick
bash audit_family712.sh
bash verify_phase712.sh phases e2 e46 q29
bash verify_phase712.sh
```

The first command checks spectral arithmetic, residue moments and table consistency. The second compares sampled pruned families against the original uncompressed moment matrices at a test cap. The third replays selected complete phase rows. The final command runs the classifications, auxiliary bounds and all phase comparisons, including the 135-part calculation. It is substantially longer. The [family note](family712.md) explains the tables, how the quotient representatives are lifted, and why weakening a rank estimate cannot remove an admissible phase.

The next unrestricted weight is **720**, a multiple of sixteen. The low-section classification for w congruent to eight modulo sixteen cannot be applied to it directly. The [degree-ten and degree-eleven branches](../README.md#current-results) also remain open.
