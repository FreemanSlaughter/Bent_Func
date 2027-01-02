# The 89 cubic classes at weight 688

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

In the [degree-nine reduction](../spectral/cubic.md), let T be an eleven-bit word of degree at most three, nonconstant on each affine hyperplane and of weight 688. Up to affine input changes there are **exactly 89 classes**. Here d is the dimension after removing all translation periods, and m is the least hyperplane weight. The census precedes any tests involving the odd phase.

| m | d=9 | d=10 | d=11 | Total |
|---:|---:|---:|---:|---:|
|128|0|1|0|1|
|192|0|5|11|16|
|224|6|12|5|23|
|256|10|12|2|24|
|272|6|4|2|12|
|288|10|3|0|13|
|All|32|37|20|89|

## Exhaustion

Take a lightest ten-dimensional section U, opposite section W and minimum nine-dimensional weight r in U. For m below 288 the [section cuts](nine648.md), replayed in [the census](census688.py), leave only the following possibilities.

* A zero nine-flat gives [22 classes](pencil688.md).
* A disjoint-triples section at m=224 gives [18 classes](triples688.md).
* At m=256,264,272 one must have r=64. The [boundary comparison](boundary688.md) gives 36 classes, none at 264.

The [common bound](high680.md) excludes m above 288. At 288 it leaves r=96 with an affine factor or r=112 of disjoint-triples type. The sign sums of U and W are 448 and 224. At each nonzero frequency their absolute Walsh values sum to at most 224 since both their sum and difference occur in the full transform.

### Affine factor at r=96

The zero eight-flat and the three translates within U have weights 0,96,96,96. Indeed each translate has weight at least 96 by pairing it with the zero flat. All eight sections in T on this direction are quadratic or lower, since the cubic part restricts to zero. Each of the three nontrivial label coefficients of U equals 192. The corresponding coefficients of W have magnitude at most 32. Thus its four sums are between 32 and 80 by inversion. The quadratic Walsh formula and their total 224 force three 64s and one 32.

Choose three labels so that the exceptional rank-six polar is at 7, the zero word at 0 and the remaining six rank-four polars at 1 through 6. The polars must be linear in the labels and the linear terms of the sections must sum to zero. These conditions suffice since the label constants have degree at most three. Take the ordered polars A,B at labels 1,2 in the [four normal forms](class672.md#weight-288-with-an-affine-factor-in-v). That two-form reduction only uses the ranks of A,B,A+B. Write t for their combined support dimension. The rank-four polar P at label 4 adds at most two dimensions since A+P has rank four. Choose its intersection with the t-space, send its other basis vectors to the next coordinate axes, then try all 28 nonsingular forms on this support. Test all seven ranks. The combined dimension is between six and eight.

For speed [the enumeration](check_high688.py) takes orbits of P by invertible shears fixing A,B, acting inside the t-space. These include substitutions by a common linear form whose coefficient vector pairs to zero with the shear direction, and two elementary substitutions whose target coordinates are unchanged. The orbit need only use a subgroup. Keeping one positive-sum quadratic word at each of 1,2,3,4 loses nothing. For a fixed polar all such words are translates and the four label points are affinely independent, allowing an affine translation of the other coordinates depending on the labels. The zero section stays zero. Try all allowed linear parts at 5 and 6. The last is forced and each sign is determined. The bound at nonzero frequencies in the other coordinates is seven in units of 32, with the same scaling after removing periods. This leaves 21,920 records, giving twelve classes n0 through n11.

### Disjoint triples at r=112

As in the [seven-bit comparison at 672](class672.md), remove three periods of U to write

    U = A + u(1+x·y),    A = [x=0]+[y=0],

with x,y triples. Indeed the two nine-dimensional sums 288 and 160 have joint allowance 128, forcing the periods, and the seven-bit test uses only U. The word W differs from U by a polynomial of degree at most two. On the three extra bits split off k nonsingular pairs and couple the remaining bits by ℓ independent slopes. Completing the pairs is allowed on both sections since U ignores those bits. The nonzero sum requires 224 = 2^(3−k) s for a corrected sum s on a (7−ℓ)-flat.

* At k=1, s=56, and ℓ=1 would give weight four on six bits, below the cubic minimum. Thus W is a corrected seven-bit word plus a split pair.
* At k=0, s=28 is impossible on seven bits by divisibility by eight. On five bits it would require weight two, also impossible. Thus ℓ=1. The coupling slope repeats magnitude 224 in W and must be a Walsh zero of U. The 28 zeros are precisely u+a·x+b·y with a·b=1. Simultaneous inverse-transpose basis changes on the triples act transitively on such pairs, permitting slope u+x₁+y₁. Both affine constants are tested.

Translate x,y in W alone by a shear to remove the quadratic corrections internal to either triple. This is possible because each cubic triple contributes its three internal pairs independently, and translating the product u(x·y) produces only allowed corrections involving u or affine terms. The remaining corrections are a common cross matrix and independent affine terms at the two u levels. Try all 512 matrices and all such affine terms. If F is the seven-bit transform before adjoining the extra bits, the split-pair test is |F|+2|Û|≤56 away from zero. For coupling slope L and sign σ use |F+σF(·+L)|+2|Û|≤56 away from zero and |F−σF(·+L)|≤56 everywhere. In either case require the correct positive sum. These tests give 14,338 records and four classes. Three coincide with the previous list and one gives n12.

### Joint check

The [signed Walsh search](equiv672.cpp) uses zero coefficient scaled to 672 for this weight. It merges the two lists and checks all 89 representatives together. The [census transcript](census688_checks.txt) verifies degree, weight, every period quotient via the rank of the Walsh support, and m for each model. See [the 13 representatives](high688_models.txt) and [generation counts](high688_checks.txt). Run `bash verify_class688.sh` and the three classification checks in [the progress note](progress688.md).

## Exclusion of the thirteen full-dimensional pencils

The [periodic calculation](pencil688.md) excludes A30 and the eight periodic P classes. For the thirteen other P models apply the [intersection comparison](pencil11_672.md) with

    D ≥ 302+3b/4,    D* = least even integer ≥ 302+3A/4.

Here A is the weight of the inactive correction on the zero section. The shared [checker](pencil11_672.cpp) now derives the threshold from the actual weight and tests the last-coordinate derivative directly. The [generators](pencil11_688.json) were selected from invertible transvections and sparse coordinate changes preserving both polars. Each is checked by finding all required translation offsets and testing the resulting maps on every point. The [transcript](pencil11_688_checks.txt) gives model number, pure masks, extensions, exact transforms and survivors. Across 4,842,283 pure masks and 113,998,730 extensions the intersection and cost comparisons discard every extension before any exact transform. Reproduce with `bash verify_p11_688.sh`.

**Transfer to larger weights.** The same calculation excludes every residue of weight at least 688 with one of these thirteen cubic parts and the same zero nine-flat, in the displayed coordinates. Indeed all possible phases still have the form T₀ plus an arbitrary quadratic or lower word, using the listed reference T₀. The actions used on this phase preserve the reference word and the direction of the cut. The joint constraints use only the phase, the zero section of the actual residue, and the lower bound on its weight. Any transformed actual residue still vanishes there. Discarding a phase by these constraints therefore applies to all such lower terms. The threshold increases with weight while the allowance for the odd defect decreases.
