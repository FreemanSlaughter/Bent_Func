# Uniform bounds from the cubic part for b362, b363 and h101

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Take the cubic part of one of the three [eleven-variable models](full704_models.txt), up to linear changes. Allow **all lower terms** of the residue T. With the [usual notation](phase576.md), the following bounds hold for every weight w≥712.

| Top | Uniform inactive weight floor β | Additional restriction | Even defect D at least |
|---|---:|---|---:|
| b362 | 12 | | 322 |
| b363 | 8 | No weight 712. At 720, b≥18. | 326 |
| h101 | 10 | No weight 712. | 324 |

Here D is even and D≥1+7w/16+3b/4. For b363 use the uniform floor starting at 728. The step size in w is eight by divisibility of cubic weights in eleven variables.

## Gram bounds

Use the [affine moment argument](b688_phase.md). For the inactive indicator X=(1+T)B, write G for its affine-by-quadratic moment matrix, including lower degrees in both lists. The affine-by-affine block has fixed rank r>0. If the homogeneous linear forms in its radical have image of dimension u under G modulo the constant row, then rank G=r+1+u. Consequently b≥2 rank G−r=r+2+2u.

The [checker](uniform_fl704.py) computes G using the triple products of ANF terms in T. In degrees nine and eight only triples of cubics or two cubics and one quadratic contribute. Thus the system is affine in 55 unknowns. Eliminate a pivot of the fixed nonzero constant row. For b362 the radical on homogeneous forms has dimension five, and requiring vanishing modulo the constant row on any one of its 31 hyperplanes gives inconsistent equations. Hence u≥2. For b363 vanishing on the full seven-dimensional radical is inconsistent, so u≥1. The ranks r are respectively 6, 4 and 8. For h101 use u≥0.

## Two short low-weight classifications

Index coordinates from zero. Use the labels below, leaving the other coordinates as the core. Every cubic term contains a label, so each slice is quadratic or lower on the core. Put W=2048−2w and let N be the core size.

| Top | Label coordinates | N | Required W | Polar ranks after normalization, in binary label order |
|---|---|---:|---:|---|
| b363 | 0,9,10 | 256 | ≥608 | 0,2,4,6,4,6,4,6 |
| h101 | 0,4,7,8 | 128 | ≥624 | 0,2,2,4,2,4,4,6,2,4,4,6,4,6,4,6 |

A rank-r slice contributes at most N/2^(r/2) to W. Some label must have rank at most two, since otherwise W≤512. Translate such a label to zero. Its polar is zero or a wedge of two independent covectors. There are 1+(N−1)(N−2)/6 choices. All other polars differ from it by fixed sums of singleton polars contributed by the cubic part. Testing the sum of slice maxima leaves two choices for b363 and five for h101, **each with a zero polar somewhere**. Translate that label to zero. The ranks now have the stated pattern, with total maximum 672 in both cases.

The zero label must have zero linear part or its lost contribution alone exceeds the slack. At a singleton label the homogeneous quadratic has positive maximal Walsh sum at zero, checked directly. Its Walsh support therefore equals its polar image. For h101 all four singleton slopes must lie in their polar images, since each lost contribution would cost 64 and the slack is only 48.

For b363 the first singleton has cost 128 and its slope lies in the polar image. Each other singleton has cost 64. If its slope misses the polar image, the label obtained by adjoining the first singleton also misses. Indeed the latter polar image is the direct sum of the two images. The added slope lies in that sum, since it is the first singleton slope plus the core linear part from terms with both labels. This last part is zero or the coordinate of index 8, in the corresponding second image. The homogeneous quadratic on this doubleton also has maximal Walsh sum at zero. Thus both contributions disappear, costing 64+32>64.

It remains to enumerate tuples in the singleton polar images. Translating the core adds the simultaneous tuple of polar evaluations on the translating vector. The quotient leaves **four** slope representatives for b363 and **two** for h101. With the zero-label slope fixed, the singleton slopes determine all mixed quadratic terms. Try all label-only terms through degree two, including the constant. Sum the signed slice contributions to obtain the weights.

* b363 has only 704 and 720 in the stated range. The unique retained word at 720 is the homogeneous cubic. Its moment ranks are r=4 and rank G=11, giving b≥18.
* h101 has only 696 and 704 in the stated range.

These claims concern all residues with the indicated cubic parts. No compatibility with an odd phase was used in classifying their low weights.

Run `python3 uniform_fl704.py` in this directory and compare the [transcript](uniform_fl704_checks.txt).
