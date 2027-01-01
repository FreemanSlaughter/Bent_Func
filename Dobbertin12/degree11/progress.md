# Bounds in degrees nine through eleven

**Subsequent result.** [Excluding weights 384 and 532](boundary.md) gives the updated bounds and proof guide.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Short summary](../ThreeDegrees.pdf) · [Combined check](verify_progress.sh) · [Verification log](progress_checks.txt)

For a balanced Boolean function on twelve variables, nonlinearity at least 2012 is equivalent to Walsh peak at most 72. The results below are necessary conditions in a computer-assisted proof draft. They leave a gap between the [known example at 2010](../lower_bound.py) and the target. No function meeting the target was found, and no general impossibility proof is claimed.

## Degree eleven

Use the [normalization](allranks.md) and [previous reductions](ten.md). Write t for the weight of the quadratic T on the even half, and w for the weight of J on the odd half. Only polar rank ten remains under the previous reductions. Write z for its radical coordinate, Q for its core polar, L for the difference of J along z and P for the polar of L.

* [The last high pair](r10b54end.md) gives rank P + rank(P+Q) ≤ 16 for every t.
* [Four sections at 532](cells532.md) exclude this weight at t=1024. The mixed polar case is included. The corrected [final calculation](cells532zero.md) uses seven weight pairs and the required Walsh zero.
* [The transverse gap](gap540.md) forces L=0 at w=536 and excludes 540 for every t. [The weight-268 classification](b536.md) handles L=0 at 536 for t=1024.
* [Reconstructing from sparse corrections](sparse16.md) cuts the upper bound at t=1024 and L=0 from 640 to 576.

| t | Necessary range for w | If L=0 |
|---:|---:|---:|
|992|532–948, except 540|536–648|
|1024|544–800|544–576|
|1056|532–984, except 540|536–680|

The middle column uses multiples of four, the right column multiples of eight. The first untreated boundary consists of the two biased weights at w=532, with [one J model](boundary532.md). The balanced fixed-radical branch has just five possible weights. The varying-radical branch at t=1024 starts no lower than 544.

## Degree nine

Here Y=W/8 has linear parity. Normalize the parity bit and let T=Y₀/2 modulo two on the even half. By the [earlier comparison](frontier.md), the odd phase is genuinely cubic and has the same cubic part as T. The following restrictions refer to wt T, a different variable from the degree-eleven weight w.

* [Plane comparisons](cubicplanes.md) and [moments over the phase support](cubicflat.md) eliminate the two minimum types at weight 256.
* [The two quadratic sections](cubicfactor.md) exclude weights 480 and 496. [Four-point projections](cosets.md) exclude the factored type at 448.

Only two possibilities below 512 remain. At 384 the two quadratic sections of the phase must have rank eight and disjoint Walsh supports. There are 266 triples of section weights with the common-radical dimension recorded. At 448, T must be a sum of two disjoint products of three independent coordinates after affine change. The arguments do not exhaust the weights from 512 upward.

## Degree ten

Let Q be the parity of W/8. The [hyperbolic case](../degree10/hyperbolic.md) was excluded earlier. The new results concern the other two quadratic forms of polar rank two.

* For [balanced parity](../degree10/balanced2.md), Q=ab+c, the four odd phases cannot all be quadratic or lower of rank at most four.
* For [elliptic parity](../degree10/elliptic_one.md), Q=a+b+ab, assume the three odd phases are quadratic or lower, with at most one of rank above four. Including the [previous exclusion](../degree10/elliptic.md), the only rank triple left is (8,4,4), up to order. The even phase vanishes. The common fourth part is nonzero. If decomposable, it equals one of the smaller divided squares and the even correction is a single six-flat.

These statements do not settle larger phase ranks, common cubic parts or the higher polar ranks of Q.

## Verification

From the project root, run the following with GNU C++17, Python 3.10 or later and NumPy.

    bash degree11/verify_progress.sh > /tmp/three-degrees.txt
    diff -u degree11/progress_checks.txt /tmp/three-degrees.txt

Progress counts may be printed on standard error. No optimization solver is needed. The script regenerates the finite comparisons in this installment. The analytic deductions, including the reductions to the enumerated objects, still require mathematical review. Earlier checks have [separate instructions](ten.md).
