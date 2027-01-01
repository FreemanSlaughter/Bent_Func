# Twelve variables after the two weight-512 exclusions

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Models.pdf) · [Finite checks](verify_models.sh) · [Recorded output](models_checks.txt) · [Earlier reductions](next.md)

The question is whether a balanced Boolean function on twelve variables can have nonlinearity at least 2012, equivalently Walsh peak at most 72. **The general question remains open.** These are draft necessary conditions. The same integer can refer to different words, especially 512 in degrees nine and eleven.

**Update.** The [subsequent proof](endpoint.md) excludes all four u=448 rows below and classifies the quartic at 548. The rest of this page records the earlier stage of the argument.

## Degree nine

On the even half of W/8 write T=W/16 modulo two. Together with the [previous reductions](next.md), the two exclusions give

    520 ≤ wt T ≤ 1016,    8 divides wt T.

T is nonconstant on every affine hyperplane. These are outer bounds and the next weight has not been shown attainable.

The [two types at weight 512](types512.md) are exhausted as follows.

1. For [T=zab+ucd+zue](typei512.md), thirteen choices of sections reduce a cover of 231072 phase records to 456. The mixed group of 102 and the asymmetric group of 300 are excluded there. The [uniform rank-six proof](class0.md) treats 45 records using a free direction and nine using four couplings. For the latter it compares seven derivatives and examines low-weight fourth parts. The two largest lists contain 5262622 and 3398934 records, including the two-factor rank-six family at weight 56.
2. For [T=zab+u(ac+bd)](typeii512.md), 9917 phase records give 83 profiles after the spectrum bound. The sections leave two groups of seven and 42 records. Their moment bounds are incompatible with the allowed defects.

The counts concern covering lists and can include equivalent forms.

## Degree eleven

Use the [rank-ten normalization](allranks.md) with t=wt T, w=wt J. Ranks below ten were excluded previously. In particular w counts odd-half Walsh magnitudes 12, 20, 44 or 52.

| t | Necessary range of w | If J ignores the radical |
|---:|---:|---:|
|992|544–948|552–648|
|1024|548–800|552–576|
|1056|544–984|552–680|

The steps are four and eight respectively. The [balanced exclusion](close544.md) at 544 reduces to 576 records. The Fourier comparisons exclude 523. For the remaining 53, a sparse lift permits at most 60 zero differences, in conflict with the minimum 64.

At w=544 the only outstanding model has [J=B+zL](vary544.md) and t=992 or 1056. With e on four bits, y on six and z the radical bit write

    A=[wt y=0,5,6],   Q=⌈wt y/2⌉ mod 2,   L=[wt e=0,3,4],
    B=A+LQ+[e=1111],   M=Δ_z F=L+β(e)+v·y,   u=wt(q+M).

Here β is affine, q=T on the ten-bit core, and n=wt q=t/2. The earlier [label](label544.md) and [switching](switch544.md) arguments exclude u=576. **Every case at u=512 is now excluded.**

* With v=0 the two possibilities are [wt M=640](labels_next.md) and [wt M=384](labels_ten.md). They use simultaneous Fourier tests and sparse lifts, respectively.
* With v nonzero, the partial transforms yield a penalty of at least 1536. The [pure cubic comparison](pure512.md) and [remaining section analysis](switch512.md) finish this case.

Thus **u=448 is necessary**. In the chosen normalization q+M=Q. Let H be the z difference of (Z−Z*)/8 modulo two for the lift defined in the switching proof, and C the homogeneous part of degree three in y alone of H. The remaining cases satisfy the following restrictions.

| n | v | wt M | Necessary condition at u=448 |
|---:|:---:|---:|---|
|496|0|384|[C=0](label448.md)|
|496|nonzero|512|[C=0](pure448.md)|
|528|0|640|[C=0](six448.md)|
|528|nonzero|512|[C=0 or a product of three independent forms in top degree](volume448.md)|

In the last row C nonzero also requires both H and the lift correction V to have weights in {128,192}. **The case C=0 is open in all four rows.** It permits terms involving labels, including cubic terms. A direct next step is to classify the affine families of y polars in these rows. Higher w also remain to be considered.

## Degree ten

For elliptic rank-two parity of W/8 and three quadratic odd phases, the triple **(8,6,2) is excluded**. The numbers are the ranks of the three polar forms. The [positive-weight proof](../degree10/elliptic862.md) forces the even word T to vanish. Then the common fourth part is treated [inside the eight polar coordinates](../degree10/elliptic862zero.md), [outside them](../degree10/elliptic862out.md), and [when zero](../degree10/elliptic862last.md). The review also clarified the low-weight alternatives in the earlier [8,4,4 proof](../degree10/elliptic844.md). The other surviving tuples, cubic phases and larger parity ranks are separate problems.

## Verification

From the repository root run `bash degree11/verify_models.sh` with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. Compare the output to [the log](models_checks.txt). The checks use assertions and include the added low-weight families. They verify finite computations. Correctness of the mathematical reductions, including the cited earlier lemmas, still requires independent review.
