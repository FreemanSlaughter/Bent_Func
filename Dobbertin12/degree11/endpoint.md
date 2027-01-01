# Excluding weight 544 and identifying the quartic at 548

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Endpoint.pdf) · [Verification](verify_endpoint.sh) · [Recorded output](endpoint_checks.txt) · [Previous results](models.md)

## Result and scope

Suppose f on twelve bits is balanced, has algebraic degree eleven and has nonlinearity at least 2012. Equivalently the Walsh peak is at most 72 under the first two assumptions. In the [degree-eleven normalization](linear11.md) the parity of the Walsh transform divided by four splits it into even and odd halves X and Z after scaling and a common sign adjustment. Set

    T=X/2 mod 2,    F=(X−2T)/4 mod 2,    J=(Z−(−1)^T)/4 mod 2,
    t=wt T,         w=wt J.

Thus w is the count of odd-half Walsh magnitudes in {12,20,44,52}. Combining the [rank reductions](allranks.md) with the arguments below, **the lower bound on w is now 548 for all three weights t**. At equality there is a unique quartic model for J. The [next installment](quartic.md) excludes this model, raising the bound to 552.

| Polar rank of T | t | Necessary w, step four | If J ignores the radical, step eight |
|---:|---:|---:|---:|
|10|992|548–948|552–648|
|10|1024|548–800|552–576|
|10|1056|548–984|552–680|

This is a computer-assisted exclusion in degree eleven. It neither constructs the desired balanced function nor proves its nonexistence. In particular the [degree-nine and degree-ten questions](models.md) are separate.

## Why 544 is excluded

The [fixed radical](fixed544.md) and [balanced parity](close544.md) cases were already excluded. At 544 the [varying radical](vary544.md) gives a single quartic in coordinates (e,y,z) of dimensions (4,6,1). With z the radical coordinate put

    L=[wt e in {0,3,4}],   A=[wt y in {0,5,6}],   Q=⌈wt y/2⌉ mod 2,
    J=A+LQ+[e=1111]+zL,    T=q(e,y),   n=t/2,
    M=Δ_z F=L+β(e)+v·y,    u=wt(q+M).

Here β is affine. The [previous reductions](models.md) exclude 576 and 512, leaving u=448. Translation gives q+M=Q. Write C for the pure cubic on y of H, the z difference of the correction V defined in the [lift calculation](switch544.md). These are all four remaining rows.

| n | v | wt M | No pure cubic | Pure cubic |
|---:|:---:|---:|---|---|
|496|0|384|[Ten ordinary labels](m384.md)|[Earlier exclusion](label448.md)|
|528|0|640|[Section polars](polar640.md) and [affine sections](affine640.md)|[Earlier exclusion](six448.md)|
|496|nonzero|512|[Switched families](family448.md)|[Earlier exclusion](pure448.md)|
|528|nonzero|512|[Switched families](family448.md)|[Reduction](volume448.md) and [decomposable cubic](decomp448.md)|

The zero-cubic argument allows mixed terms in e and y. For v nonzero, restrict D to the hyperplane M=0 in each y section. A constant nonzero restricted polar is [impossible](constant448.md). A varying restriction must use one direction of variation, with eight zero sections. The [cost calculation](family448.md) excludes all such directions. At zero restriction we treat varying full polars and then constant full polars. The latter use the [higher minima](switch5.md) and two lifts for [constant signs on each label](sparse448.md) and [slopes supported on six labels](slope448.md).

For the decomposable cubic, distinguish a nonzero restriction to ker v from the product of v·y and a rank-two polar. The [nine rows for the product case](decomp448.md) allow an affine variation between the two slopes and include zero excess. The only odd sum of constants used throughout the final sign enumeration is the one obtained from F₀, whose fourth term on the labels is fixed. In general the analogous sum for D restricted to M=0 need not be odd.

## What comes next

At 548 write x on ten bits. Up to affine coordinates preserving the extended polar, the [only class](model548.md) is

    J(x,z)=1+σ₃(x)+σ₄(x)+z(1+σ₂(x₁,…,x₆)),

where σ denotes elementary symmetric functions. The radical difference has weight 448. Its polar and the sum of that polar with the polar of q have ranks six and four. For biased t this confines the new u to 384, 512 or 640. The model is a candidate for J only. The number 448 in this paragraph counts the support of Δ_z J, a different quantity from u in the exclusion at 544.

## Reproduction

Run `bash degree11/verify_endpoint.sh` at the repository root with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. The script runs the eleven checks for this installment, generating the orbit header in a temporary directory. Compare with the [recorded output](endpoint_checks.txt). Earlier scripts and proof guides are linked from the [previous summary](models.md). The assertions check finite computations. The mathematical reductions and their dependence on earlier results require independent review.
