# Excluding the unique quartic at weight 548

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Summary](../Quartic.pdf) · [Verification script](verify_quartic.sh) · [Recorded output](quartic_checks.txt) · [Earlier reduction](endpoint.md)

## Theorem and scope

Let f on twelve bits be balanced of algebraic degree eleven and have nonlinearity at least 2012. Write X and Z for the even and odd halves of the Walsh transform divided by four, using the [degree-eleven normalization](linear11.md). Set

    T=X/2 mod 2,    F=(X−2T)/4 mod 2,    J=(Z−(−1)^T)/4 mod 2,
    t=wt T,         w=wt J.

Then **w≥552**. That is, at least 552 odd-half Walsh coefficients must have original magnitudes in {12,20,44,52}. The [next argument](weight552.md) strengthens this to 560. This is a computer-assisted necessary condition. Existence of a balanced function at the target nonlinearity remains unresolved. This work does not settle the higher weights in degree eleven or the [other surviving degrees](models.md).

| Polar rank of T | t | Necessary w, step four | If J ignores the radical, step eight |
|---:|---:|---:|---:|
|10|992|552–948|552–648|
|10|1024|552–800|552–576|
|10|1056|552–984|552–680|

The [previous argument](endpoint.md) gives these upper endpoints, divisibility by four and w≥548. At equality the [only model](model548.md) is J=B+zL in the radical bit z with

    B=1+σ₃(x)+σ₄(x),     L=1+σ₂(x₁,…,x₆).

Here x has ten bits, the σ terms are elementary symmetric functions, and the polar of T on x is that of σ₂(x). We show this J cannot be completed to a pair of Walsh halves.

## Proof guide

For t=992 or 1056 put q=T on the ten-bit core, n=t/2, M=Δ_z F and u=wt(q+M). Only three u values are possible. Use the split x=(e,y+parity(e)·1111) with e on six bits and y on four. The switched case means that M depends on y. The indicator of the six labels of y weight 0,3,4 is denoted Q in the 384 argument. Its complement is denoted Q in the 512, 640 and balanced arguments.

| Case | Argument |
|---|---|
|384, H=0|[M independent of y](label384.md), then [all four sign families and joint test](joint384.md)|
|384, H≠0|[Geometric estimates](flat548.md) and [sign enumeration](free384.md)|
|512, M independent of y|[Uniform penalty](delta548.md), [28 labels](label576.md), [36 labels](label448_548.md)|
|512, switched|[Vanishing H](switchzero548.md), [five-bit polar](switchpolar548.md), [two final slope cases](zeroj548.md)|
|640|[All signs on the six-point circuit](u640.md)|
|t=1024|[Balanced reduction](bal548.md), [punctured rows and joint certificates](close548.md)|

Here H is the z difference of the correction V to a comparison word for Z. At 384 and 512 the key low-weight fact is that **V must meet at least 46 zeros of J** if H≠0 and wt V<256. The proof treats [weight 128](flat548.md), [weight 192](plane548.md) and [weights 224 and 240](higher548.md) using the [Kasami–Tokura classification](../spectral/zero.md). At 384 the comparison of both spectra uses that one normalized coefficient is zero and the other is ±1/2 at every frequency. Even a record meeting both separate sign tests can fail this condition.

When t=1024 the parity word includes z, so the biased split by u is unnecessary. The final computation checks 76,806 records with repetitions, excluding 38,782 by local inequalities, 37,991 by combined Fourier inequalities and 33 using the minimum weight of a degree-five word. Together these exclusions prove the theorem.

## Verification and limitations

Run `bash degree11/verify_quartic.sh` at the repository root. The script requires GNU C++17 with assertions enabled, Python 3.10 or newer, NumPy 2 and SciPy. It compiles in a temporary directory and runs the five largest sign searches in parallel. Allow several minutes. The integer validators test the proposed inequalities directly after any numerical search and fail on unresolved records. The [recorded output](quartic_checks.txt) gives the counts. The code checks finite steps of the argument. The reductions connecting them and the earlier bounds still warrant independent mathematical review.
