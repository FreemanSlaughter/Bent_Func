# Five cubic classes and a unique quartic at the next two weights

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Progress624.pdf) · [Run the checks](verify_progress624.sh) · [Recorded output](progress624_checks.txt) · [Previous guide](progress608.md)

A balanced Boolean function on twelve bits has nonlinearity at least 2012 precisely when its absolute Walsh peak is at most 72. A [construction](../lower_bound.py) attains 2010. The two computer-assisted exclusions below strengthen necessary conditions for exceeding 2010. They do not settle Dobbertin’s conjecture.

## Degree nine

Split Y=W_f/8 by parity into Y₀,Y₁ on eleven bits. The binary words T=Y₀/2 and q=(Y₁−1)/2 modulo two have the same nonzero cubic part. The [classification at weight 624](nine624.md) gives five affine classes of T with neither level containing a hyperplane. They are distinguished by absolute Walsh histograms. Each fails the additional conditions on the Walsh coefficients.

| Smallest section | Classes | Exclusion |
|---:|:---:|---|
|128|A–C|[Seven inactive sections](phase624.md) eliminate all phase records.|
|192|D|[Incidence and a derivative](nine624d.md) reduce to five records and exclude all five.|
|224|E|[Section and pair bounds](nine624e.md) leave 39 records. [Radical restrictions and 69 integer inequalities](last624e.md) exclude them.|

Together with [the earlier bounds](progress608.md) and the [exclusion of 632](nine632.md) this requires

    wt T ∈ {640,648,…,1016}.

## Degree eleven

Use the [rank-ten normalization](allranks.md) with X,Z the two halves of the signed transform W_f/4. Write T=X/2 mod 2, J=(Z−(−1)^T)/4 mod 2, t=wt T and w=wt J. Here w counts the original magnitudes 12,20,44,52. The polar Q of T has rank ten and the fourth part of J is its divided square Γ(Q).

At w=572 there is [one affine class](vary572.md) of such quartics. In ten bits x and the radical bit z, with elementary symmetric functions σᵢ, it is represented by

    J=1+σ₃(x)+σ₄(x)+z x₁(1+x₂+x₃+x₄).

The section weights are 232 and 340. The radical derivative has weight 256 on ten bits. Its polar has rank two. The representative exists as a quartic. Its **Walsh compatibility** fails in all three cases.

* [Balanced parity](balanced572.md) fails by integer bounds, a moment calculation and the required Walsh zero.
* [Biased parity](b572.md) splits according to the weight m of the radical derivative of F=(X−2T)/4 modulo two. The [label analysis](b572labels.md) excludes m=256,768. For m=512 the [small-cost calculation](b572switch.md) and [remaining switching cases](tail572.md) use eight-variable level bounds, projections of supports and signed transforms.

| t | w, step four | If J ignores the radical, step eight |
|---:|---:|---:|
|992|576–948|576–648|
|1024|576–800|none|
|1056|576–984|576–680|

The next weights to examine are 640 and 576 respectively. None of these necessary intervals asserts that an endpoint occurs. The [degree-ten cases](progress560.md) are unchanged. The [earlier degree bound](../DegreeBound.pdf) excludes degrees through eight, and balance excludes degree twelve.

## Correction and verification

The previous balanced weight-532 decoder added a quadratic twice. Its section test admitted 470 tuples. The [corrected calculation](cells532.md) admits 18,990 and requires a new [final comparison](cells532zero.md). The replacement proof again excludes that weight. The 624 and 572 arguments do not use the old decoder.

Run **bash degree11/verify_progress624.sh** from the repository root with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. Compare with the recorded output above. For the 532 correction run **bash degree11/verify_progress.sh** and compare with [the corrected output](progress_checks.txt). Keep assertions enabled. The checkers reproduce finite calculations. The mathematical reductions, including prior work used for cumulative bounds, remain research drafts for independent review.
