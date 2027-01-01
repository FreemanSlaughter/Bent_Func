# Nine cubic classes and two quartic weight exclusions

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Progress608.pdf) · [Run the checks](verify_progress608.sh) · [Recorded output](progress608_checks.txt) · [Previous guide](progress592.md)

For a balanced Boolean function on twelve variables, nonlinearity at least 2012 is equivalent to an absolute Walsh peak at most 72. A [known construction](../lower_bound.py) attains 2010. We exclude the lowest remaining auxiliary weights in degrees nine and eleven by computer-assisted arguments. The conjecture remains open.

## Degree nine

Let Y=W_f/8 and split by parity into Y₀,Y₁. The words T=Y₀/2 and q=(Y₁−1)/2 modulo two share a nonzero cubic part. Define

    B=(Y₀−2T)/4 mod 2,    C=(Y₁−(−1)^q)/4 mod 2,
    b=wt(B on T=0),       c=wt C.

At weight 608 the [classification](nine608.md) gives nine affine classes of T satisfying the hyperplane condition. They group by the smallest weight of a hyperplane section. The phase covers include repeated representatives.

| Minimum | Classes | Reason for exclusion |
|---:|:---:|---|
|128|[A–E](phase608.md)|The section bounds exclude E. For A–D seven sections force b≥112, while the spectral and section bounds require b≤108.|
|192|[F,G](nine608fg.md)|For 784 remaining phase records a common nonzero cubic derivative costs at least sixteen corrections outside the zero label. The low-weight fourth parts are then incompatible.|
|224|[H,I](nine608hi.md)|Multiplication ranks, the quotient moment and integer weighted incidence bounds exclude the two disjoint-triples models.|

Combining with the [previous exclusions](progress592.md) and [hyperplane bounds](nine632.md) gives

    wt T ∈ {624} ∪ {640,648,…,1016}.

## Degree eleven

Use the [rank-ten normalization](allranks.md) and its X,Z,T. Write J=(Z−(−1)^T)/4 mod 2, t=wt T and w=wt J. Equivalently w counts the Walsh magnitudes 12,20,44,52. Write J=B+zL with z the radical bit, so the ten-bit B is quartic with prescribed fourth part and L has degree at most two. The letters B,T here have a different meaning from degree nine.

* [Weight 564](gap564.md) is impossible for **every** quartic on eleven bits whose fourth part is the divided square of a rank-ten alternating form. The proof uses no compatibility with the remaining Walsh coefficients.
* At [weight 568](vary568.md) the fourth part forces L=0. This already excludes balanced T by [the fixed-radical argument](progress560.md).
* If L=0 then B has weight 284. A [new bound on eight-flats](cut284.md) gives a [classification into five affine classes](form284.md). Both [biased values of t](biased568.md) fail for every class using the Walsh conditions. Weight 568 occurs as a quartic weight, even though it is excluded here.

The remaining degree-eleven intervals are as follows. They give necessary conditions only.

| t | w, step four | If J ignores the radical, step eight |
|---:|---:|---:|
|992|572–948|576–648|
|1024|572–800|none|
|1056|572–984|576–680|

## Scope and verification

The next weights to examine are 624 in degree nine and 572 in degree eleven. The latter must vary along the radical since 572 is not divisible by eight. The [degree-ten cases](progress560.md) are unchanged. The [earlier degree bound](../DegreeBound.pdf) excludes degrees at most eight, and balance precludes degree twelve.

Run **bash degree11/verify_progress608.sh** from the repository root with GNU C++17, Python 3.10 or newer and NumPy 2 or newer. Keep assertions enabled and compare standard output with [the recorded run](progress608_checks.txt). The ten-bit classifier also prints diagnostics on standard error. These scripts verify the new finite steps. Earlier reductions and classifications have their own proofs and checks. This is a research draft for independent mathematical review.
