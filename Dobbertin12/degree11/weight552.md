# Weights 552 and 556 in degree eleven

**Update.** The [subsequent proof guide](progress560.md) gives the current case list and exclusions at 560. This page records the preceding stage.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../Weight552.pdf) · [Verification script](verify_552.sh) · [Recorded output](checks_552.txt) · [Previous argument](quartic.md)

## Result

Let f on twelve bits be balanced of algebraic degree eleven and have nonlinearity at least 2012. In the [degree-eleven normalization](linear11.md), let X and Z be the even and odd halves of the Walsh spectrum divided by four, with the common sign adjustment. Put

    T=X/2 mod 2,    F=(X−2T)/4 mod 2,    J=(Z−(−1)^T)/4 mod 2,
    t=wt T,         w=wt J.

Then **w≥560**. Equivalently at least 560 of the original Walsh coefficients have magnitude in {12,20,44,52}. This is a computer-assisted necessary condition, conditional on the earlier reductions in these notes. The existence of a balanced function at the target nonlinearity remains unresolved.

| Polar rank of T | t | Necessary w, step four | If J ignores the radical, step eight |
|---:|---:|---:|---:|
|10|992|560–948|560–648|
|10|1024|560–800|560–576|
|10|1056|560–984|560–680|

The [previous proof](quartic.md) gives the lower bound 552, the upper endpoints and the step sizes. Write Q for the rank-ten polar of T, z for the radical coordinate and x for the ten core coordinates. The fourth part of J is Γ(Q), the divided square of Q. In paired coordinates this is the sum of the ten products of two distinct whole pairs. In particular J=B(x)+zL(x), where L has degree at most two. A fixed radical means L=0.

## Why 552 is impossible

1. With a fixed radical, B weighs 276. The [four-section classification](form276.md) gives exactly two affine classes. All 12,506,408 records, including repetitions, were matched to a representative by verifying an isometry and all 1024 signed-transform entries. A contraction argument shows the fourth part itself recovers Q.
2. For [biased T](biased552.md) the difference of F along z is affine. A level weight bound makes one of the cubic corrections vanish on the zero level of this difference. This reduces the nonconstant case to ten-bit quadratic additions and hyperplane tests. The least excess over the available bound is 736. Constant differences are excluded separately.
3. For [balanced T](bal552.md) a common shift of sixteen six-variable syndromes accounts for a quartic correction. This rules out the first model and all nonzero corrections in the second. Four possibilities remain after the Gram rank test. Their required parity weights are 20,24,24,24 and the certified upper bounds are 15,14,14,14.
4. With a [varying radical](vary552.md), minimizing the transverse section weight leaves 232,260,264,268. Affine eight-flat sums and signed quadratic sums in ranks four and six exclude all of them.

## The next weights

At [556](gap556.md) a fixed radical would require weight 278 on the core, impossible by divisibility. The varying-radical proof extends with adjusted thresholds. This gives the new bound.

At [560](vary560.md) the varying-radical quartics form exactly two affine classes. Their differences have polar ranks two and eight, and in both cases the two displayed sections have weights 232 and 328. Their compatibility with the Walsh halves is open here. The fixed-radical branch at 560 requires the classification of core quartics at weight 280. Higher weights and the [other surviving degrees](models.md) also remain.

## Reproduction

Run `bash degree11/verify_552.sh` at the repository root with GNU C++17, Python 3.10 or newer and NumPy 2. Keep assertions enabled. The script compiles into a temporary directory, checks the classification and the two parity cases, then verifies the varying-radical calculations including those at 560. The full classification takes most of the running time. Integer certificates suffice for the linear inequalities. The script checks the new finite steps. The linked earlier computations have separate verifiers, and the mathematical reductions still warrant independent review.
