# Dobbertin’s conjecture in twelve variables

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Two-page summary](../Progress664.pdf) · [LaTeX](../Progress664.tex) · [Run the new checks](verify_progress664.sh) · [Previous stage](progress648.md)

**The unrestricted problem remains open.** The [known construction](../lower_bound.py) gives balanced nonlinearity 2010. A balanced function with nonlinearity at least 2012 would have absolute Walsh peak at most 72. The following draft arguments narrow the search in degrees nine and eleven. Each weight concerns an auxiliary word. The intervals are necessary conditions and do not assert the existence of a candidate at any weight.

| Degree | Earlier range | Current necessary conditions |
|---|---|---|
|9|656–1008 in steps of eight|**672–952** in steps of eight, 36 possible weights|
|10|16 open parity types|Unchanged|
|11|Biased correction weight at least 580, balanced at least 584|**At least 584 throughout** and the correction must vary along the radical|

## Degree nine

Use the [cubic phase reduction](../spectral/cubic.md). The two directions of the argument are independent.

1. **Weight 656.** The [seven light-section classes](progress656lo.md) and the [boundary class](high656hi.md) had already been excluded. The preliminary comparison on the other four classes used one endpoint for each group with equal incidence floors. That grouping suffices for the incidence test. It can lose larger allowances in a later comparison. The [replacement proof](finish656.md) starts with all 728 masks, expands 1,231 endpoints to 9,269 steps, and uses the common cubic part of the eight section derivatives. Every step fails. The old list of 134 records is unnecessary.
2. **Weight 664.** The [classification and exclusion](nine664.md) leave a unique cubic before phase tests. The [phase generator](phase664gen.md) covers it with 66,840 masks. The final mask violates four incidence inequalities. An [independent sharp lower bound](inactive664.md) for the inactive weight uses the polynomial conditions alone.
3. **Upper bound.** The [support and spectral argument](upper968.md) lowers the upper bound to 968. The [two minimum derivatives](upper960.md) then exclude 968. At 960 a [stronger contraction bound](upper76.md) and [binary section argument](upper76end.md) eliminate the case where the entire phase spectrum is divisible by 64. The [last Walsh argument](upper952.md) excludes the only remaining type at 960.

The next weight to classify is 672. At the other end 952 is still possible under these tests.

## Degree eleven

In the [rank-ten notation](allranks.md), t is the weight of the quadratic parity T, and w is the weight of the quartic correction J. The earlier reductions leave rank ten alone.

* **All fixed radicals.** The [level bound and exclusion](fixedrad_end.md) cover every w≥600 where J is constant along the radical of T. The enumeration on eight bits gives 92,621 records with repetitions. Each would place a word of weight at most 272 in a coset already excluded. The [earlier tests](fixedrad_uniform.md) cover the lower weights. This proof needs no classification at ten-bit weight 300.
* **Varying radical at 580.** The [two classes](vary580.md) had been excluded for balanced parity [in A](balanced580.md) and [in B](balanced580b.md). The [biased calculation](b580.md) now excludes both classes at t=992 and 1056. It includes a signed template in class B and integer certificates for the final comparisons.

| t | Remaining w, in steps of four | Classes still open at 584 |
|---:|---:|---|
|992|584–948|II and III|
|1024|584–800|II and III|
|1056|584–984|II and III|

The next low-weight cases are [the two rank-four variations at 584](status584v.md). The upper bounds are from the [rank-pair calculation](r10lp.md). In degree ten the [seventeen-type framework](../degree10/allranks10.md) has excluded hyperbolic rank two. [Hyperbolic rank four](../degree10/rank4.md) remains partially reduced.

## Provenance and verification

This stage builds on [the repository revision at 6b142b2](https://github.com/FreemanSlaughter/Bent_Func/commit/6b142b2ca4408937d5787b8049a2ba2c90c91934). The [prior guide](progress648.md) records the results used here. The older PDF and endpoint lists are snapshots of that stage. No claim of publication priority is intended.

From this directory, use Python 3.10 or newer, NumPy 2, GNU C++17 and Bash, with assertions enabled.

    bash verify_progress664.sh

This reruns all new finite checks and compares the outputs with the stored transcripts. The [656 stage](finish656_checks.txt) starts with the earlier list of 728 masks. The [664 stage](664_checks.txt) generates the masks from scratch. There are separate checks for the [upper inequalities](upper968_checks.txt), [two derivatives](upper960_checks.txt), [linear systems](upper76end_checks.txt), [biased comparisons](b580_checks.txt) and [level enumeration](levelgap_checks.txt). Each transcript matched in the combined run. The proofs include mathematical arguments that require human review. The scripts check finite calculations only.

For the earlier inputs, [verify_656hi.sh](verify_656hi.sh) reconstructs the phase list and applies the replacement proof. The classification and phase stages were rerun and matched the prior record. The unfinished endpoint driver in that revision lacked its JSON certificate. It is superseded here. [verify_progress648.sh](verify_progress648.sh) also runs the light-section and other earlier checks. These older dependencies were not all rerun for this update.
