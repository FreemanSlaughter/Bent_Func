# Three small weights at polar rank ten

**Update.** See the [subsequent exclusions](progress.md) for the current status after this step.

**Freeman Slaughter** · University of South Florida · fslaughter@usf.edu

[Two-page summary](../RankTen.pdf) · [Run the checks](verify_ten.sh) · [Verification log](ten_checks.txt) · [Current ranges](allranks.md)

## Proposed result

Let f be a balanced Boolean function on twelve variables of degree eleven with Walsh peak at most 72. On the kernel of W_f/4 modulo two let T be W_f/8 modulo two. Assume its polar has rank ten. Write t=wt T, and let w count frequencies of original Walsh magnitude 12, 20, 44 or 52. Then **w=464, 520 and 528 are impossible**. We obtain the following necessary bounds.

| t | Earlier range | New range | If J ignores the radical |
|---:|---:|---:|---:|
|992|464–976|532–948|536–648|
|1024|464–992|532–800|536–640|
|1056|464–1008|532–984|536–680|

The first two range columns use multiples of four. The last uses multiples of eight. No endpoint is claimed realizable. This is a computer-assisted proof draft. Rank ten and the twelve-variable existence question remain open.

## Proof map

Start with the [normalization](linear11.md) and the [weight definitions](allranks.md). Write the core as x and the radical bit as z. On the two halves X,Z of the signed Walsh spectrum divided by four put

    F=(X−2T)/4 mod 2,       J=(Z−(−1)^T)/4 mod 2.

In particular w=wt J since, among the possible values of (−1)^T Z, the four with residue five modulo eight are −11,−3,5 and 13. Both F and J have fourth part the exterior divided square of the polar of T, and F+J has degree at most two. Their differences along z are quadratic or lower with common polar P.

The [ten-bit gap](quartic10.md) leaves precisely the three possible weights below 532, all with J independent of z. The [classification](form10.md) adds uniqueness up to affine equivalence at ten-bit weights 260 and 264 to the known minimum case 232. The 545988 and 906120 comparisons include repetitions. Consequently Δ_z F is affine in the small-weight cases.

* At t=1024, the [balanced proof](bal10.md) uses a shear to remove Δ_z F, then separates two slice sums and two slice differences. The [flat calculations](r10flats.md) handle low-weight corrections. At w=464 the [twelve-point moment enumeration](r10moment464.md) covers all polar corrections by 194369 representatives. The final 39, 4 and 4 cases are rejected by [integer inequalities](check_bal10.py) with [certificates](bal10.json). Their counts refer to necessary data after the preceding reductions.
* At t=992 or 1056, first treat [Δ_z F=0](tenzero.md) and [Δ_z F=1](tenone.md). In the latter argument the relevant minimum at w=464 on the 528-point level is 66. A separate signed-transform argument on twelve points excludes the residual case.
* For a nonconstant affine difference use [the shared inequalities and weight 528](aff528.md), [weight 520](aff520.md) and [weight 464](tenaff.md). The last comparison tests 18084594 and 4626006 hyperplanes in the two orientations. Its exceptional cases use [a separate nine-bit check](check_tennine.cpp) and an integer lift.

## Restrictions beyond the first three weights

Let Q be the ten-bit polar of T. Put i=rank(P)/2 and j=rank(P+Q)/2. The [rank-pair bounds](r10pairs.md) give the upper limits, exclude (5,5) for every t, and exclude (4,5),(5,4) at t=992. The [joint cell estimate](r10joint.md) and [radical argument](r10last.md) exclude both of the latter pairs also at t=1056. The [balanced comparison](r10b45.md) also excludes (4,5) at t=1024. In particular the only case left with i+j≥9 is (5,4) at t=1024. The [last high pair](r10b54.md) requires 596≤w≤636 and wt(Δ_z J)=496. These arguments apply without a small-weight hypothesis.

If P=0 then Δ_z J=0 by the first row of the rank-pair table, and w is divisible by eight. At t=992 this already gives 648 after rounding, and at t=1024 it gives 640. For either biased t, [the affine difference bounds](genbias.md) give 648 for nonconstant Δ_z F. The [constant-one exclusion](genone.md) eliminates Δ_z F=1 for every larger w. Finally [the fixed-radical proof](genzero.md) gives 680 at t=1056 when both differences vanish. In this last branch for either biased t both pairs of corresponding slices agree modulo 32.

At the [boundary weight 532](boundary532.md) the only possible J up to affine coordinates is 1+σ₃(x)+σ₄(x)+zx₁x₂, and (i,j)=(1,4). The balanced case reduces further to two possible differences of F and sparse parity corrections. The next digit of the two slice sums also has a combined count of zero or 64 in the branch where the first X correction vanishes. Whether these conditions can hold together with the exact Walsh identities is open.

## Reproduction

From the project directory use Bash, GNU g++ with C++17, Python 3.10 or newer and NumPy. Run

    bash degree11/verify_ten.sh > /tmp/ten.txt
    diff -u degree11/ten_checks.txt /tmp/ten.txt

Set SERIAL=1 to avoid simultaneous runs. Some progress counts go to standard error. Keep the earlier sources in place, particularly check_quartic8.cpp. Assertions must be enabled. The script runs the new comparisons, generates the flat list and candidate records and feeds them into the subsequent tests. The [boundary checker](check_bal532.py) and [its multipliers](bal532.json) concern a necessary reduction only. All certificate checks use integer arithmetic and require no optimization solver. The earlier quartic tables have their own [verification script](verify_frontier.sh). Reproducing the calculations does not independently verify the mathematical reductions.
