# Both biased parity weights at 536

For a balanced twelve-variable function of degree eleven with Walsh peak at most 72, assume the [rank-ten normalization](ten.md). Then **w=536 is impossible at t=992 and t=1056**. The [transverse gap](gap540.md) forces J to ignore the radical bit, so this covers every biased case at this weight. The [balanced proof](b536.md) already handles t=1024.

On the ten-bit core use the [weight-268 model](b536.md). Write z for the radical and x for the core. In the notation of [the two-channel proof](aff528.md),

    n=t/2,    J=B(x),    F=A(x)+zL(x),

where A+B is quadratic or lower and L is affine. Here L denotes the difference of F. The roles of T and T+L in the scans below are interchangeable as far as coordinate choices are concerned. Each has the prescribed nonsingular polar, so a translation makes the one being tested q or 1+q, with q=m mod 2 in the weight-268 model. Indeed the two levels have sizes 528 and 496. The change of B under translation is q times a linear form plus a quadratic or lower word by contraction of its fourth part. As in the earlier proof this is absorbed into the enumerated quadratic on the counted level, with at most an affine sign modulation on the other.

The allowance after the odd-half baseline and a zero of X is

    b(n)=136n+63488−112·536−256,    b(496)=70656,    b(528)=75008.

The [checker](check_biased536.cpp) reuses the exact quadratic scan and the odd-channel test in [check_aff528.cpp](check_aff528.cpp). Compile with GNU C++17 and optimization, keeping assertions enabled.

## L=0

Let h be the weight of A on T=0 and W the unnormalized transform of T(−1)^A. By the [discrete estimate](tenzero.md), including the [uniform congruence](genzero.md), necessarily

    80n+224h+1024 ≤ 144n+224h−4 Σ (|W|−16)₊ ≤ b(n).

The ten-bit scan tries all quadratic corrections A+B through the resulting cutoff on h. The middle expression is too large in every case.

| n | Cutoff | Corrections | Minimum h | Minimum expression |
|---:|---:|---:|---:|---:|
|496|133|576|90|73120|
|528|141|10022|86|76576|

## L=1

This follows also from [the general exclusion](genone.md). For a direct check, write D,D′ for the corrections of the two differences along z, as in the two-channel proof. The active correction A+1+D costs 224 per one and has at least 66 ones on T=1 by the moment bound. The inactive cost is 112(1024−n). This already exceeds b(496). For n=528 a nonzero D′ would cost a further 192·46, since at least (128+232−268)/2 of its ones lie outside B. Thus D′=0, so D is quadratic or lower. Apply the first row of the ten-bit scan to A+1+D on the zero level of 1+T. The cost is at least 112·496+224·90=75712, exceeding b(528).

## L nonconstant

Put n′=wt(T+L) and p=(n+n′−512)/2. Subtract 112(512+p−n)+80p from b(n).

| n | n′ | p | Remainder |
|---:|---:|---:|---:|
|496|496|240|22784|
|496|528|256|19712|
|528|496|256|27648|
|528|528|272|24576|

If D′=0 and D is nonzero on L=0, the additional charge is at least 192·128+224·20=29056 by the two-channel proof. If D′ is nonzero subtract 8832 as above, leaving r. As before, write k=wt(A on T=L=0) and Δ for the extra even-channel cost. At least one of the following is necessary, according as D vanishes on L=0 or not.

    Δ + 224 max(66,k+20) ≤ r,
    Δ + 224(k+20) + 192 max(0,64−k) ≤ r.

Both fail for n=496 since r≤13952. For n=528 the nine-bit scan enumerates the restrictions of A on L=0 with k≤floor(r/224)−20. Permutations in the three even-subset blocks of lengths 5,5,3, including exchange of the equal blocks, preserve B and q. Thus the eleven nonzero normal types of the earlier scan suffice. Both offsets and both orientations of q are used, retaining only p=256 or 272. Among 55572 comparisons over 33 restrictions the minimum excesses are 2368 and 4480 respectively.

Therefore D′=0 and D vanishes on L=0. The word K=A+L+D differs from B by a quadratic or lower word. Each one of K on T+L=0 costs 224, so the cap is 123 at n′=496 and 109 at n′=528. The ten-bit scan above supplies 66 and 2 corrections within these caps. The checker enumerates all nonconstant affine L for each. There are respectively 73656 and 4092 comparisons within the basic allowance. Adding Δ leaves 3932 and zero, respectively. The [odd test](aff528.md) excludes all 3932 using signed sums of nine-bit characters. Its applicability follows from D=L times an affine word and the active part on L=1 lying entirely on T+L=0. This proves the assertion.
