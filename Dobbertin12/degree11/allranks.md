# A single list of necessary conditions in degree eleven

Use the normalization of [linear11.md](linear11.md). Write N=2048. In frequency coordinates (a,c) let W(a,c)/4 have parity c. Multiply by the common signed character of that proof, so that C,D are 1 modulo four. With X=W(a,0)/4 and Z=W(a,1)/4 after this normalization, define

    T=X/2 mod 2,    r=(−1)^T,    F=(X−2T)/4 mod 2,    J=(Z−r)/4 mod 2.

T is quadratic, Z equals r modulo four and F+J is quadratic. Let 2k be the polar rank of T and put t=wt(T), w=wt(J), h=wt((1+T)F). Equivalently w counts the coefficients on the odd half with original Walsh magnitude 12, 20, 44 or 52. The following necessary ranges cover every surviving parity type. All weights count positions. No assertion of existence at an endpoint is intended.

| Rank | t | Lower bound on w | Upper bound on w |
|---:|---:|---:|---:|
| 10 | 992 | 584 | 948 |
| 10 | 1024 | 584 | 800 |
| 10 | 1056 | 584 | 984 |

**Rank ten.** The [rank-ten proof](ten.md) excludes all three possibilities below 532 from the [ten-bit gap](quartic10.md) and the [sum and difference bounds](r10pairs.md) give the displayed upper limits. The [subsequent exclusions](progress.md) give w≥544 for balanced T, exclude w=540 in every case, and force J to ignore the radical at 536. The [two biased cases at 532](boundary.md) are now excluded as well. The [biased proof at 536](biased536.md) completes the bound w≥544. If J ignores the radical bit, the [fixed-radical proof](fixed544.md) forces w to be a multiple of eight in 552–648, 552–576 or 552–680 respectively. The [balanced exclusion](close544.md) raises the middle lower bound to 548. At 544 the [unique varying model](vary544.md) requires biased T and [u=448](models.md). The [exclusion at 544](endpoint.md) raises both biased lower bounds to 548. At equality the [only quartic model](model548.md) has radical difference of rank six. The [exclusion at 548](quartic.md) and [exclusions at 552 and 556](weight552.md) raise the lower bound to 560 throughout. At 560 the [varying-radical classification](vary560.md) leaves two models. The [first exclusions at 560](progress560.md) force J to vary along the radical at 560 for every t and at every weight for t=1024. At t=1024 and w=560 they leave only polar rank eight for the variation. The [rank-eight exclusion](j8balanced.md) now gives w≥564 for t=1024. The [two biased exclusions](progress592.md) extend w≥564 to t=992 and 1056. The [gap at 564](gap564.md) and the [two exclusions at 568](progress608.md) give w≥572 throughout. The [classification and exclusions at 572](progress624.md) raise this to w≥576 for every t. The [seventeen exclusions at 576](progress640.md) give w≥580 throughout. The [biased comparison at 580](b580.md) completes w≥584. The [fixed-radical proof](fixedrad_end.md) excludes that entire branch. At 584 only [classes II and III](status584v.md) remain.

**The proposed exclusions cover ranks two, four, six and eight.** See the [rank-eight proof guide](guide8.md), the [exclusion of weight 1024](fullvariation.md) and the [last weight-1088 cases](rank8complete.md). See the [earlier completion argument](guide.md) and the [rank-six proof guide](guide6.md). The following paragraphs recall the earlier reductions used there.

For rank 2 use the [old exclusions](ranktwo11.md), [quadratic exclusion](uncoupled.md), [minimum cubic exclusion](minimum11.md), [four-cell reduction](quadraticcells.md) and [upper endpoint proof](upper11.md). The remaining weight w is divisible by eight and every cell restriction of F and J has degree three. The [classification and moment argument](cubic9.md) leaves nineteen classes for the [final rank-two comparisons](guide.md#rank-two). The [no-factor proof](nofactor.md) and the two parts of the weight-448 exclusion ([trivial intersection](split6.md) and [nontrivial intersection](overlap448.md)) give w≥512.

Rank four cannot have [weight 768](weight768.md) or weight 1024. For the latter, [the earlier reduction](six.md) leaves two nonzero cubic types excluded in [h1.md](h1.md) and [h2.md](h2.md). The zero type is excluded by [the matrix bound](notes2.md), [the constant case](const.md) and [the one-dimensional case](vary.md). For [weight 1280](elliptic4.md) the four types from the earlier reduction are excluded in the [final rank-four comparisons](guide.md#rank-four). The [weight-896 analysis](finish6.md) and the [new arguments for weights 1024 and 1152](guide6.md) cover all rank-six cases. No other parity weights occur by the quadratic weight formula.

## Proof of the general bounds

Let 2k≥4. In paired coordinates of T, both F and J have degree four with leading part the sum of products of two distinct pairs. This follows by integer character expansion, since X and Z contribute no terms of degree four or higher modulo eight and the sign r contributes four times this sum modulo eight. Thus w is a multiple of four by expanding the sign of J (every product of a positive number m of monomials covers at most 4m coordinates). Fix the 11−2k remaining coordinates. On each section the lower bounds for w are 1, 8, 46 and 232 as k runs from 2 to 5. These use [the quartic lemma](../lift/reduction.md), [the six-variable moment bound](../spectral/degree9.md) and [the eight-variable refinement](../spectral/rank2.md).

The product (1+T)F has degree at most six. Its degree-six part is the sum of products of three distinct pairs because each such product occurs three times. For k=3,4,5 each 2k-dimensional section has weight at least 1,10,66 respectively. For k=3 this is the full coefficient. For k=4,5 the Gram matrix argument of [zero.md](../spectral/zero.md) uses only this leading part. Hence h≥0,32,80,132 respectively for k=2,3,4,5.

Write ρ=E[rZ] and d₁=E[256−(Z−r)²], where E is the uniform average. Parseval gives

    E[256+68T−X²]+d₁=68t/N+2ρ−1.

Every one counted by w or h costs at least 112 in its respective sum before averaging, and X(0)=0 costs 256 separately. The normalized Fourier coefficients of Z are 0 or ±1/2, so 2ρ≤2^k by the quadratic spectrum. We obtain

    112(w+h)+256 ≤ 68t + N(2^k−1).

In rank ten the normalized spectrum of r has magnitude 1/32 on its support. If m is the number of nonzero normalized coefficients of Z, we also have

    64ρ ≤ m = 4 E[Z²] = 1020+8ρ−4d₁ ≤ 1020+8ρ−448w/N.

Consequently 2ρ≤(1020−448w/N)/28. This strengthens the preceding inequality to

    128w+112h+256 ≤ 68t + N(1020/28−1).

Substitute the bounds on h and round down to multiples of four. This gives the earlier upper limits 976, 992, 1008 and in particular w<1024. The stronger bounds in the table use the additional arguments linked above.
