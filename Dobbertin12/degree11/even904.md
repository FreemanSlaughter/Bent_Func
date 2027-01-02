# The remaining parameters at 904

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

The [uniform table](progress920.md) and the [odd spectrum exclusion](odd904.md) require an even spectrum at rank two or four. The defect is **D=404** and the only branches left by these tests are

| Rank Ξ | p | c | b | possible number of zeros of Y₀ |
|---:|---:|---|---:|---|
|2|512|104, 108|4|1, 2, 3|
|2|512|104, 108|8|1|
|4|768|104|6|1, 2|
|4|768|104|8|1|

In all four rows the common cubic part A has no radical. At rank four there are no occurrences of Y₁=r. These are necessary conditions only.

Indeed write J for the positions of magnitude two in Y₀ and Z for its zeros. We have

    D=395.5+3b/4+|J|/2+|Z|,        |Z|≥1.

Therefore D=400 or 404. Since c≥104 by the [rank-two](plane920.md) and [higher-rank](digit920.md) bounds, the ordinary comparison rules out p≥1024. The parity weight possibilities are as in [the second digit calculation](nineup.md). The small comparison below eliminates D=400. At D=404, p=768 requires 3c+4z₁≤314, while p=512 gives c≤108 by the [sign-product comparisons](minority920.md) and the [congruence](differences712.md). No linear structure of q is possible by D+3c/4>480−p/16. Now apply the [no-radical lemma](edge920.md#no-radical-at-small-correction-weight).

## The exceptional positions

As in the [rank-eight argument](odd904.md#rank-eight-by-the-values-on-two-eight-flats), the indicator transform H=hat T/8 has H(0)=113 and ΣH²=28928. Use S for the b inactive positions. The square identity gives

    H ≡ 3 hat(1_S)/2 + hat(1_J) + 2 hat(1_Z)    mod 8.

At zero this follows from the counts. Elsewhere it is the [squared transform identity](upper952.md) with losses 12,8,16 on S,J,Z. Only the binary sum p' of the zero positions matters, since

    2 hat(1_Z)(a) ≡ 2(|Z|−1)+2(−1)^(a·p')    mod 8.

Use the span of S,J,p' of dimension d after taking a point of S to zero. With h the residue in {1,3,5,7} and Q the d-bit transform of 4−h, the required energy is at least

    13440 + 2^(11−d) Σ h(8−h) − 2^(9−d) max Σ Q(x)T(x).

Both sums here are on d bits. In the maximum require T=1 on J and T=0 on S, allowing all other positions to be arbitrary. At b=4, S is a translate of the plane im Ξ. The [contraction identity](edge920.md) forces the second difference of T on the plane to be constant and hence zero as it vanishes on S. On every parallel plane require even parity in the maximum. This simply deducts the least absolute Q on a free point of any plane with odd maximizing parity.

The [checker](check_even904.py) generates S as in [the 912 comparison](check_edge920.py), retaining every affine basis possibility and the required Gram ranks. Each next point of J and then p' can be in the present span or a new basis vector. At |Z|=1 the vector p' must avoid S and J. The following lists give no possible placement.

* D=400 forces b=4, |J|=|Z|=1.
* D=404 excludes b=10, and excludes |Z|≥4 for b=4, |Z|≥3 for b=6 and |Z|≥2 for b=8.

Only even b are possible by degree, and b=6 has rank four by [the affine Gram argument](upper952.md). The remaining table follows. As an extra test, when b=4 and |Z|=3, 180 of 57224 ordered placements pass the bound. These counts include repetitions up to equivalence and allow p' without requiring actual zero positions. They do not count functions.

Run **python3 check_even904.py** for the [transcript](even904_checks.txt).
