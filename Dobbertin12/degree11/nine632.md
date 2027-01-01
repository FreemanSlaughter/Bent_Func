# A second hyperplane cut in degree nine

In the [degree-nine cubic problem](nine544.md), let w=wt T. For **592≤w≤632** the smallest hyperplane intersection is less than 256. In particular **600, 616 and 632 are impossible**. At 592 we also obtain a two-word covering list.

## Two variance comparisons

Let a cubic on N points have weight s and smallest affine hyperplane intersection m. Its largest absolute nonconstant Walsh coefficient is p=2s−4m. The same upper bound holds at nonzero frequencies of every hyperplane section, since a restricted coefficient is a signed average of two full ones. Write M=(N−2s)²/N, A=N/8 and B=N/4. The [fourth-moment argument](nine544.md) gives

    (M−A)(B−M)+(N−A)(N−B)/N ≤ p²(1−M/N).

Indeed the sign sum of a quadratic derivative cannot lie strictly between A and B. This works for both dimensions used here.

Suppose m≥256 for the eleven-bit T. Its ten-variable sections have weights divisible by eight. This follows directly by expanding an XOR of monomials over the integers, since a product of j monomials contributes a multiple of 2^(j−1+max(10−3j,0)). The first variance comparison with N=2048 gives the following upper bounds.

| w |592|600|608|616|624|632|
|---|---:|---:|---:|---:|---:|---:|
| maximum m |256|264|264|272|280|288|

Let U be a section of weight m and r its smallest hyperplane intersection. We have 2m−4r≤2w−4m, so r≥68, and r≥116 if m=288. If r≥128, use N=1024, s=m and p≤2m−512. Substitution in the variance inequality fails for each m=256,264,272,280,288. The [integer checker](check_nine632.py) verifies both comparisons.

Thus 64<r<128. By [Kasami–Tokura](cubicfactor.md) the nine-variable light section either has a linear factor or is a sum of two disjoint triples. In the former case r≥96. The zero eight-flat and its three parallel translates force m≥3r as each translate together with the zero flat is a hyperplane. This requires m=288, contrary to r≥116 there.

In the latter case r=112 and a nonconstant coefficient of the nine-variable section has magnitude 96. Therefore 2m−448≥96, leaving m=272,280. The parallel nine-variable section has sign sum 512−2(m−112), equal to 192 or 176. Its cubic part uses six coordinates, the same as the first section. On the remaining three coordinates split off k nonsingular quadratic pairs, shift them to remove mixed terms and let ℓ remaining directions couple to independent forms on the six coordinates. Summation gives a bound of 512/2^(k+ℓ), so k+ℓ≤1. A coupling forces the same magnitude at a nonzero frequency by restriction to its affine hyperplane, exceeding 2m−448≤112. One pair gives magnitude at most 4·36=144 since the six-variable cubic has both weights at least 14 by the low-weight theorem. Without either, the three coordinates are absent by the nonzero sign sum, so m is divisible by sixteen by evenness on seven bits. Only 272 remains.

At 272 the sign of the first section reaches magnitude 96 on all fourteen frequencies nonzero on just one triple. Since the sum and difference with the second coefficient are both bounded by 96, the second coefficient is zero there. Its six-variable sign sum is 192/8=24. Fourier inversion on the first triple forces all eight row sums to be three, impossible in rows of length eight. This proves m<256.

## Divisibility and the two words at 592

All hyperplanes meet both levels by [the earlier exclusion](factor512.md). As in [the first cut](nine544.md), a light ten-variable section with a linear factor yields three quadratic or lower nine-variable sections of total weight w. Each section weight is divisible by sixteen. Otherwise m=224 and the light section is δ(x)+δ(y), where δ is the zero indicator on a triple. The parallel section has sign sum 1472−2w≥208. As above, splitting the four remaining bits gives k+ℓ≤1. If k=1 this sum is eight times a six-variable cubic sign sum, hence divisible by 32. If ℓ=1 it is sixteen times a sign sum on a five-dimensional affine hyperplane, again divisible by 32. With neither it is sixteen times a sign sum on six variables. Thus 16 divides w in all cases.

At w=592 the three nonzero-label weights in the factor case must be (128,224,240), by their quadratic weight formula and the rank triangle inequalities. The polars of ranks two and six have disjoint images since their sum has rank eight. The [independent translations](types512.md) give the first word below. In the disjoint-triples case the second sign sum is 288. A coupling would force a second coefficient of magnitude 288 at a nonzero six-bit frequency, but the first sign has no zero coefficient on those frequencies and both sums and differences are bounded by 288. With no pair or coupling the total weight would be divisible by 32. One quadratic pair therefore remains, and the six-variable sign sum has magnitude 36. Normalize the pair to a single product by translation and absorb its constant into the six-variable word, whose weight is then 14. Its two triples have the same underlying subspaces as the first section. Indeed the directions contracting the cubic top to rank at most two are the union of the two complementary three-spaces annihilating the respective triples. This determines the unordered pair. A translation on the second label aligns the zero indicators.

The resulting covering list, with all displayed coordinates independent and any unused bits free, is

    T=z ab+u(cd+ef+gh),
    T=δ(x)+δ(y)+u ab.

The checker finds smallest hyperplane intersections 128 and 224 respectively and verifies both weights, so the two forms are inequivalent and exhaust the affine classes at 592 under the hyperplane condition. Neither implies existence of a compatible Boolean function.
