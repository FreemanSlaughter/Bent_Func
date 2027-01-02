# Degree nine through the upper bound 904

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**The even defect D is at most 404 at every auxiliary weight.** The [previous upper bound](upper712.md) was w≤920. We exclude **920 and 912**, and at **904** only even spectra at rank two or four with D=404 survive. The [remaining parameters at 904](even904.md) give four rows of necessary conditions. The 23 weights still open in these notes are **720 and 736,744,…,904**. Existence is undecided at each. This is progress toward the twelve-variable balanced nonlinearity problem, which remains open.

## Uniform bounds before the final tests

Use the [cubic reduction](../spectral/cubic.md) and [joint spectral notation](upper712.md). The weight w is that of the eleven-bit auxiliary residue T. The cubic part A is shared by T and the comparison phase q. The rank in the table is the rank 2k of the bivector Ξ dual to A^[3]. Odd and even distinguish the parity of the phase sign transform in units of sixteen. In the even case p counts odd coefficients in units of 32. The size of the odd correction is c, and b counts even corrections on zeros of T.

| Rank Ξ | Odd D at most | Odd w at most | Even D at most | Even w at most |
|---:|---:|---:|---:|---:|
|0|380|856|404|912|
|2|368|832|404|912|
|4|384|864|404|904|
|6|404|904|396|888|
|8|404|904|392|872|
|10|400|888|392|872|

Here are the derivations. No cubic orbit list enters this table.

1. At rank at least four, [paired directions](directions920.md) force every indicated derivative of C to weigh at least 48 on its quotient. Counting exceptional normals and averaging their squared coefficients gives c≥98. At c=98 only ranks four and six remain, with D≤380 and D≤396 respectively. At c=100 a [quadratic digit](digit920.md) forces an empty nine-flat. Its spectral cost gives c≥104 whenever D≥400 in the even case.
2. For odd spectra apply the [joint inequalities](upper712.md), including the improved rank-eight bound. At rank zero use c≥78 by the [rank estimate](upper76.md) and [congruence](differences712.md). At rank two the spectrum is nowhere zero so the [three-direction proof](upper960.md) applies and c≥102 by the same congruence. In higher ranks use c≥102 apart from the exceptions in step 1.
3. For even spectra of rank at least four use 3c≤1920−7D/2−p/4 and p≥1024−1024/2^k by [quadratic weight](nineup.md). Use c≥100, strengthened to 104 at D≥400. The same spectral comparison handles rank two with p≥1024 since c≥80. At p=512, [the minimum derivative test](plane920.md) and [minority sign argument](minority920.md) give D≤404. This uses the general [contraction identity](edge920.md), which also eliminates 920 directly.
4. At rank zero for even spectra, [the empty-section and seven-section arguments](zero912.md) give D≤404. At equality p=0 and c=100, with no nonzero contraction of A having rank below four.
5. Round D down to a multiple of four. Use D≥1+7w/16+3b/4 with b≥2k+2 at positive rank and b≥0 otherwise. The step in w is eight. At rank zero w is 8 modulo 16 for odd spectra and 0 modulo 16 for even spectra, by the [covering count](../spectral/odd.md).

## The last two tests and the new endpoint

At **912** only the first two rows of the even column need checking. In rank zero D is 400 or 404. Both fail the [exceptional-position test](zero912.md#the-weight-912). In rank two only D=404 with p=512 is possible, excluded by the [perpendicular energy comparison](edge920.md#exceptional-positions-for-w912). The previous [lower-weight results](progress712.md) and this table now leave 23 weights.

At **904** the odd branches of ranks six and eight fail by [fibre projection and cubic interpolation](odd904.md). In the even column rank zero fails by divisibility. [Testing the exceptional positions](even904.md) leaves only rank two with p=512 and c=104 or 108, and rank four with p=768 and c=104. Neither permits a radical in A.

## Restrictions across the lower weights

At every remaining weight, [one period](one_even720.md) of T requires its cubic part on the ten-bit quotient to vanish on a seven-dimensional subspace. With [two independent periods](even720.md) the same is true on the nine-bit quotient. The latter excludes every residue using at most nine essential coordinates at **720, 752, 784, 816, 848 and 880**, as well as giving a separate exclusion at 912. In particular the general case at 720 still requires attention to ten- and eleven-coordinate residues.

## Verification

Run **bash verify920.sh** in this directory with Python 3.10 or newer and NumPy. The script compares the six checks against their committed transcripts. They verify finite inequalities, affine lists and arithmetic. The proofs of the structural assertions are in the linked notes. The earlier [verification guide](progress712.md) covers the inputs to this stage.
