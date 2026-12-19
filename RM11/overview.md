# The covering radius of RM(1,11)

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

## What remains open

The covering radius is the largest distance of an eleven-variable Boolean function from the set of affine functions. For a Boolean function $f$ on $\mathbb F_2^{11}$ write $F=(-1)^f$ and $W=\widehat F$, using the unnormalized Walsh transform. The distance is $1024-\max_a |W(a)|/2$, by counting the agreements with each affine function. The results below leave
$$
                        996\ \le\ \rho(RM(1,11))\ \le\ 1000 .
$$
We give necessary conditions at the upper endpoint and exact exclusions near a specific example at the lower endpoint. No function of nonlinearity above 996 is exhibited. No proof excludes every such function.

## Main results

* **A hyperplane bound.** At nonlinearity 1000, the spectrum consists of multiples of 16. On every ten-dimensional frequency flat containing only magnitudes 16 and 48, at least 32 coefficients have magnitude 16. The previous bound was 28. The excluded case would require at least twelve exceptional points where only nine are available. Every nine-dimensional flat with only these two magnitudes has at least eight coefficients of magnitude 16.
* **Equality and the exceptional flat.** At 32 small coefficients, a quadratic associated with the restricted sign has polar rank four in the case divisible by 16. In the other residue class a different quadratic has rank ten, with an exceptional set of size 14 or 16. If the even quotients $W/16$ form an eight-flat, there are at most 80 zeros, improving the previous bound of 88.
* **Affine symmetries.** Any word beating 996 has no prime divisor greater than 11 in the order of its affine stabilizer modulo $RM(1,11)$. The proof includes an exact check of 49,152 quartic phases for prime order 23.
* **Odd values and local changes.** A function of nonlinearity 999 has only one possible point whose flip improves it. For the specific Kavut–Yücel product of nonlinearity 996, the following distances are certified lower bounds. They apply also to its affine equivalents.

| Target nonlinearity | 997 | 998 | 999 | 1000 |
|:---|---:|---:|---:|---:|
| Changes required, at least | 19 | 22 | 41 | 52 |

## Scope and sources

The opening reductions recall earlier work from [Recurrences and radius](https://github.com/FreemanSlaughter/Bent_Func/tree/main/Recurrences-and-radius) and [Balanced nonlinearity](https://github.com/FreemanSlaughter/Bent_Func/tree/main/Balanced-nonlinearity). External results are cited where used. The accompanying files reproduce the finite checks. The analytic proofs are research drafts and have not been peer reviewed or formally verified. No claim of priority is made.
