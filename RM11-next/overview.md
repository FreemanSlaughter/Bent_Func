# RM(1,11) revisited

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

## Progress on the two endpoints

The exact covering radius remains unresolved in this work. For a binary function $f$ let $W$ be the unnormalized Walsh transform of $(-1)^f$. Nonlinearity is the distance from the nearest affine function, $1024-\|W\|_\infty/2$. We retain the interval
$$
 996\le \rho(RM(1,11))\le1000 .
$$

* **At 1000.** On a ten-dimensional frequency flat with only Walsh magnitudes 16 and 48, a quartic residue sign controls the number of small coefficients. If its transform is divisible by 16, the minimum rises from 32 to 36. In the complementary residue class at 32, the sixteen-point case is reduced from 247 configurations to 19. A separate fourteen-point case retains one type.
* **Across seven flats.** When the even values of $W/16$ form an eight-flat, at most 74 Walsh coefficients can be zero. The previous bound was 80. At equality, the seven parallel slices outside the eight-flat have five small coefficients on one slice and nine on each of the others.
* **At 996.** The searches found a 24-entry modification of the Kavut–Yücel product with the same nonlinearity and a different autocorrelation distribution. A counting argument for a two-slice construction supplies more than $6\cdot10^{22}$ extended-affine classes at 996. All the counted classes have an affine derivative that prevents higher nonlinearity within this construction.
* **Looking above 996.** Two searches tested a combined 1,304,040,000 proposed moves. Neither found a peak below 56. Proposals include repeated and rejected moves. The following lower bounds on changes are exact certificates for the two specified words.

| Starting word | To 997 | To 998 | To 999 | To 1000 |
|:---|---:|---:|---:|---:|
| First Kavut–Yücel product | 23 | 26 | 45 | 54 |
| Switched word | 21 | 24 | 41 | 52 |

## Reading the proofs

These notes build on [the preceding draft and its checks](https://github.com/FreemanSlaughter/Bent_Func/tree/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11). Auxiliary letters are local to each proof. All finite exclusions can be checked with integer arithmetic. The search logs document heuristic trials separately. This AI-assisted research draft has not been peer reviewed or formally verified. No priority claim is made.
