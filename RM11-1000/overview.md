# Optimal words of RM(1,11)

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

## Supplement to the covering radius proof

The three-page main paper proves $\rho(\mathrm{RM}(1,11))=1000$ independently of this supplement. Here we record how the example was found, classify the optimal words with the particular symmetry used in the search, and study sections of possible optimal spectra.

**Construction and count.** A group of order 63 has 44 orbits on eleven-bit inputs. Exactly 24 invariant functions attain 1000, including complements. They represent two extended-affine classes. Their full orbits together contain more than $5.11\cdot10^{40}$ distinct optimal words. This gives a lower bound on the number of such words.

**Sections.** Let $W$ denote the unnormalized Walsh transform of the input sign. Write $P=W/16$ and mark the sites where $|P|=1$. We use B1 for the case where $P$ is odd everywhere, B2 when its even positions form an affine eight-flat. In B2 write $K$ for the total number of marks. Write $m$ for the number of marks on an affine ten-flat with all $P$ odd. In the example every quotient is odd and the minimum $m$ is 48.

Under the order-seven scalar symmetry alone, B2 is impossible and the minimum in B1 is sharply bounded below by 48. Without that assumption, the cases $m=36$ and $K=63$ remain open in this work. The last four sections give restrictions on them. They use the [spectral reductions](https://github.com/FreemanSlaughter/Bent_Func/tree/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11), [slice and projection results](https://github.com/FreemanSlaughter/Bent_Func/tree/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next) and [36-point bound](https://github.com/FreemanSlaughter/Bent_Func/tree/d713af1a5fa340a3f176a5c37f8e11a4c71b4656/RM11-third) of the preceding drafts. Notation is local to each section.

This AI-assisted research draft has not been peer reviewed or formally verified. No priority claim is made. Run **sh run.sh** in the archive to reproduce the integer and rational checks.
