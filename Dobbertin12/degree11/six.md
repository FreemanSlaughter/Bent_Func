# Restriction on the six-variable cubic part in balanced rank four

Use the coordinates in index.md, so \(T=x_1x_2+x_3x_4+z\) with five index bits \(a=(x,z)\) and six further bits \(w\). The sole quartic monomial of \(J,F\) is \(x_1x_2x_3x_4\), and \(F+J\) is quadratic. Consequently all 64 cell restrictions of these two functions to \(w\) have the same homogeneous cubic part \(H\).

**Claim.** Up to a linear coordinate change in \(w\), \(H\) must be one of
\[
  0,\qquad w_1w_2w_3,\qquad w_1(w_2w_3+w_4w_5).
\]

As \(\rho=\mathbb E(rZ)\le2\), Parseval gives
\[
 \mathbb E[256+68T-X^2]+\mathbb E[256-(Z-r)^2]=33+2\rho\le37.
\]
Each point of \(J=1\) and of \(T=0,F=1\) costs at least 112 in its respective nonnegative defect, while the first defect costs 256 at the origin separately. Hence
\[
  \operatorname{wt}J+\operatorname{wt}((1+T)F)\le674.
\]
These weights sum over 32 cells of \(J\) and 16 cells of \(F\).

Here is a finite computation, reproducible by running the standard-library script check_six.py. Partition all \(2^{20}\) cubic parts into orbits under a six-cycle and one shear \(w_1\mapsto w_1+w_2\), retaining homogeneous cubic terms. The minimum weight after adding a quadratic or lower polynomial, and the number of words attaining it, are invariant on these orbits. For each representative enumerate the \(2^{15}\) homogeneous quadratic corrections and use the Walsh transform to treat all affine corrections at once. Monomials in the table are represented by sums of the bits \(2^{i-1}\) for their indices \(i\).

| Monomials | Orbit size | Minimum | Count |
|---|---:|---:|---:|
| none | 1 | 0 | 1 |
| 7 | 1395 | 8 | 8 |
| 13,19 | 54684 | 12 | 32 |
| 14,21,35 | 468720 | 16 | 448 |
| 28,35 | 357120 | 14 | 64 |
| 21,22,26,38,41 | 166656 | 18 | 3584 |

A minimum of 16 or more is impossible by the total bound on 48 cells. For a minimum of 14 the total exceeds its lower bound \(48\cdot14=672\) by at most two. Since all cell weights are even, at least 31 of the 32 cells of \(J\) attain 14.

In that case take \(H=w_1w_2w_3+w_4w_5w_6\) after relabeling. All 64 translations \(H(w+t)\) have weight 14. Their six quadratic coefficients within the two blocks of three variables record the six bits of \(t\), so these words are distinct and exhaust the minimizers. Use the same six coefficients in \(J(a,w)\) to define \(t(a)\), an affine vector since no quartic term involves \(w\). For every fixed \(w\), the polynomial \(J(a,w)+H(w+t(a))\) has degree at most four on five bits and vanishes at at least 31 points. Its weight is even, hence it vanishes everywhere. This contradicts the genuine quartic term of \(J\), proving the claim.
