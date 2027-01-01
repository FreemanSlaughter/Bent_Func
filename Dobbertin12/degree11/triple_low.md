# A single triple, one mixed direction and low F ranks

Assume [the hypotheses of the higher-rank comparison](triple_high_mixed.md). In particular J has matrix zero and bit δ on one index half, and rank one on the opposite half. Its weight is at least 448, leaving 2672 for F. Here we treat F matrices both of rank at most one. Their linear corrections l,y are affine on each half. Indeed this holds for J since the corrections of degree at most two vanish on an entire half, and the differences are affine.

Each half has eight cells. One has two inactive indices, the other four. Four form an affine basis of the half by the absence of an inactive plane. Use an affine parametrization by three bits and take the inactive indices to be 0,1 or 0,1,2,4, respectively. The following are lower bounds in unshifted units after allowing arbitrary constants.

| Mixed rank | Two inactive | Four inactive |
|---:|---:|---:|
| 0 | 1504 | 1824 |
| 1 | 1232 | 1632 |

Even 1232+1632 exceeds 2672. We detail the [finite check](check_triple_low.py). Use the function c and secondary bound θ of [mixed.md](mixed.md). Charge 96 times the number of active cells outside the largest group with equal y, since at most one y can give a zero quartic when the matrix is fixed. The remaining charges below use only the deficit and the shared spectral budget.

At rank zero use l on the three v coordinates. Inactive weights are at least 64 when y is nonzero, otherwise 48 or 16 according as l is nonzero or zero. For n active cells sharing both linear corrections, the sign peak is 3/4 at the common frequency (l,y). Charge the largest of 176n, 432n−16c(n) and, for frequency zero only, 400n, by [the peak and zero-frequency estimates](elliptic_pair.md).

At rank one write M=αβ, normalize β to mask 1, and retain l modulo α. Inactive weight is at least 48 if y=0, 32 if y=β and l is zero in the quotient, and 64 otherwise. Group active cells by y. For a group of size n start with 32n. For the extra charge use the maximum of the following applicable expressions.

* Use θ(n) plus the sum of 256k−16c(k) over equal l subgroups of sizes k. Indeed on α=1 the two Fourier frequencies of the masked sign are the same throughout such a subgroup, each of magnitude 1/2. The correlation bound on their sum is c(k)/2, which charges 32(9k−c(k)/2) including the initial 32k. The θ term is on the other half of v.
* If y=β, add 224 for every l zero in the quotient, using the zero-frequency estimate there and just the initial charge on the others. If y=0, add 80n by that estimate at magnitude 1/4.

The zero-frequency selections on both index halves use one aggregate estimate on disjoint cells. The code enumerates affine labels by successively adjoining their constant and three linear coefficients, taking a new independent vector to the next unit vector and allowing all dependent choices. For y reserve the first vector for β. For l retain two bits at rank one and three otherwise. These separate basis choices suffice since the test only uses equality, zero and the indicated β. The preliminary cutoff of 1900 uses only lower bounds and exceeds every reported minimum.
