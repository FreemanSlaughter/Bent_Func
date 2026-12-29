# Provenance and literature

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[One-page statement of 4.6](problem-4.6.pdf) · [Proofs](homogeneous-bent.pdf) · [Checks and coefficient data](README.md)

## What was asked

Alexandr Polujan, [*Boolean and Vectorial Functions: A Design-Theoretic Point of View*](https://doi.org/10.25673/37956), Otto von Guericke University Magdeburg, 2021, gives the problem numbers used here.

| Dissertation question | What these notes establish |
| --- | --- |
| 4.6, p. 107. Does a homogeneous Boolean bent function of degree at least four exist? | Yes. Theorem 3 gives a 22-variable quintic. Theorem 4 gives infinitely many degrees, including 5, 9 and 17. A single quintic suffices for 4.6. |
| 4.31, p. 123. Do nonquadratic homogeneous vectorial bent functions exist? | Yes. Theorem 2 gives a cubic pair on ten inputs and in every larger even dimension. The two coordinates and their sum are all bent. The dissertation reports a search on six and eight inputs. We have not repeated those exclusions. |

At fixed degree $2^s+1$ with $s\ge1$, the general construction gives the maximum $k$ outputs on $2k$ inputs for all sufficiently large $k$. This bound on the number of outputs is due to Nyberg, as stated in the dissertation, Result 1.10. The dimension thresholds proved here are sufficient. We make no claim that they are optimal.

Theorem 5 classifies degrees above two **under the affine-permutation hypothesis** in the Maiorana–McFarland construction, allowing extended-affine changes. Proposition 6 says that a homogeneous quartic in the completed class would require a cubic permutation. The notes leave quartic existence undecided.

## What the literature records

* A. A. Polujan and A. Pott, [*Cubic bent functions outside the completed Maiorana–McFarland class*](https://doi.org/10.1007/s10623-019-00712-y), Designs, Codes and Cryptography 88 (2020), 1701–1722. The [introduction, preprint p. 2](https://arxiv.org/pdf/1908.11271v5#page=2), records that existence in higher degree was unknown. Their separately numbered Problems 5.1 and 5.2 concern cubic functions.
* C. Carlet, M. Đurasević, D. Jakobovic, L. Mariot, S. Picek and A. Polujan, [*On Counts and Densities of Homogeneous Bent Functions: An Evolutionary Approach*](https://doi.org/10.1007/978-3-032-23604-3_14), LNCS 16524 (2026), 216–232. The [2025 preprint, p. 4, “Homogeneity”](https://arxiv.org/pdf/2511.12652v1#page=4), again states that only quadratic and cubic examples were known and cites Polujan and Pott.
* [Xia, Seberry, Pieprzyk and Charnes (2004)](https://doi.org/10.1016/j.dam.2004.02.006) exclude degree $m$ on $2m$ inputs for $m>3$. [Meng, Zhang, Yang and Cui (2007)](https://doi.org/10.1016/j.dam.2006.10.008) exclude degrees sufficiently close to $m$ as $m$ grows. See also dissertation Results 4.7–4.8. Here the number of variables grows with the degree, so the construction respects these bounds.

## Where the constructions come from

**Cubic functions.** Seberry, Xia and Pieprzyk, [*Construction of cubic homogeneous Boolean bent functions*](https://ajc.maths.uq.edu.au/pdf/22/ocr-ajc-v22-p233.pdf), Australasian Journal of Combinatorics 22 (2000), gave an earlier scalar construction by a change of variables. See also [Polujan–Pott, §§3.1 and 3.3](https://arxiv.org/pdf/1908.11271v5#page=9). In the perturbation family of their Proposition 3.7 the pairing is fixed. Adding two members cancels it. In Theorem 2 here, the pairing matrix varies linearly with the cubic form. Every nonzero output combination retains an invertible matrix.

**The quintic.** The proof adapts the separation of bentness and homogeneity, low-weight evaluations and Paley intersection counts in M. du Preez, B. Goodell, L. Kölsch, C. O’Kuhn, F. Slaughter, K. Tandon and D. Vaghasiya, [*Cubic Homogeneous Bent Functions with Charnes–Rötteler–Beth Symmetry*](https://arxiv.org/abs/2612.37774), Theorem III.2, Lemma IV.1 and Proposition VII.1. That paper treats cubics. Here the symmetric design has parameters $2$-$(4t-1,2t,t)$ with $t\equiv3\pmod4$. Combining the elementary symmetric quintics on the points, blocks and complementary blocks cancels the second and third contractions. The fourth contractions give the invertible complement matrix.

**Unbounded degree.** Before restricting its rows and columns, the incidence graph of Theorem 4 is the Wenger graph $W'_2(q)$ in characteristic two. The coordinates appear in S. M. Cioabă, F. Lazebnik and W. Li, [*On the spectrum of Wenger graphs*](https://doi.org/10.1016/j.jctb.2014.02.008), Journal of Combinatorial Theory, Series B 107 (2014), 132–139, [preprint p. 3, equation (1)](https://arxiv.org/pdf/1402.3341v1#page=3). Here the intersection properties keep the supports of selected linear forms disjoint. The elementary symmetric identities then realize arbitrary binary pairing matrices. Field multiplication provides $k$ independent outputs whose nonzero sums remain bent.

## Computational provenance and review status

Freeman Slaughter directed this investigation and identified the dissertation questions and the du Preez et al. paper. AI-assisted searches, derivations and checks contributed to the constructions and the drafts. The 22-input solution came from searching cyclic columns under the contraction conditions in Lemma 1 and rewriting the result in terms of blocks and complements. The 48-input map was obtained separately by solving those linear conditions for all 24 field multiplication matrices with a common cyclic choice of columns.

* The small examples and the unbounded-degree family have direct mathematical proofs. The full-output cubic claim starting at 18 inputs uses nine finite ranks before applying the block argument.
* The 48-input certificate is checked by [direct contractions](verify24.py) and by [original-coordinate evaluations](audit.cpp). A [separate rank argument](README.md#supplement-to-proposition-7) works without the coefficient file.
* The [Python Walsh calculation](spectrum.py) starts with the values of the 22-input function. The [C++ implementation](audit.cpp) starts by expanding its polynomial. Both reproduce the counts in [checks.txt](checks.txt).

Targeted searches of arXiv, zbMATH and Crossref for homogeneous bent functions, homogeneous vectorial bent functions and higher-degree examples located no earlier resolution of either exact question. The cited statements establish what their authors reported at the time. The searches do not establish publication priority. These research drafts await peer review.
