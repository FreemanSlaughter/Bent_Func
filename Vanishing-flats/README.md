# Vanishing flats and bent extensions

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[**Five-page research note**](vanishing-flats.pdf) · [LaTeX](vanishing-flats.tex) · [Verifier](verify_switch.py) · [Expected output](checks.txt)

## What the results establish

| Question in Polujan's dissertation | Answer and scope | Proof |
| --- | --- | --- |
| 3.65. Does Theorem 3.28 hold for every even input dimension? | **Yes.** The four-point blocks span the dual graph code. Their incidence structure determines the extended-affine class of every binary vectorial bent function. | [pp. 1–2](vanishing-flats.pdf#page=1) |
| 3.69, first part. Can a design with the larger parameters lack a subdesign with the smaller parameters? | **Yes.** Four cyclic seeds give a simple 2-(16,4,3) design with no spanning 2-(16,4,1) subdesign. The existence result has prior literature. | [p. 3](vanishing-flats.pdf#page=3) |
| 3.69, second part. Does every subdesign with the required parameters come from an extension? | **No.** For every even input dimension from six onward, the constructed subdesign cannot be the vanishing flats of any two-output map under any labeling. | [pp. 4–5](vanishing-flats.pdf#page=4) |

The proof of 3.65 replaces the six-variable computation with an argument using common-neighbor counts and a matrix norm bound. It gives the exact binary incidence rank $2^n-n-m-1$ for $m$ outputs. The two-variable case has empty block set and zero dual code.

**Why this matters for extension searches.** With six inputs, the genuine and modified subdesigns both have 2,352 blocks and seven blocks through every pair. Their binary ranks are 55 and 56. The second rank rules out every realization. More generally, [Section 3](vanishing-flats.pdf#page=3) gives a necessary and sufficient test using the rank and the weight-four words in the block span. The test works for several added coordinates at once.

The original quadratic function has a genuine extension. Rejecting one prescribed subdesign does not resolve Problems 2.16 or 2.17, which require excluding every possible extension.

## Reproduction

The proofs are independent of the computation. From this directory, run the following in Bash with Python 3.10 or later. The verifier uses only the standard library.

~~~bash
set -o pipefail
python3 verify_switch.py | diff -u checks.txt -
~~~

No differences are expected. The program checks all pairs, the 3,003 possible choices of five blocks at infinity, the Walsh spectra, the ranks, a three-block parity obstruction, and the connectivity lemma for both six-input maps.

To rebuild the note with a standard TeX Live installation, run the following twice.

~~~bash
pdflatex -halt-on-error vanishing-flats.tex
~~~

## Sources

* A. Polujan, *Boolean and Vectorial Functions: A Design-Theoretic Point of View*, doctoral dissertation, Otto von Guericke University Magdeburg (2021), Theorem 3.28 and Open Problems 3.65 and 3.69, pp. 77, 100 and 102.
* W. Meidl, A. A. Polujan and A. Pott, [Linear codes and incidence structures of bent functions and their generalizations](https://doi.org/10.1016/j.disc.2022.113157), *Discrete Mathematics* 346 (2023), 113157. See [Theorem 3.5 and Section 6, Question 4 in the preprint](https://arxiv.org/abs/2012.06866).
* H. Guo and H. Shen, *Acta Mathematica Sinica, New Series* 10, special issue (1994), 215–219. The earlier existence theorem on simple indecomposable designs is cited via [J. H. Dinitz's review, Zbl 0797.05009](https://zbmath.org/0797.05009).

This is a research draft. No publication priority is claimed.
