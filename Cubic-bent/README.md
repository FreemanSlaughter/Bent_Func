# An abnormal cubic bent function in 58 variables

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[**Problem 5.2 · LNCS PDF**](problem-5.2-lncs.pdf) · [One-page PDF](problem-5.2.pdf) · [Both constructions](reproduce.pdf) · [Full proofs (PDF)](polujan-pott.pdf) · [Literature and priority](LITERATURE.md) · [Run the checks](#reproduction)

**A 58-variable cubic bent function can have degree at least two on every 29-dimensional affine flat.** This answers [Polujan and Pott, Problem 5.2](https://arxiv.org/pdf/1908.11271v5#page=18) affirmatively. [Gillot, Langevin and Polujan](https://arxiv.org/pdf/2504.21779#page=21) explicitly asked whether every cubic bent function must be affine on some half-dimensional flat. No earlier cubic counterexample was located in the literature search. These are AI-assisted drafts pending peer review.

## Problem 5.2

[**Cubic Bent Functions Can Be Abnormal**](problem-5.2-lncs.pdf) · [LaTeX source](problem-5.2-lncs.tex) · [Download PDF, source and LNCS class (ZIP)](https://raw.githubusercontent.com/FreemanSlaughter/Bent_Func/main/Cubic-bent/problem-5.2-lncs.zip)

**Three is the smallest possible degree of an abnormal bent function.** Quadratic bent functions always have an affine restriction to a half-dimensional subspace. The [standalone note](problem-5.2.pdf) gives the cubic example, the dimension bounds and three references. [LaTeX source](problem-5.2.tex)

* [An explicit 58-variable cubic bent function](proof58.md) has no affine restriction to a 29-flat, including no constant restriction. Adjoining independent binary products gives examples in every even dimension at least 58.
* [The 114-variable construction](existence.md) has a separate existence proof by counting and an optional explicit pair of coefficient lists given by a recurrence.
* [example58.py](example58.py) defines the function as `f(w)` on integers between 0 and 2^58 − 1. [anf58.txt](anf58.txt) is the complete list of its 527 monomials. Each line is a product of the variables at the listed zero-based indices. Sum the lines over the binary field. Bits 0–13, 14–27, 28–41, and 42–55 are respectively a1, u1, a2, u2. Bits 56 and 57 are t1 and t2.
* [verify58.cpp](verify58.cpp) constructs the tensors from the field formulas and checks ranks and Lagrangians in reduced row echelon form. [verify52.cpp](verify52.cpp) uses projection spaces and symmetric matrices for both examples. [rref52.cpp](rref52.cpp) independently checks the optional 114-variable coefficients with seeds 1 and 2. The 58-variable proof reduces all possible flats to calculations on the 14-variable ingredients.

## Problem 5.1

[Zhang, Pašalić, Bapić and Wang](https://askcryp.to/t/18965) reported a solution and indecomposability in 2022. The 12-variable example here also **excludes every classical indirect sum of bent functions up to extended affine equivalence**. See [Section 3.6](polujan-pott.pdf#page=11) and [the test on derivative periods](indirect12.py). That exclusion is specific to the 12-variable example. The literature check did not establish priority for the full dimension range.

* [The construction](proof51.md) works for every even dimension at least 10 and rules out a direct sum even after extended affine changes.
* [verify51.py](verify51.py) contains the basis data, finite certificates, and a generator `anf(n)` returning triples of variable indices. The 10-variable starting example is the published h4 from Appendix A. The PDF includes all terms for n = 10 and 12.

## Reproduction

From this directory, use Python 3.10 or later and g++ with C++17 support. No Python packages are needed. Keep assertions enabled.

```sh
python3 check.py
python3 check.py --extended
```

The first command runs every finite check used by the proofs and checks the 12-variable coefficient mask and both 14-bit linear maps against the [handout source](reproduce.tex). It also performs full Walsh transforms of the exported Problem 5.1 examples from 10 to 18 variables. The second repeats these checks and includes dimensions 20 and 22. The checker verifies the 58-variable coefficient list against the formula on every input of weight at most three. This is exact because both expressions have degree at most three. The Walsh magnitude on 58 variables follows by the analytic factorization in Section 1.

The files checks51.txt, checks52.txt, and checks58.txt record the expected verifier output. To build the PDFs, run pdflatex twice on each of [problem-5.2.tex](problem-5.2.tex), [reproduce.tex](reproduce.tex) and [polujan-pott.tex](polujan-pott.tex).

To rebuild the two-page LNCS note, extract the ZIP and run `pdflatex Polujan-Pott-5.2-LNCS.tex` twice in the extracted folder. The ZIP includes Springer’s `llncs.cls` (v2.26).
