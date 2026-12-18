# Affine agreement in small dimensions

[Read the note](nagy-problem-1.pdf) · [LaTeX source](nagy-problem-1.tex) · [Python checks](verify.py) · [Lean certificate](Certificate.lean)

[Nagy’s Problem 1](https://doi.org/10.1007/s12095-025-00808-4) asks whether every binary map with $n$ input bits and $m$ output bits satisfies

$$
d_H(F,\mathcal A)\le (1-2^{-m})(2^n-2^{n/2}).
$$

Distance counts inputs on which the entire output differs from the best affine approximation. Nagy’s Theorem 18 already gives counterexamples. The question for vectorial bent maps is highlighted in his conclusion.

| Scope | Result in this note | Pages |
|---|---|---|
| Arbitrary output dimension | The least input dimension for failure is six. The family $x\mapsto (x^3,x^5)$ over $\mathbb F_{2^n}$ works for every $n\ge6$ with $2n$ output bits. | 1–2 |
| Two outputs | The inequality holds for every map. Equality characterizes vectorial bent maps. | 3–5 |
| Three outputs | Every vectorial bent map attains equality. | 6 |

The six-input example has twelve output bits. The minimum input dimension under a restriction such as $m=n$ is a separate question. This note leaves the general three-output inequality unresolved.

## Follow-up on vectorial bent functions

The [second paper](../bent-case/bent-counterexample.pdf) answers the general bent question left open in this note. **Counterexamples exist for every $m\ge10$.** Its 20-input, 10-output example is quadratic and exceeds the proposed distance by at least 14. Together, the two papers leave $4\le m\le9$ unresolved for bent functions. See the [proof outline and verification files](../bent-case/).

## Reproduce the checks

Run these commands from this directory with Python 3.10+ and Lean 4.19.0. Both use only their standard libraries.

```sh
python3 verify.py
lean Certificate.lean
```

Compare the Python output with [checks.txt](checks.txt). Python checks the six-input example, the zero-sum subset counts for three outputs and the polynomial lemma by exact rational arithmetic. Lean checks all 3,375 integer inequalities for the polynomial certificate. It reports that `TwoOutput.nonnegative` uses no axioms. The mathematical argument connecting those inequalities to the distance bound is given in the PDF. The full theorems have not been formalized in Lean.

To rebuild the PDF with a standard TeX Live installation, run `pdflatex -halt-on-error nagy-problem-1.tex` twice.

## Related work

The note treats the conjecture of [Liu, Mesnager and Chen](https://doi.org/10.1007/s12095-015-0176-z) as formulated in Nagy’s Equation (3). The power sums in the construction are the familiar parity checks from binary BCH codes. For explicit constructions with asymptotically small agreement when the output dimension grows linearly with the input dimension, see [Kopparty, Kothary and Rai, Theorem 4.12](https://arxiv.org/abs/2610.06362).

This is an AI-assisted research note. Publication priority has not been established.
