# Vectorial bent counterexamples to the Liu–Mesnager–Chen conjecture

[Paper](bent-counterexample.pdf) · [Source](bent-counterexample.tex) · [Lean certificate](Certificate.lean) · [Python verifier](verify.py) · [Expected output](checks.txt)

**The proposed equality fails for vectorial bent functions, even quadratic ones.** For every output dimension $m\ge10$, the paper proves that some bent function violates [Nagy’s Equation (5)](https://doi.org/10.1007/s12095-025-00808-4). Nagy had already refuted the unrestricted conjecture in Theorem 18 and highlighted the evidence for the bent case in his conclusion.

## What fails

Distance counts inputs where the entire output vector differs from the best affine approximation. For a bent function, the conjecture predicts the exact value $(1-2^{-m})(2^n-2^{n/2})$. Attaining it requires **one affine map to achieve the best agreement for every nonzero Boolean component simultaneously**.

The 20-input example shows why this condition matters.

| Quantity | Prediction | Proved for the example |
|---|---:|---:|
| Components missing their individual optima | 0 | At least 7 out of 1,023 |
| Inputs matching the best affine map | 2,047 | At most 2,033 |
| Distance to affine maps | 1,046,529 | At least 1,046,543 |

Each missed component costs two matching inputs in this dimension, by Equation (1) of the paper. The distance gap is **at least 14**. The exact minimum distance remains undetermined.

## Constructions

| Output bits | Input bits | Construction | Proof |
|---|---|---|---|
| 10 | 20 | Relative trace of a Gold monomial | Pages 1–4 |
| Every $m\ge11$ | $4m-2$ | Counting argument with two independent random functions | Pages 5–6 |
| Every $m\ge12$ | $4m-2$ | Explicit quadratic family | Pages 5 and 7–8 |

For the first row put $q=1024$ and take any non-fifth power $\lambda$ in $\mathbb F_{q^2}^*$. The example is

$$
F(x)=\operatorname{Tr}_{\mathbb F_{q^2}/\mathbb F_q}(\lambda x^5)
$$

For a concrete choice use the residue of $X$ in $\mathbb F_2[X]/(X^{20}+X^3+1)$ for $\lambda$. The [verifier](verify.py) checks that it generates the multiplicative group.

## Why the proof works

The Gold trace family’s bentness was previously known (references 3–5 in the paper). The key step here is to encode failure of simultaneous agreement by a polynomial on the 1,023 nonzero output masks. If every component achieved its optimum, that polynomial would vanish. Comparing three groups of exponents forces two coefficients to vanish and leaves a constant term of 1, a contradiction. Six missing exponents then give the quantitative gap by the polynomial root bound.

The [earlier note](../problem1/) proves the bent equality for up to three output bits. These arguments leave the cases $4\le m\le9$ unresolved. No claim of publication priority is made.

## Reproduction

Run in this directory with Python 3.10 or later, Lean 4.19.0, and a TeX Live installation. Python and Lean need only their standard libraries.

```sh
python3 verify.py
lean Certificate.lean
pdflatex -halt-on-error bent-counterexample.tex
pdflatex -halt-on-error bent-counterexample.tex
```

Lean verifies the 500-triple exponent table and six missing exponents for the 20-input example. Both statements report no axioms. Python checks the arithmetic independently, tests the field model, computes the full output histogram for the specified primitive element, and tests the polar inverse and phase identities on a basis for every nonzero mask. It also checks the finite range needed for the second explicit construction.

The general proofs and the reduction to the finite checks are mathematical arguments in the PDF. Only the indicated arithmetic statements are formalized in Lean. This AI-assisted research note has not been peer reviewed.
