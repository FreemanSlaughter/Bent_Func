# A non-extendable bent function in eight variables

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[**Two-page proof**](nonextendable.pdf) · [LaTeX](nonextendable.tex) · [Short verifier](verify8_cubic.py) · [Independent checks and two further examples](verify_extensions.py)

## Problem 2.16 has an affirmative answer

The cubic map in the proof is bent with eight input bits and three output bits. **No Boolean fourth coordinate works, of any degree.** Eight is the smallest input dimension possible, by the classification through six inputs. Combining this example with the quadratic result below shows that degree three is best possible at eight inputs.

The proof starts with no hypothesis on the extra coordinate. A parity constraint on every fiber of every affine tilt forces the extra coordinate to be affine in the first four inputs for each fixed choice of the other four. Eleven necessary equations for the slopes then sum to $0=1$. The finite elimination step uses just 256 columns. There is no enumeration of Boolean truth tables.

**A consequence for covering radius.** The binary code $C_F$ of the affine input functions plus the component span has parameters $[256,12,120]$ and covering radius at most **119**. Indeed, the code has dimension twelve because no nonzero component is affine, and the weights of affine shifts of a nonzero component are 120 and 136. For any truth table $g$, the distance to the code is
$$
128-\tfrac12\max_{u,v}|W_{g+u\cdot F}(v)|.
$$
Parseval forces the maximum to be at least 16. Equality would make every $g+u\cdot F$ bent and extend $F$, which is impossible. This is the strict inequality predicted by [Meidl, Polujan and Pott, Theorem 5.7](https://arxiv.org/abs/2012.06866).

The independent check uses the transposed matrix and a different elimination order. It checks all Walsh coefficients directly. It also verifies two more examples with the same construction. With $F_i(x,y)=x\cdot M_i p(y)$ plus the product of the low two bits of $y$ in the first coordinate, use these data.

| Inputs, outputs | Degree | Permutation $p$ | Monomial rank before and after affinity tests | Ranks of the slope system before and after adjoining the right side |
| --- | ---: | --- | --- | --- |
| 8, 3 | 3 | Quadratic permutation in the note | 207, 207 | 57, 58 |
| 8, 3 | 4 | $y^7$ modulo $X^4+X+1$ | 207, 207 | 57, 58 |
| 10, 4 | 3 | $y^3$ modulo $X^5+X^2+1$ | 932, 932 | 151, 152 |

The column lists are M4 and M5 in [verify_extensions.py](verify_extensions.py). For the last example, the all-ones fiber has size $64+2\sum_{i=1}^{15}\epsilon_i$, and the signed sum is twice a sum of 16 signs. Thus the same parity argument applies with four outputs, taking graph monomials through degree four except the product of all outputs.

## Problem 2.17 remains open here

A quadratic example must resist extensions of **every** degree. Three results constrain the search.

1. [Every quadratic two-output bent map extends quadratically for at least six inputs](two-output.md). One quadratic output also extends whenever the dimension bound permits.
2. [Every quadratic (8,3)-bent map extends quadratically](eight-inputs.md). The exact minimum number of containing four-dimensional polar spaces is 27,584. Hence a quadratic example must have at least ten inputs and three outputs.
3. An [explicit quadratic (14,6)-bent map](quadratic14.md) admits no quadratic extension. [Parity and congruences modulo four](reduction.md) exclude every possible degree except three. The [derivative test](cubic-tests.md) gives an exact criterion for a proposed cubic. A cubic extension has neither been exhibited nor ruled out.

### Which cubics remain possible?

For the specified (14,6) map, the evidence now goes beyond the degree bound.

* **The cubic part must use at least eight independent linear coordinates**, even after an invertible change of variables. The [support proof](support.md) covers all lower terms. Its largest finite check inspects 3,548,836,819 five-dimensional subspaces. Only 11,468 pass a rank test and none completes to the required eight-dimensional subspace.
* **Every affine hyperplane restriction must still be cubic.** A [general replacement argument](factor.md) shows that for any quadratic bent map, a cubic extension with a linear factor in its top part would yield a quadratic extension.
* **The seven images under the field symmetry must be independent modulo the graph code.** The [orbit argument](orbit.md) rules out an invariant cubic part and also excludes the smaller orbit spans. It does not assume that an extension preserves symmetry.

These are necessary conditions. A general cubic of support eight through fourteen could still pass them. A [separate parity study](parity-limits.md) explains why the initial linear test alone leaves the same number of cubic parts on 1,428 quadratic examples. The stronger support and orbit bounds above are for the specific map in quadratic14.py.

## Reproduction

Use Bash, Python 3.10 or newer, and g++ with C++17 and OpenMP support. The first command below suffices to reproduce the finite calculations of the two-page proof. The second runs all checks, including the larger tests for the quadratic problem.

~~~bash
python3 verify8_cubic.py
bash reproduce.sh
~~~

Allow several minutes and about 1 GiB of free memory for the full run. For the cubic tests alone, run python3 orbit.py and python3 subspaces.py. All expected outputs are included as text. With TeX Live, run pdflatex on nonextendable.tex twice to rebuild the PDF.

## Sources and status

* A. Polujan, *Boolean and Vectorial Functions: A Design-Theoretic Point of View*, doctoral dissertation, Otto von Guericke University Magdeburg (2021), Definition 2.1, Figure 2.1, Open Problems 2.16 and 2.17, pp. 59–60.
* A. Polujan and A. Pott, [On design-theoretic aspects of Boolean and vectorial bent functions](https://arxiv.org/abs/2003.12308), *IEEE Transactions on Information Theory* 67 (2021), 1027–1037.
* W. Meidl, A. A. Polujan and A. Pott, [Linear codes and incidence structures of bent functions and their generalizations](https://arxiv.org/abs/2012.06866), *Discrete Mathematics* 346 (2023), 113157. See Remark 5.2 and Theorem 5.7 of the preprint.

This research draft has not been peer reviewed. No publication priority is claimed.
