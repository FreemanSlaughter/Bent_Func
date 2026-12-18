# Distance to affine maps is not CCZ-invariant

[Proof (PDF)](affine-distance.pdf) · [LaTeX](affine-distance.tex) · [Four-bit Lean proof](FourBits.lean) · [Six-bit Lean proof](SixBits.lean) · [Exhaustive verifier](verify.py)

**Answer to [Gábor P. Nagy’s Problem 2](https://doi.org/10.1007/s12095-025-00808-4).** No. An invertible linear permutation of graph coordinates can change the minimum Hamming distance to an affine map. The distance counts inputs at which the output vectors differ. It is distinct from the usual CCZ-invariant nonlinearity defined using Boolean components.

| Inputs | Outputs | Distance of $F$ | Distance of $G$ | Affine maps checked per function |
|---:|---:|---:|---:|---:|
| 4 | 4 | 8 | 9 | 1,048,576 |
| 6 | 2 | 32 | 34 | 16,384 |

## Minimal input dimension

Set $x=(x_1,x_2,x_3)$, $h=x_1x_2$, and $s=t+h$. Take

$$
F_4(x,t)=(t+h,(t+h)x),\qquad G_4(x,s)=(s+h,sx).
$$

Swapping the last input with the first output takes one graph onto the other. An affine approximation with more than half the inputs correct survives a CCZ transformation because its transported flat must project onto the whole input space. For $n\le 3$, affine interpolation gives at least $n+1\ge 2^{n-1}$ agreements. A strict gap would therefore transport the larger optimum to the other function, a contradiction. Four inputs are minimal over all output dimensions.

## Two outputs

For $x\in\mathbb F_2^4$, let $h=x_1x_2+x_3x_4$. Then

$$
F_6(x,z,t)=(t+h,z(t+h)),\qquad G_6(x,z,s)=(s+h,zs).
$$

The same swap works. In both examples, the zero map is optimal for $F$, and $(s,0)$ is optimal for $G$. Section 4 gives an independent Walsh bound and counts the nearest affine maps for the six-bit pair.

## Sharp bound

For fixed $m\ge 1$, write $d(f)$ for the distance to affine maps and let $f,g$ be CCZ-equivalent with $n$ input bits and $m$ output bits. Section 2 proves

$$
\frac{|d(f)-d(g)|}{2^n} \le \frac14-2^{-m-1}.
$$

For $m>1$ this is a strict inequality for finite $n$. Section 3 constructs a family approaching the bound for every fixed $m$, so the constant cannot be reduced. For $m=1$ the gap is always zero.

## Verification and scope

Run these commands in this directory. The two Lean files use only the standard library of Lean 4.19.0. The Python verifier requires Python 3.10 or later and has no external dependencies.

~~~sh
lean FourBits.lean
lean SixBits.lean
python3 verify.py
~~~

The Lean theorems `Nagy.FourBits.counterexample` and `Nagy.SixBits.counterexample` prove additivity and involutivity of the swap, graph equivalence and the two exact minima in each example. Affine competitors are parameterized by all binary coefficients, including constants. Both proofs report only `propext` and `Quot.sound`. The minimality argument across input dimensions and the general bound are proved in the paper and are outside the scope of these Lean files.

The Python script independently compares the transformed graph sets and enumerates all $2^{m(n+1)}$ affine maps. [Expected output](checks.txt) includes both distance distributions and the Walsh maxima. To rebuild the paper, run `pdflatex -halt-on-error affine-distance.tex` twice.

This is an AI-assisted research note. No claim of publication priority is made.
