# Pott et al., Question 5

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**The sharp maximum on ten inputs is 384.** Every binary map from ten bits to ten bits with exactly 992 bent components satisfies this upper bound on component nonlinearity. The result holds without any plateauedness assumption.

[Three-page proof (PDF)](ten.pdf) · [Readable proof](nonlinearity/ten.md) · [LaTeX source](ten.tex) · [Example check](nonlinearity/ten_check.py)

## The question

For a binary map $F$ on $2m$ inputs with $2m$ outputs, count components $c\cdot F$ by their nonzero output masks $c$. A component is bent when all its Walsh coefficients have magnitude $2^m$. The component nonlinearity of $F$ is the minimum Boolean nonlinearity over these masks. Equivalently,

$$
\operatorname{NL}(F)=2^{2m-1}-\frac12\max_{c\ne0,\,u}|W_{c\cdot F}(u)|.
$$

[Pott, Pasalic, Muratović-Ribić and Bajrić, Question 5](https://doi.org/10.1109/TIT.2017.2749421) ask for the largest possible nonlinearity when the number of bent components is maximal, namely $2^{2m}-2^m$. [Anbar, Kalaycı, Meidl and Mérai, Theorem 1](https://arxiv.org/abs/2010.03801) give the sharp bound $2^{2m-1}-2^{\lfloor3m/2\rfloor}$ for plateaued vectorial functions. Here plateaued means that within each nonzero component all nonzero Walsh coefficients have the same magnitude.

The proof for $m=5$ shows that the same bound applies to every map with the stated component count. A fourth-moment inequality gives a component with a large fourth moment. If all nonzero masks had Walsh peaks below 256, divisibility would force this component to have Walsh support equal to an affine five-flat. On the five-dimensional quotient its only possible Walsh values would be $\pm2$ and $\pm6$, which contradicts Parseval after a single change of the sign sequence.

## Eight inputs

The unrestricted eight-input question and the general problem remain open in these notes. For a map with 240 bent components, choose the output basis so $F=(B,H)$, with four bits in each block, and $b\cdot B+h\cdot H$ bent whenever $b\ne0$. This uses the subspace theorem of Pott et al., restated in [Anbar et al., Fact 1](https://arxiv.org/abs/2010.03801). The block $H$ is the bent complement.

The upper bound **64** holds under any one of the following hypotheses.

| Hypothesis | Argument |
|---|---|
| $B(x,y)=x\pi(y)+g(y)$ over $\mathbb F_{16}$ for a permutation $\pi$ and arbitrary $g$ | [Maiorana–McFarland projection](nonlinearity/mm.md) |
| The derivative fibers of $B$ are cosets of the corresponding member of a spread of four-dimensional subspaces | [Spread argument](nonlinearity/spread.md) |
| $H$ has constant derivatives in two independent directions, equivalently it factors through at most six linear input coordinates up to an affine summand | [Reduction](nonlinearity/six.md) · [Cubic case](nonlinearity/cubic.md) · [Remaining cases](nonlinearity/outside.md) |

There is a [shorter proof for at most five coordinates](nonlinearity/proof.md). Independently, [five possible spectral profiles](nonlinearity/peaks.md) constrain a component of large fourth moment in any counterexample. The accompanying examples for those profiles are scalar. The quotient proofs normalize fourth moments by a factor of 16 relative to the profile table.

## Equality examples and verification

The map $(x,y)\mapsto(xy,y^3)$ over $\mathbb F_{2^m}$ attains the bounds above for both $m=5$ and $m=4$. In the latter case it satisfies all three eight-input hypotheses. The scripts evaluate the full Walsh spectrum at every nonzero output mask for these two maps.

| Inputs | Masks checked | Walsh peaks and mask counts | Nonlinearity |
|---|---:|---|---:|
| [Ten](nonlinearity/ten-checks.txt) | 1,023 | 992 at 32, 31 at 256 | 384 |
| [Eight](nonlinearity/eight-checks.txt) | 255 | 240 at 16, 10 at 64, 5 at 128 | 64 |

Run the checks from this directory with Bash and Python 3.10 or later, keeping assertions enabled. They use only the Python standard library. The command also verifies [the five scalar profiles](nonlinearity/peaks-checks.txt). The upper-bound proofs are mathematical and independent of these computations.

```bash
bash check.sh
```

The PDF can be rebuilt by running `pdflatex ten.tex` twice.

These AI-assisted research drafts have not been independently peer reviewed. No claim of publication priority is made.
