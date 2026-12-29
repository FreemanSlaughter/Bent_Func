# The seven images of an extending bit must be independent modulo the graph code

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

Let $F$ be the [quadratic (14,6) map](quadratic14.py), and put
$C_F=\{\ell+u\cdot F:\ell\text{ affine}\}$.
Use the same field coordinates as in the program, with $\alpha^3=\alpha+1$ in $\mathbb F_8$. Define
$$
 A(x_1,x_2,y_1,y_2,t,u)=
 (\alpha x_1,\alpha x_2,\alpha^{-1}y_1,\alpha^{-1}y_2,t,u).
$$
Then $A$ has order seven and $F(Av)=\alpha F(v)$, where both field coordinates of the output are scaled. This follows term by term in the formula, and the verifier also tests every input.

**Theorem.** If $g$ extends $F$, the seven words $g\circ A^i$, $0\le i<7$, are linearly independent modulo $C_F$. Even invariance of just the cubic part, meaning $\deg(g\circ A+g)\le2$, is impossible.

## Excluding an invariant cubic part

By [the degree reduction](reduction.md), write $g=C+R$ with $C$ homogeneous cubic and $\deg R\le2$. Denote products of selected input and output bits by $x_T$ and $F_S$ and set $J=\{1,\ldots,6\}$. The parity conditions require
$$
 \langle C,F_J\rangle=1,\qquad
 \langle C,x_i F_S\rangle=0\quad (|S|=5).
$$
In addition, whenever $|S|+|T|=5$ and $T$ is nonempty,
$$
 \operatorname{wt}(g x_T F_S)=0\pmod 4.
$$
Indeed, expand the count of inputs where these six bits including $g$ equal one. The trivial character contributes 256, input-only nontrivial characters contribute zero, and the remaining $(2^{|S|+1}-1)2^{|T|}$ characters contribute $\pm2$ each. Their number is even.

For $|S|=3$ and $|T|=2$, this congruence only tests $C$. For $|S|=4$ and $|T|=1$, it is an affine binary system on the 91 quadratic coefficients of $R$ once $C$ is fixed. Here is the calculation. Put $M=x_TF_S$. The weight of a binary sum modulo four equals the sum of the individual weights minus twice the sum of pairwise intersection sizes. Each lower monomial $r$ satisfies $\operatorname{wt}(rM)=0\bmod4$ by the weight rule in Section 2 of [the reduction](reduction.md). Two lower monomials intersect on $M$ in degree at most 13, hence with even size. For three output factors the degree of $CrM$ is at most 13 as well. For four output factors, only quadratic $r$ can contribute, giving
$$
 \sum_{i<j}R_{ij}\langle CM,x_i x_j\rangle
      =\operatorname{wt}(CM)/2\pmod2.
$$
The numerator is even by degree. In these expressions $R_{ij}$ is the coefficient of $x_i x_j$.

[The verifier](orbit.py) obtains the following exact counts.

| Test | Result |
| --- | ---: |
| Degree-three part fixed by $A$ | 52 dimensions |
| After the parity equations | 41 free binary coefficients |
| Three-output weight tests | 248 independent coefficient rows on monomials through degree two |
| Cubic parts satisfying those tests | 9 |
| Consistent systems for the remaining lower terms | 0 |

For completeness, the 41-variable enumeration is exhaustive. Evaluate $C$ as a particular solution plus a combination of 41 basis functions. The weight identity represents the first set of congruences as quadratic equations in those coefficients. Fix the first 13 coefficients in all $2^{13}$ ways. In each branch, project the vector of equations modulo the span of all coefficient columns of still-quadratic terms. Every genuine solution must solve the resulting affine system. If its kernel has dimension at most ten, enumerate the affine solutions and test them against the original equations. Otherwise fix seven further coefficients in every possible way and repeat. No branch is discarded on a heuristic test. The program checks every surviving cubic by direct counts before solving for the lower terms.

## Why a smaller orbit span is impossible

Composition with $A$ preserves $C_F$ and preserves the extension property. The odd parity functional $f\mapsto\langle f,F_J\rangle$ is zero on $C_F$ by degree and one on every extension. The seven classes therefore have nonzero sum. Over $\mathbb F_2$,
$$
 X^7+1=(X+1)(X^3+X+1)(X^3+X^2+1).
$$
The span of a single orbit is cyclic, so its dimension is the degree of a divisor of this polynomial. The nonzero sum forces the factor $X+1$. The possibilities are 1, 4 and 7. Dimension one gives a fixed class, already excluded by the fixed cubic calculation.

In dimension four, the seven distinct classes belong to the affine three-flat on which the odd functional equals one. They omit just one point. That point is fixed by $A$. Choose a linear section of the quotient on the span, using representatives of degree at most three. The seven lifted orbit points are extensions because adding any element of $C_F$ preserves bentness of the enlarged map.

At any input, the eight lifted values form an affine function of three bits, whose integer weight is 0, 4 or 8. Consequently the eight counts against any fixed indicator $M$ sum to zero modulo four. All the required congruences with nonempty $T$ therefore hold at the omitted point as well. The parity equations also pass to it by affinity. Its class is fixed, so its cubic part is fixed. The finite calculation above excluded even a solution of these necessary tests with fixed cubic part, a contradiction. This proves the theorem.

The argument does not assume the missing point is itself a bent extension. It leaves the case of a full seven-dimensional orbit span open.

Run `python3 orbit.py` with Python 3.10 or later. The [expected output](orbit.txt) records the ranks and survivor counts.
