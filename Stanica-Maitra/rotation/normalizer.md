# The coordinate group in fourteen variables

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem, computer-assisted.** Every homogeneous rotation-symmetric bent function on fourteen variables of degree above two would have coordinate permutation group exactly the cyclic group of order fourteen.

The [degree argument](../fourteen.pdf) on page 1 reduces the task to homogeneous quartics and gives $f(1,\ldots,1)=1$. The [group argument](group.md) shows that any extra coordinate permutation would imply invariance under multiplication by 9 or by 13 on $\mathbb Z_{14}$. We exclude both actions here. Only permutations of coordinates are considered in this theorem.

## Cubic equations

Fix either multiplier, and let $G$ be the group it generates together with cyclic translation. There is one independent Boolean coefficient per $G$-orbit of quartic monomials. Use any basis $b_i$ for these functions and write $f=\bigoplus_i u_i b_i$.

Take a coordinate subset $S$ of size $j\ge10$ and write $V_S$ for the subspace of inputs supported in $S$. If $f$ is bent, Walsh inversion gives
$$
\sum_{x\in V_S}(-1)^{f(x)}
=2^{j-7}\sum_{a\in V_{S^c}}\epsilon_a,
\qquad \epsilon_a=W_f(a)/128\in\{-1,1\}.
$$
This sum is divisible by 16, including when $j=10$ since the sum of sixteen signs is even. Therefore the weight of the restriction is divisible by eight. One representative for each orbit of $S$ suffices.

For a nonempty set $I$ of basis indices, let $m_I$ be the number of points in $V_S$ where all $b_i$ for $i\in I$ are one. Expanding the XOR over the integers gives the weight
$$
\sum_{I\ne\varnothing}(-2)^{|I|-1}m_I\prod_{i\in I}u_i .
$$
Terms of degree at least four vanish modulo eight. For $|I|\le3$ all coefficients are divisible by four, checked directly in the generator. Dividing by four and reducing modulo two gives one cubic equation per orbit. We append the linear equation for $f(1,\ldots,1)=1$.

## Exhaustive evaluation

1. [basis.py](basis.py) changes variables to $(t,t+z)$ for the opposite pairs and row reduces the basis, ordering monomials first by degree in $t$. It retains the combinations of the original orbit sums, and checks the full rank. The basis vectors of degree at least two in $t$ are placed first. Call the corresponding coefficient bits the outer variables. This step changes the cost of enumeration only.
2. [verify.py](verify.py) works in the original input coordinates to construct the exact cubic equations. It packs the coefficients of each monomial in the $u_i$ across all equations into one binary vector. Quotient the equation space by the span of the vectors of monomials involving two or more inner variables. The projected system is affine in the inner variables for every choice of the outer bits. Every solution of the original system still solves the projection.
3. [check.cpp](check.cpp) enumerates every outer assignment. A recursive substitution updates the coefficients of the projected system. Binary elimination gives a particular inner solution and a kernel basis whenever the system is consistent. Gray code enumeration visits the whole solution space once. Each assignment is rechecked in the full cubic system.
4. For the surviving assignments, the program forms the truth table, tests the Walsh coefficients at zero and the first unit vector, then uses the complete Walsh transform if necessary. A bent witness would be printed and the process would return a nonzero status.

| Multiplier | Orbit bits | Outer assignments | Consistent outer assignments | Projected solutions | Full cubic system | Also passing frequency zero | Bent |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 9 | 27 | 16,384 | 1,601 | 413,184 | 56 | 0 | 0 |
| 13 | 47 | 33,554,432 | 35,788 | 1,002,352 | 93 | 6 | 0 |

Run `python3 verify.py` with GCC supporting C++17 and 128-bit integers. The [transcript](normalizer-checks.txt) records the results. The randomized checks in the generator compare the equations to direct weights. All exclusions in the table come from exhaustive enumeration.

This AI-assisted research draft has not been peer reviewed. No priority claim is made.
