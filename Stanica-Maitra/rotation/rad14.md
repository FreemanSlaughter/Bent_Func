# Every nonzero derivative of the dual must have degree five

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem, computer-assisted.** Suppose a homogeneous rotation-symmetric quartic Boolean function $f$ on fourteen variables is bent, with Walsh dual $g$. Then for **every** nonzero direction $a$,
$$
\deg\big(g(x+a)+g(x)\big)=5.
$$
Equivalently, the sixth differential of $g$ is an alternating six-form with zero radical. This strengthens the [dual degree obstruction](dual14.md). The existence of $f$ remains unresolved.

## Reduction to two directions

Use the notation, coefficient formula and bound $\deg g\le 6$ of [the degree argument](dual14.md). Write $T$ for the quartic form of $f$. In an arbitrary basis of the input and the corresponding dual basis of frequencies, let $H$ be the eight-form whose coefficient on each eight-set is the parity of disjoint pairs of terms of $T$ covering it. The sextic coefficient of $g$ on any six-set $B$ is $H_{B^c}$. Thus the degree-five coefficient of $g(x+a)+g(x)$ on a five-set $J$ is
$$
\sum_{i\notin J}a_i H_{J^c\setminus\{i\}}=(a\wedge H)_{J^c}.
$$

The directions with $a\wedge H=0$ form a linear space invariant under simultaneous cyclic shifts of the two original layers and under their exchange $\tau$, because $g$ has both symmetries. Any nonzero such space contains a nonzero fixed vector of $\tau$, since $(1+\tau)^2=0$. This vector is $(b,b)$. In the coordinates $(t,t+z)$ it acts as the linear functional $b\cdot z$.

The possible $b$ form a cyclic binary code of length seven. The factorization
$$
X^7+1=(X+1)(X^3+X+1)(X^3+X^2+1)
$$
and the Chinese remainder theorem give three simple summands, each occurring once. Their nonzero words are respectively the cyclic shifts of the binary masks $127$, $23$, $29$. Indeed each of the last two shift orbits together with zero forms a three-dimensional code, verified by addition, and each orbit is transitive on its seven nonzero words. Reflection of the seven indices interchanges these two orbits and preserves the normalized diagonal graphs $Q$. Thus it suffices to test $b=23,127$ and $Q=1,7$ in the mask conventions of the degree argument.

## A preliminary count of coverings

As before let $Q$ denote the selected fixed monomials, projected to edges on the seven opposite pairs. Each pair of selected monomials exchanged by $\tau$ projects to a common triple or four-set of pair indices. Let $C$ and $\Omega$ record the parities of the counts on these triples and four-sets, and put $B=C\cup\Omega$ as a family of sets.

For a union $S$ of five, six or seven opposite pairs, Walsh inversion forces the integer sign coefficient $c_S$ to be divisible by $16,64,128$, respectively. Consequently for five or six pairs the number of unordered triples of distinct selected terms with union $S$ is even. For seven pairs the number of unordered quadruples with union $S$ is even. This follows by keeping only the smallest possible number of factors in the product expansion modulo $16$ or $32$. Counting only collections fixed by $\tau$ gives the following parity tests on the projected union.

- On five or six indices count three distinct edges of $Q$, or one edge of $Q$ and one member of $B$.
- On all seven indices count four distinct edges of $Q$, two distinct edges of $Q$ and one member of $B$, or two distinct members of $B$.

All counts in a given test are added modulo two. Two exchanged pairs with identical projection cannot cover seven indices. This justifies using only the parities in $B$.

## Exhaustion

The checker [rad14.py](rad14.py) imports [dual14.py](dual14.py). Fix $Q,\Omega$ passing the covering tests for at least one $C$. Impose the coefficients of $b\wedge H=0$ on nine-sets with six, five, four or three $t$ indices. To account for symmetry, use one nine-set in each cyclic orbit and all shifts of $b$. Omitting the remaining equations enlarges the list being screened.

As in the degree argument the six-index group is constant and the five-index group is linear after fixing $Q,\Omega$. For each solution of the latter group, the four-index group is linear in the next thirty variables. Its solution space leaves the three-index group linear in all remaining variables together, since two quartics each of $t$-degree at most one cannot produce $t$-degree three. The code checks this linearity by polarization. It also checks that the five bits of $C$ are already determined before solving the four-index group, so the covering filter applies to the entire ensuing affine space. Each consistent space is sent to [rad14.cpp](rad14.cpp) for enumeration.

The 1,182 input orbits consist of 1,161 of size fourteen, the two alternating words forming a single orbit, and the diagonal. On the diagonal the quadratic changes by one on translation by the all-ones vector, because its cyclic graph has even valencies and an odd number of edges. Hence the diagonal sum is zero. If $w$ long orbits and $e$ alternating orbits have value one, then
$$
 W_f(0)=14(1161-2w)+2(1-2e).
$$
For each nonzero frequency the code sums the character over each orbit with function value one and multiplies the total by $-2$. The [transcript](rad14.txt) shows the successive counts after requiring magnitude 128.

Run the two stages in the same directory with assertions enabled.

```sh
python3 rad14.py > cases.in
g++ -O3 -march=native -std=c++20 rad14.cpp -o rad14
./rad14 < cases.in
```

The two directions yield 7,840 and 1,375,731,712 candidates, respectively, counted before removing any overlap between directions. None is bent. This proves the theorem.

AI-assisted research draft. No claim of priority or independent peer review.
