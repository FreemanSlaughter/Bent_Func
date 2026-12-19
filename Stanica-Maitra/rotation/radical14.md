# A rank bound for the all-ones derivative on fourteen variables

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Let $f$ be a homogeneous, rotation-symmetric quartic on $V=\mathbb F_2^{14}$ with alternating form $T(a,b,c,d)=D_aD_bD_cD_d f$. Let $e$ be the all-ones word and $C=T(e,\cdot,\cdot,\cdot)$ the alternating three-form of $D_e f$. Write $R=\{a:C(a,\cdot,\cdot)=0\}$.

**Proposition.** If $f$ is bent, then $R$ does not contain the diagonal subspace $D=\{(x,x):x\in \mathbb F_2^7\}$ and the linear map $a\mapsto C(a,\cdot,\cdot)$ has rank at least nine. Also the radical of $T$ is zero, so $D_a f$ has degree exactly three for every nonzero $a$. See [directions14.md](directions14.md) for the further consequence that every nonzero contraction of $T$ has rank at least six.

This is a computer-assisted exclusion. Run `python3 radical14.py` in the directory containing `radical14.cpp`, `invariant14.py`, `cases.py` and `basis.py`, with Python 3.10+ (assertions enabled) and a local g++ supporting 128-bit integers. The transcript is in `radical14.txt`.

## Why the diagonal matters

Let $\rho$ be the shift, $d=\rho^2$ and $\tau=\rho^7$. Then $D=(1+\tau)V$. The space $R$ is shift invariant and contains $e$. Over $\mathbb F_2$,
$$
X^7+1=(X+1)(X^3+X+1)(X^3+X^2+1).
$$
The action of $d$ on $V$ splits as a fixed plane $E$ plus two copies of each of two distinct three-dimensional simple modules. This follows from the two cycles of length seven and the square-free factorization. On $V/R$ the fixed part has dimension at most one since $e\in R$. Write $V=E\oplus A\oplus B$, where $A$ and $B$ are the six-dimensional spaces each consisting of both copies of a simple type.

We exclude three possibilities by calculation below.
1. $D\subseteq R$.
2. $A\subseteq R$.
3. $B\subseteq R$.

To see why they suffice, suppose $\dim(V/R)<9$. Then the quotient has at most two three-dimensional constituents counting multiplicity. If one type is missing then $A$ or $B$ lies in $R$. Otherwise every simple type has multiplicity at most one in the quotient. Since $1+\tau$ commutes with $d$ it preserves each simple summand there. It has square zero, so it acts as zero on each simple summand. Then $D=(1+\tau)V\subseteq R$.

The radical of $T$ is shift invariant and $T$ vanishes on every pair from it. The invariant-space lemma on page 3 of [the fourteen-variable note](../fourteen.pdf) puts it inside $E$, spanned by the two alternating words. The shift interchanges these words, so a nonzero radical would contain $e$. This would give $R=V$. The equivalence with the derivative statement follows by taking three differences of $D_a f$.

## Two finite calculations

For $D$, the shifts of the word $a$ with binary mask 129 (positions zero and seven) span $D$. For $A$, take the word of mask 277 (positions zero, two, four and eight). Its seven coordinates on the even positions form the word of mask 23. Its rotations span a simple three-dimensional module, as in [invariant14.md](invariant14.md), Section 2. Shifting also to odd positions gives both copies of that simple type. Call this space $A$. Multiplication of coordinate indices by 13 interchanges the simple types, since the two cubic factors are reciprocal. It therefore suffices to exclude $A\subseteq R$ to exclude $B\subseteq R$.

For each mask $a$ impose
$$
T(e,a,e_i,e_j)=0 \qquad(0\le i<j<14)
$$
on the 73 quartic orbit bits, where $e_i$ are coordinate vectors. The equations imply the same conditions for every cyclic shift of $a$ and hence every vector in their span. Each left side is linear in the orbit bits and is calculated by four differences at zero. The program chooses a basis $b_1,\ldots,b_m$ of the kernel, ordered by decreasing degree in $t$ after changing coordinates to $(t,t+z)$ with $t,z$ of length seven. More precisely it eliminates leading monomials by decreasing $t$-degree, then $z$-degree, then binary index. Call the basis variables of $t$-degree at least two outer variables and the rest inner variables.

We apply the necessary 13-bit projection test of [invariant14.md](invariant14.md), Section 1. The inner variables all map to zero, as verified on the basis. The units modulo 14 act by multiplying coordinate indices. They preserve rotation symmetry, bentness, quartic homogeneity and $e$, and act on the projection as in [cases.py](cases.py). We use only units stabilizing the cyclic span of $a$, determined by checking membership of the transformed generator in that span. For every orbit of admissible projection values under this subgroup we keep all lifts of the least value.

| Mask | Stabilizing units | Equation rank | Kernel dimension | Outer variables | Inner variables |
|---:|:---|---:|---:|---:|---:|
| 129 | 1, 3, 5, 9, 11, 13 | 15 | 58 | 23 | 35 |
| 277 | 1, 9, 11 | 16 | 57 | 26 | 31 |

## Cubic weight equations

Take one representative $S$ per cyclic orbit of coordinate sets with $|S|\ge 10$. There are 108 such sets. Write $w_S$ for Hamming weight of a Boolean function on the subcube of words supported on $S$. If $f$ is bent, Walsh inversion gives
$$
2^{|S|}-2w_S(f)=2^{|S|-7}\sum_{\operatorname{supp} u\subseteq S^c} W_f(u)/128.
$$
The sum on the right is even for $|S|<14$ and the prefactor is divisible by 16 for $|S|=14$. Thus $8\mid w_S(f)$.

For $f=\bigoplus_i x_i b_i$, the integer identity for the weight of an XOR yields
$$
w_S(f)=\sum_{\varnothing\ne I} (-2)^{|I|-1} w_S\left(\prod_{i\in I} b_i\right)\prod_{i\in I}x_i.
$$
Terms of degree at least four vanish modulo eight. The program checks that every remaining integer coefficient is divisible by four. Dividing by four and reducing modulo two gives a cubic system $F(x)=0$ with 108 components. All weights used to build it are calculated in the original coordinates.

## Exhaustive solution

For a vector-valued system we may take the quotient of its target by the span of any chosen coefficient vectors. All solutions survive the resulting equations. We use two such projections of $F$.

* The span of coefficients of monomials involving at least two inner variables has rank 89. The quotient system is affine in the inner variables at fixed outer assignment.
* The span of pure inner cubic coefficients has rank five. Its quotient system is quadratic in the inner variables at fixed outer assignment. We solve it on all inner variables for every outer assignment passing the preceding test.

At each recursive step the quadratic solver projects out the span of all current quadratic coefficients. Binary elimination gives the solutions of the resulting affine system. If inconsistent, discard the branch. If the dimension drops, substitute the parametrization into the current quadratic polynomial and repeat. The coefficients after substitution are recovered by evaluation at zero, unit vectors and sums of two unit vectors. If the dimension stays fixed and exceeds 14, branch on both values of the last variable. In smaller dimensions enumerate directly in reflected Gray order. When bit $t$ flips, the lower bits are all zero except bit $t-1$ if $t>0$. The solver tracks contributions of higher bits in the corresponding linear coefficient, updating the lower coefficients after each flip. It restores the last high bit's contribution before returning to the parent branch.

The following table reports the number of outer assignments after the projection test, then the number consistent with the affine quotient, then counts of full assignments after the remaining tests.

| Mask | Outer | Consistent | Quadratic quotient | Full cubic system | $W_f(0)=\pm128$ | $W_f(e_0)=\pm128$ too |
|---:|---:|---:|---:|---:|---:|---:|
| 129 | 147,456 | 88,844 | 118 | 81 | 3 | 0 |
| 277 | 1,179,648 | 831,720 | 197 | 126 | 3 | 0 |

Python checks all assignments surviving the full cubic system independently by evaluating the selected monomial orbits and recomputing all 108 weights. Every assignment passing frequency zero fails the first unit frequency. Their orbit masks and both Walsh coefficients are listed in [the transcript](radical14.txt).

This proves the proposition. The case where the all-ones contraction has rank at least nine remains open.
