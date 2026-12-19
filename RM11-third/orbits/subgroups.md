# Symmetries of orders seven, nine and 63

Write $W$ for the unnormalized sign transform. Nonlinearity above 996 requires peak at most 54. We work with stabilizers modulo affine functions. For a cyclic subgroup of odd order, translate the sum of an orbit to zero to obtain linear action. Replacing the word by the binary sum of its translates under the group makes it invariant and changes it only by an affine function.

The resulting restrictions depend on the number and types of moving blocks.

* At nonlinearity above 996, an order-seven element cannot have exactly two **isomorphic** nontrivial irreducible blocks. At nonlinearity 1000 even the two nonisomorphic blocks are impossible. Thus an order-seven element at 1000 must move nine dimensions, since a single block already forces peak at least 96.
* At nonlinearity above 996 there is no element of order nine fixing a five-space and no element of order 63.

## Five-bit preliminaries

The transform $x$ of an odd integer array on five bits is constant modulo four, and its residue modulo eight changes by four times a linear bit. Indeed a change from zero frequency subtracts twice a sum over a hyperplane of size 16, and the quadratic and higher coefficients in the character expansion are divisible by eight since each pair of coordinates is simultaneously one at eight points. For sign arrays, Parseval gives $\sum x^2=1024$.

A five-bit sign has peak at least eight. Otherwise the only possible residue is two modulo four by Parseval. Translate its input to make the residue constant modulo eight, then negate if needed to get $x\equiv2\pmod8$. This works since changing a coefficient's sign adds four modulo eight. Now $x\in\{2,-6\}$, forcing 28 copies of $-6$ by Parseval, whereas the mean must be $\pm1$.

## Two isomorphic blocks

Take the moving six-space as $\mathbb F_8^2$ with the order-seven group acting by scalars. Its nonzero orbits are the nine punctured lines. On the five fixed bits let $A$ be the sign at the origin of this space and $B_i$ the sign on line $i$ off zero. At a fixed five-bit frequency write $a,x_i$ for their transforms and $b=\sum_i x_i$. The full coefficients are
$$
 a+7b,\qquad a-b+8x_i\quad(1\le i\le9).
$$
Indeed each nonzero additive character is trivial on precisely one of the lines, by the nondegenerate trace pairing.

Suppose the peak is at most 54. All $a,b,x_i$ are even, $|a|\le32$, $|b|\le12$ and hence $|x_i|\le12$. The number $t$ of $x_i$ congruent to two modulo four is independent of frequency. The local maxima of $\sum_i x_i^2$ under these inequalities and the two spectral bounds are as follows.

| $t$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Maximum | 288 | 276 | 280 | 252 | 240 | 244 | 264 | 284 | 304 | 324 |

The checker `python3 line_bound.py` loops over even $a,b$, forms the allowed even values of each $x_i$, and tests all unordered nine-tuples summing to $b$. It also verifies the local inequalities used below. The required mean of the row energy is 288, leaving $t=0,8,9$.

## Ruling out the three remaining counts

For $t=0$ the local sum of squares restricted to $|x_i|\ge8$ is at most 192. Each of the nine sign transforms has at most 16 coefficients of magnitude four, since this condition is affine modulo eight and cannot hold everywhere by Parseval. The energy at magnitudes at least eight must therefore total at least $9(1024-16\cdot16)=6912>32\cdot192$.

For $t=8,9$ each of those $t$ signs must attain magnitude ten by the five-bit bound. At most two can do so at any frequency. At such a frequency $|a|\ge18$ for $t=8$ and $|a|\ge16$ for $t=9$. The respective costs are at least $4\cdot18^2$ and $5\cdot16^2$, both exceeding 1024.

## Two arbitrary blocks at peak 48

Use the established reduction $16\mid W$ at nonlinearity 1000. Keep $A,B_i,a,x_i,b$ as above, indexing by the nine nonzero orbits of size seven. Two orbits are the punctured coordinate axes. The formula at zero moving frequency still gives $a+7b$. At the two nonzero frequency orbits supported on a single axis the formulas are $a-b+8x_i$ for the two respective opposite axes, since projection of each mixed orbit onto either punctured axis is bijective.

Put $d=a-b$. Since $x_i$ is even, $16\mid d$. For $d>0$, the cap $|d+8b|\le48$ implies $b\ge-6-d/8\ge-d/2$, with equality only at $d=16,b=-8$. The negative case follows by negation. Hence $a^2\ge b^2$. But $b$ transforms a sum of nine signs, an odd array, so its total energy is at least that of $a$. Equality holds everywhere. Thus either $d=0$ or, up to sign, $d=16,a=8,b=-8$. The first case occurs somewhere by Parseval for $a$.

Both axis transforms have peak at most eight. By the five-bit bound each attains eight and is therefore divisible by four. In particular both have magnitude at most four when $d=0$.

At the nine nonzero moving frequency orbits write the full coefficients as $d+8z_i$. These $z_i$ are even integers by divisibility. We have
$$
 \sum_i z_i=b,\qquad \sum_i z_i^2=\sum_i x_i^2.
$$
In fact summing the 64 coefficients over moving frequencies gives $64a$, and summing their squares gives $64(a^2+7\sum_i x_i^2)$ by Parseval. Use the zero coefficient $d+8b$ and multiplicity seven on every other orbit to obtain both identities.

When $d=0$, the two axes give $|z_i|\le4$ and the others give $|z_i|\le6$, so the sum of squares is at most $2\cdot16+7\cdot36=284$. For $d=16$ all nine $z_i$ lie in $[-8,4]$ and sum to $-8$. Convexity maximizes the sum of squares with at most one coordinate interior, giving three copies of $-8$, one of $-4$ and five of 4, for 288. The case $d=-16$ follows by negation. This is strictly too little in total since the required mean is 288 and $d=0$ occurs.

## Orders nine and 63

For order nine with a five-dimensional fixed space, the other six dimensions are irreducible since $\operatorname{ord}_9(2)=6$. There are seven nonzero orbits of length nine. With the same notation for origin and orbit signs, $|a+9b|\le54$ implies $|b|\le8$. The odd array transformed by $b$ requires mean square at least 32. If $b$ is divisible by four then at most three sites reach eight in magnitude, since they require $|a|\ge18$. Even $3\cdot64+29\cdot16<1024$. Otherwise $|b|\le6$ and the array must be a sign, as a single entry of magnitude at least three would force mean square at least 40. The five-bit bound excludes this too.

For order 63, a block on which the order is divisible by nine has dimension six, with order nine or 63. In the former case the subgroup of order seven can move only a single three-block, which gives peak at least $6\sqrt{256}=96$ by summing over that block and using Parseval. In the latter case the action is scalar multiplication on $\mathbb F_{64}$. If the remaining five bits contain no three-block, the order-seven subgroup acts by scalars on $\mathbb F_8^2$ and is excluded above. If there is a three-block and no two-block, order nine fixes five bits, also excluded.

It remains to consider the order-63 generator $(x,y)\mapsto(\alpha x,Ty)$ on $\mathbb F_{64}\times(\mathbb F_8\times\mathbb F_4)$ where $\alpha$ is primitive and $T$ has order seven and three on the respective factors. Write $A(y)$ and $U(y)$ for the signs at $x=0,1$. At zero moving frequency on the six-space and any frequency $v$ on the remaining five bits,
$$
 W(0,v)=\widehat A(v)+\frac{63}{|O|}\sum_{w\in O}\widehat U(w)
$$
where $O$ is the dual $T$-orbit of $v$. Its size is 1, 3, 7 or 21 according to support.

The singleton forces $\widehat U(0)=0$ since it is even and $|\widehat A|\le32$. The sum on the size-three orbit is a multiple of eight by adding back the zero coefficient and summing on the two-dimensional frequency space, giving four times a sum of eight signs. Similarly the size-seven sum is a multiple of 16. Both must vanish by the cap. The remaining sum is then $32U(0)$ by Fourier inversion. Its contribution has magnitude 96, impossible even after allowing 32 from $A$.
