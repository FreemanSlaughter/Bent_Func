# Excluding all distinguished positions in the odd case at 32

We use the [hyperplane counts](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/odd.md), [nine-flat theorem](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/nine.md), [cubic moment identity](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b1codes/moments.md) and the classifications of [fourteen](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b1codes/fourteen.md) and [sixteen exceptional points](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b1codes/sixteen.md) in the previous draft.

**Computer-assisted proposition.** On an all-odd ten-flat at $m=32$, suppose the restricted quartic sign has transform eight modulo sixteen. Then $y$ cannot take the value 13. In particular the only remaining fourteen-point type has class sizes $(3,3,3,5)$. Of the 247 sixteen-point possibilities, all 204 distinguished placements are excluded. A plane test combined with the sum bound below excludes another 24 models without a distinguished position. Thus at most 19 out of 247 possibilities remain. No existence assertion is made.

## Fixed sites and affine cuts

Let $q$ be the sum of the five paired products on ten bits, let $J$ exchange paired coordinates and put $\chi=(-1)^q$. In the remaining cases the 32 marked sites, with their paired coordinates exchanged, form a set $U$ such that
$$
 Z(x)=-2y(x)=\sum_{u\in U}\chi(u+x).
$$
The exceptional set $E$ has size 14 or 16, with $y=-7$ except possibly for a single distinguished point with $y=13$. With all vector sums in the binary field put
$$
 d=\sum_{e\in E}q(e)e=\sum_{u\in U}q(u)u .
$$
The moments of $U$ through degree three equal those of $E+d$. Both sets have first moments zero and second moment matrix $J$. Every affine hyperplane meets $U$ in at least eight points.

Suppose a distinguished point exists. Use the earlier classification to take one representative per placement and translate both sets to put the distinguished point at zero. To justify the change of coordinates, for a symplectic linear map $L$ take $c$ such that $q(Lx)=q(x+c)$ as in the fourteen-point argument. Under $E\mapsto LE+b$ use $U\mapsto L(U+c)+b$. This preserves the formula for $Z$. Translation preserves the vector $d$ by the first and second moments, since $\sum q(e)=1$ modulo two. The linear change takes $d$ to $L(d+c)$, so matching cubic moments are preserved as well.

The sum $Z(0)=-26$ forces $U$ to contain exactly three sites $A$ with $\chi=1$. Their sum is $d$, by the first moments. The other 29 sites, called $B$, are all in $\{\chi=-1\}$. Enumerate $A$ by taking two distinct sites and forming the third by the sum constraint.

For each nonzero $x\in E$ define the affine hyperplane
$$
 H_x=\{u:\chi(u+x)=\chi(u)\}
$$
and let $m_x=|A\cap H_x|$. Since $Z(x)=14$, exactly nine of the 32 summands are negative. Of them $3-m_x$ lie in $A$, so $|B\cap H_x|=6+m_x$. Thus $6+2m_x\ge8$, or $m_x\ge1$.

Write $v(u)=(u,1)^t$ and $G(S)=\sum_{u\in S}v(u)v(u)^t$ over the binary field. The matching moments determine the following matrix without knowing $B$.
$$
 G(B\cap H_x)=G((E+d)\cap H_x)+G(A\cap H_x).
$$
Indeed multiplying each entry of $v(u)v(u)^t$ by an affine indicator uses moments only through degree three. The rank of this matrix cannot exceed $k=6+m_x$. At rank exactly $k$, every $v(u)$ with $u\in B\cap H_x$ must lie in its column space. This follows since the matrix is $NN^t$ with $k$ columns in $N$, and the image is contained in that of $N$ with the same dimension. We discard any candidate for $B$ violating even one such image condition. This simultaneous restriction is important.

## Testing the 29 remaining sites

For a candidate $u$ let $Y_u=(\chi(x+u))_{x\in E\setminus\{0\}}$. The target sum of the 29 rows has coordinates $a_x=14-\sum_{u\in A}\chi(x+u)$. For an arbitrary integer vector $z$ the dot product $z\cdot a$ cannot exceed the sum of the 29 largest values of $z\cdot Y_u$ over the surviving pool. We start with $z=a$ and, writing $c$ for the sum of the 29 maximizing rows, use $z\gets z+a-c$ for up to 1024 tests. Ties use the smaller binary index first. Only a strict violation yields an exclusion. In dimension at most 16 these comparisons fit within signed 32-bit integers since every coordinate of $z$ is bounded by $19+1024\cdot48$.

For fourteen points there must also be a site $f\notin E$ with $y(f)=-11$. Try every such position if needed. This time $Z(f)=22$, with five negative entries. Hence $|B\cap H_f|=2+m_f$ and $2+2m_f\ge8$ forces $m_f=3$. Repeat the matrix test with $k=5$ and the row test with one more coordinate for $f$.

For sixteen points, $Z(x)\le6$ at all $x\notin E$ by the count table and $B=0$ in the earlier notation for the count of extreme negative values. Nine triples in the enumeration need an additional weighted inequality. Use the following pairs of lists of indices, with the low two bits forming the first hyperbolic pair. Sum $Z$ on the first list and subtract it on the second.

| Added indices | Subtracted indices |
|:---|:---|
| 42, 170, 554, 682 | 34, 162, 546, 674 |
| 1023 | none |
| 963, 963 | every nonzero element of $E$ |

Only use a test when all subtracted indices belong to $E$. An upper bound follows by using the known values on $E$ and six elsewhere. A lower bound comes from the three fixed sites and the 29 smallest individual contributions from the surviving pool. An incompatible pair of bounds excludes the triple.

## A cubic tensor for one remaining model

The enumeration sets aside the model where $E$ consists of zero and the fifteen nonzero points supported on a single coordinate pair. Here $d$ is all ones. On each pair the three members of $A$ have values adding to $11$ in binary. For each of the three nonzero pair shifts, at least one member must retain its positive sign by $m_x\ge1$. A member with pair value $11$ would lose its positive sign under every nonzero shift. Any other pair value loses it under precisely one shift. If one value is $11$, the other two must coincide by the sum constraint, making one shift lose all three signs. Consequently the three values are exactly $00,01,10$ in every pair, so $m_x=2$ everywhere.

The required total for $B$ over the fifteen nonzero shifts is therefore $15\cdot13=195$. If $u\in B$ has $j$ pairs equal to $11$, then $j$ is odd and its contribution is $4j-5$. The possibilities are $-1,7,15$, and at most one point contributes 15. Since $29\cdot7=203$, at most two sites contribute $-1$.

Now translate $U$ by $d$. Its moments through degree three agree with $E$. Choose three distinct coordinate pairs and sum the tensor product of the three two-bit projections of each translated point. This sum is zero over the binary field because it vanishes termwise on $E$. In $B+d$, sites initially contributing 7 or 15 have support in at most two pairs. Thus at most two simple tensors can contribute from $B+d$.

On each chosen pair the three projections of $A+d$ are the three distinct nonzero two-bit vectors. Independent invertible changes of basis in the three pairs make their tensor sum
$$
 e_1^{\otimes3}+e_2^{\otimes3}+(e_1+e_2)^{\otimes3}.
$$
This tensor cannot be a sum of at most two simple tensors. Every nonzero contraction on the first factor has matrix rank two, by direct inspection. For two simple tensors there is always a nonzero contraction killing the first summand and leaving rank at most one. This contradicts the cubic moments and excludes the remaining model.

## A plane test without a distinguished position

Suppose $|E|=16$ and all $Z(x)=14$ on $E$. Take any four points $P\subseteq E$ with binary sum zero and with $\sum_{x\in P}q(x)=1\bmod2$. The product of the four signs $\chi(u+x)$ is constantly negative. Their sum is thus two or minus two. The indicator $b(u)$ of a negative sum has degree at most two. Indeed the four bits $q(u+x)$ have weight one or three, so $b$ equals the sum of all six pair products of these bits modulo two. On writing each bit as $q(u)$ plus an affine function $\ell_x(u)$, the contributions in $q(u)^2$ cancel, and the coefficient of $q(u)$ is $\sum_x\ell_x(u)=1$.

The sum of these four signs over $U$ is $4\cdot14=56$. Hence exactly two sites in $U$ have $b=1$. Their binary sum cannot vanish. The cubic moment identity gives the test
$$
 0\ne\sum_{u\in U}b(u)u=\sum_{v\in E+d}b(v)v.
$$
We also compare the required total 224 with the sum of the 32 largest values of $\sum_{x\in E}\chi(x+u)$, as in the earlier weighted test with all weights one. The checker enumerates all four-subsets and uses these two tests independently.

| Odd labels | Neither excludes | Plane only | Sum only | Both |
|---:|---:|---:|---:|---:|
| 6 | 6 | 18 | 2 | 4 |
| 10 | 13 | 0 | 0 | 0 |

## Reproduction

Run the accompanying shell script with Python 3.10 or later and a C++20 compiler. The Python step regenerates the model representatives using the earlier symplectic-basis construction. The C++ step checks all eight placements on fourteen points and all 204 placements on sixteen points, reserving exactly one model for the tensor argument. All tests use integers.
