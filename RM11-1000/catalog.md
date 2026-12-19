# Exhausting the 44-orbit family

**Proposition.** Exactly 24 functions invariant under the three generators of mode 18 attain nonlinearity 1000. This counts functions, including complements. It makes no assertion about inequivalence under affine transformations.

Use the notation and projective pairing of the projective-plane construction. Normalize $F(0)=1$ by complementation, and use $B_p$ and $C_p$ for arbitrary invariant signs and their line sums. Put
$$
 A=(1,b,b,b),\qquad S=\sum_p B_p,\qquad
 A-S=(d,e,e,e).
$$
The repeated entries follow from the rotation on the two fixed bits of the scalar action. Both $d$ and $e$ are even since 73 is odd. Let $H$ denote the two-bit Walsh transform. At zero moving frequency the spectrum is
$$
 H(A+7S)=8HA-7H(A-S).
$$
At any nonzero moving frequency lying over projective point $p$ it is
$$
 H(A-S)+8HC_p.
$$
Each component of $C_p$ is odd, so the full spectrum on each fixed choice of the last frequency is constant modulo sixteen. Its residue is the corresponding entry of $H(A-S)$, and its mean over the 512 moving frequencies is the corresponding entry of $HA$ by inversion.

## Reducing the totals

Suppose the peak is at most 48. At each of the three nonzero last frequencies put $r=d-e$ as an integer. The common residue is $r$ modulo sixteen, and the mean $h=1-b$ is zero or two. The coefficient at zero moving frequency gives $|8h-7r|\le48$, so $|r|\le9$. If $r\ne0$, the extreme allowed endpoints $L,U$ of its residue class in $[-48,48]$ are 80 apart. Hence
$$
 \mathbb E W^2\le (L+U)h-LU
 =1600+h^2-((L+U)/2-h)^2\le1604.
$$
This bounds three of the four mean squares. Even allowing $48^2$ on the last one gives total at most $7116<4\cdot2048$, contradicting Parseval. Thus $d=e=\delta$.

The zero coefficient now requires $|8(1+3b)-28\delta|\le48$. With $\delta$ even the only possibilities are zero for either $b$, $-2$ for $b=-1$, and $2$ for $b=1$. In all cases $S=(1-\delta,b-\delta,b-\delta,b-\delta)$.

## Two matching tables

The signs $B_p(0)$ are arbitrary on thirteen orbits under $R,D$. The signs $B_p(1)$ are arbitrary on 29 orbits under $D$ alone. The rotation acts freely on the three nonzero labels of the last two bits. Fixing label one leaves just the action of $D$ on points. The other two columns follow by rotation. To make the enumeration explicit, visit first-column representatives in table order. For the second collection visit each representative and its next two rotations, recording the orbit of each point at its first appearance. The script `catalog.py` generates the orbit sizes and two incidence matrices. Their entries count points from one orbit on the polar line of a representative. Multiplying by orbit signs therefore gives the line sums.

Enumerate all $2^{13}$ first masks and retain those with total $1-\delta$, weighting signs by orbit sizes. Each gives a vector of thirteen line sums $a_p$. For the second masks use all $2^{29}$ sign choices with weighted total $b-\delta$. Visit them in binary reflected Gray order, updating line sums by changing one sign at a time. The all-positive initial vector is skipped because its total is 73. At each of the thirteen representatives let $u,v,w$ be the second-mask line sums on that point and its two rotations. They give the three remaining components of $C_p$ in some order. For a first mask to be compatible we must have
$$
 \max\bigl(
 |a_p+u+v+w+\delta/2|,\ |a_p+u-v-w|,\ 
 |a_p-u+v-w|,\ |a_p-u-v+w|
 \bigr)\le6.
$$
These inequalities are sufficient by the spectral formulas and equivariance on every orbit. For each possible triple in $\{-9,-7,\ldots,9\}^3$ and each representative, store the compatible first masks as a bit set. Intersect the thirteen sets for each second mask. The resulting counts are

| $\delta$ | First masks | Second masks tested | Solutions |
|---:|---:|---:|---:|
| $-2$ | 0 | 0 | 0 |
| 0 | 430 | 59,726,576 | 12 |
| 2 | 430 | 29,863,288 | 0 |

Every solution has $b=-1$. Complementation doubles the count. The program `catalog.cpp` prints all twelve ordered pairs of masks, with bit zero giving the sign of the first orbit and a set bit denoting a minus sign. Supply `geometry.py` in the same directory as `catalog.py` and use

~~~sh
g++ -O3 -std=c++20 -march=native catalog.cpp -o catalog
python3 -B catalog.py > incidence.dat
./catalog < incidence.dat > actual.txt
diff -u catalog.txt actual.txt
~~~
