# A projective-plane certificate

Here is a short certificate of the lower bound using just 73 points of $PG(2,8)$. It also gives a second specification of the function independent of its discovery.

Write $K=\mathbb F_2[T]/(T^3+T+1)$, with $i_0+i_1T+i_2T^2$ denoted by the integer $i_0+2i_1+4i_2$. Write the input as $(x,y,z,s)\in K^3\times\mathbb F_2^2$, indexed by $x+8y+64z+512s$ using these integer labels and the analogous two-bit label. Each hexadecimal digit $d$ specifies a Boolean value $d_s$ at each of $s=0,1,2,3$, reading the bits from least significant first.

Assign digit `e` at the zero vector of $K^3$. Every nonzero vector receives the digit of its projective point. For $[x:y:1]$ take the following grid with rows $x$ and columns $y$, both in order from zero to seven.

~~~text
e12d2d2d
113c3c3c
8645e50e
79ab39ee
860e45e5
79eeab39
86e50e45
7939eeab
~~~

Assign `110f0f0f` to $[1:y:0]$ in order and `1` to $[0:1:0]$. These instructions specify all 2,048 output bits.

## The line sums

Put $c=(-1,1,1,1)$ and assign the following four integers to each digit.
$$
 R_a(d)=\frac{c_a}{2}\sum_{s\in\mathbb F_2^2}(-1)^{d_s+a\cdot s},\qquad a=0,1,2,3.
$$
Direct addition gives $\sum_p R(p)=R(\mathtt e)=(1,1,1,1)$, summing over all projective points $p$ and using $R(p)$ for the row of its digit.

For a line $L$ let $S(L)=\sum_{p\in L}R(p)$. The following table gives one check per orbit. The normal $ijk$ denotes the line $ix+jy+kz=0$ using field operations. The nine digits are listed in the grid order above, followed by those at infinity.

| Normal | Orbit size | Digits | $S(L)$ |
|---|---:|---|---|
| 001 | 1 | `110f0f0f1` | $(-3,-3,-3,-3)$ |
| 011 | 3 | `116969691` | $(-3,-3,-3,-3)$ |
| 021 | 9 | `dc595bee1` | $(3,-3,3,-3)$ |
| 031 | 9 | `230ee34a1` | $(-3,3,-3,3)$ |
| 121 | 9 | `d1e95e49f` | $(3,-3,3,-3)$ |
| 131 | 9 | `216eeb030` | $(-3,3,-3,3)$ |
| 241 | 3 | `d30b5709f` | $(1,-3,-3,-3)$ |
| 251 | 9 | `236947590` | $(-3,-3,-3,1)$ |
| 261 | 3 | `dceae76b0` | $(3,3,3,3)$ |
| 271 | 9 | `2c49e7eaf` | $(3,3,3,3)$ |
| 100 | 3 | `e12d2d2d1` | $(-1,-1,-1,-1)$ |
| 120 | 3 | `ec63095af` | $(1,1,1,1)$ |
| 130 | 3 | `e3e95eee0` | $(3,3,3,3)$ |

The two operations on points are coordinatewise squaring and $A(x,y,z)=(y,x+y,z)$. They commute and have order three. The digit table is unchanged under squaring. Under $A$, its bits move by the permutation $0\mapsto0$, $1\mapsto2$, $2\mapsto3$, $3\mapsto1$. This permutation is linear on the last two bits, so it merely permutes the three nonzero columns of $R$. On line normals the actions are squaring and $A^{-t}=A^2$. Applying their nine combinations and normalizing gives the thirteen disjoint orbits of the displayed sizes. Therefore every line sum has coordinates in $\{\pm1,\pm3\}$.

## From lines to the spectrum

The additive characters of $K^3$ are indexed by $u\in K^3$ through $v\mapsto(-1)^{\operatorname{Tr}(u\cdot v)}$, by nondegeneracy of the trace pairing. Indeed $\operatorname{Tr}(1)=1$, so every nonzero $u$ gives a nontrivial character. For $u\ne0$ the sum on the seven nonzero vectors of a point $p$ equals 7 when $p\in L_u$ and $-1$ otherwise. Thus the Walsh coefficient at $(u,a)$ is
$$
 W(u,a)=2c_a\left(1-\sum_p R_a(p)+8S_a(L_u)\right)=16c_a S_a(L_u).
$$
At $u=0$ it is $2c_a(1+7\sum_p R_a(p))=16c_a$. The Walsh peak is 48 and the nonlinearity is 1000.

Each of the four columns has line-sum counts $31,3,6,33$ at $-3,-1,1,3$ respectively. The 9 lines per column with sum of absolute value one each account for seven frequency vectors. Together with the four zero-normal coefficients, this gives $4(9\cdot7+1)=256$ coefficients of magnitude 16 and 1,792 of magnitude 48.

Run `python3 plane.py` to check all the point assignments, symmetries, individual line sums and orbit sizes. It also reconstructs the entire truth table and checks equality with `word1000.hex`.
