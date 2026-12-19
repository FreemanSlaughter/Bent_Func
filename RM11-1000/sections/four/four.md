# Rank four at 36 marks

**Proposition.** Suppose an eleven-bit Boolean sign has Walsh peak at most 48 with all coefficients divisible by 16. On an affine ten-flat with all coefficients odd after division by 16 and exactly $m=36$ marks, suppose $\widehat s=16r$ and the parity of $r$ is quadratic of rank four and weight 384. At all 384 odd sites, $\delta=r-2\sigma$ has magnitude one except for at most **two** sites of magnitude three. The argument leaves the case itself open.

Use the notation and [four-bit block identities](https://github.com/FreemanSlaughter/Bent_Func/blob/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next/rankfour/rank4.md) of the preceding rank-four proof. On the flat write $P=W/16=3s-4h$, $t=[|P|=1]$, $h=st$, $z=s+4h$, $\widehat\sigma=8P$. Thus $\sigma$ is ternary and
$$
 \widehat\delta=16z,\quad \widehat h=4(3\delta-2\sigma),\qquad
 \sum\delta^2=472,\quad\sum\sigma^2=558.
$$
Choose four and six coordinates $(b,u)$ on this side, with dual $(a,y)$, so that $r\bmod2=Q(b)=b_1b_2+b_3b_4$. Let $O,N$ be the ten zeros and six ones of $Q$. At fixed $y$ denote the four-bit transforms of $z,h,t,P$ by $Z,B,U,V$. For the rows at fixed $b$, the unnormalized six-bit transform satisfies
$$
 H_6\delta_b=Z(b),\qquad 2H_6\sigma_b=V(b)=3Z(b)-16B(b).
$$
Here and below we suppress $y$ in the block notation. All $Z$ entries have one common residue modulo four. This follows within each block from oddness of $z$ and across blocks from evenness of $\delta_b$ for $b\in O$.

Write $E=\sum_{b\in O,u}\delta_b(u)^2$. Always $E\le88$ and $8\mid E$ since odd squares equal one modulo eight. It suffices to prove $E\ge72$.

## Reproduction

Run `sh run.sh` with a C++20 compiler and Python 3.10 or later. The output appears in `checked.txt`. Both checks use integer arithmetic only.

## Residue zero and a deficit

Let $L_y(b)=Z(b)/4\bmod2$. This bit is affine in each argument separately. For fixed $y$ the degree-two coefficients of $Z$ are four times sums of four odd terms. For fixed $b$ those of $H_6\delta_b$ are four times sums of sixteen entries of common parity. All higher coefficients are multiples of eight. Thus $y\mapsto L_y$ is an affine map into the space of affine bits on four variables.

For one block put $k=U(0)$ and
$$
 D=2k-\frac{1}{128}\sum_{b\in O}(V(b)^2-9Z(b)^2).
$$
The residue-zero inequality of the cited proof gives $D\ge0$. If $l$ counts the zeros of $\sigma$ on $N\times\mathbb F_2^6$, Parseval gives
$$
 \sum_y D=72-2(174+l)+9E/2.
$$
Consequently $E\ge64$. Suppose $E=64$. Then $\sum D=12-2l$ and $l\le6$.

## Enumerating four-bit blocks

The checker `zero.cpp` uses these block facts, with absolute values in the pairs below.

* Every nonempty block with $D\le12$ has $k\le9$, and either $D=0$ or $D\ge6$.
* For $D=0$ and $k>0$, either $k=1$ or $k=4$. For $k=1$ the weights of $L_y$ on $O,N$ are six and two. On $N$ the pair $(|Z|,|V|)$ is $(12,20)$ where $L_y=1$ and $(8,8)$ elsewhere.
* For $k=4,D=0$ the bit $L_y$ vanishes, $4\mid B$ everywhere, and on $N$ there are three pairs $(24,8)$ and three $(0,0)$, with $B$ nonzero exactly at the first three.
* When $L_y=0$ and $0<D\le12$, the only $(k,D)$ are $(1,6),(1,12),(2,8),(4,12),(6,12)$. At $(4,12)$ some $B$ entry is not divisible by four.

Indeed the Cauchy–Schwarz bound of the cited proof gives
$$
 D\ge 2k-\frac{k}{16}\left(\sqrt{224^2+96^2(16-k)/k}-224\right)>12
$$
for $10\le k\le16$. For smaller positive sizes translate a mark to the origin and make its sign positive. Translation changes Walsh signs only. Loop over all remaining sign masks of even weight and all supports containing the origin. The deficit calculation uses $9Z^2-V^2=96ZB-256B^2$.

Aggregating the counts by deficit and size gives the following table. All sizes from eight through sixteen have zero count in this range of deficits.

| $D$ | $k=1$ | 2 | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 15 | 0 | 0 | 20 | 0 | 0 | 0 |
| 6 | 455 | 0 | 60 | 0 | 0 | 0 | 0 |
| 8 | 0 | 480 | 0 | 0 | 300 | 0 | 0 |
| 10 | 0 | 0 | 0 | 0 | 300 | 0 | 0 |
| 12 | 3003 | 0 | 2160 | 3240 | 0 | 3072 | 105 |

## Excluding $E=64$

If $L_y$ is independent of $y$ and nonzero, at least four entries on $O$ are one. Their squared transform mass is at least $4\cdot16\cdot64=4096$, the whole allowance. The nonempty zero-deficit blocks are impossible since their weights on $O$ are six or zero. At most two other nonempty blocks fit, insufficient for 36 marks.

If $L_y=0$ throughout, the deficit list and total size modulo four require nine size-four blocks, with at most one of positive deficit. Every $\sum_y B(b)$ equals $\widehat h(b,0)$, a multiple of four. Hence the positive-deficit option is impossible. On each row in $N$ this sum divided by four is odd. Counting nonzero $B$ entries there gives an even total across the six rows, whereas the nine blocks give 27.

Otherwise the affine family varies on at least two rows in $N$. Indeed the affine bits restricted to $N$ have weights $0,2,4,6$, and only the zero bit vanishes there. On each varying row $H_6\sigma_b\equiv2L_y(b)\bmod4$. Thus the number $l_b$ of zeros there is even and at least two, since a sign has constant Walsh residue modulo four. Hence $l\ge4$, the total deficit is at most four, all deficits vanish, and $l=6$.

Write $k_1$ for the number of singleton blocks. The preceding parity argument rules out $k_1=0$. Some $L_y$ must vanish identically, since otherwise all have weight at least four on $O$ and the singleton blocks raise the average above four. Thus the family of bits is a linear subspace sampled uniformly. At most three rows on $N$ vary, so every nonzero bit in this space has weight two on $N$ and six on $O$. If the dimension is at least two the average on $O$ is at least $6\cdot3/4>4$. Hence there is just one nonzero bit, with the same two active rows in every singleton block.

For each row of $N$ put $d_b=(\sum_u\delta_b(u)^2-64)/8$, so $\sum d_b=3$. Let $A_b$ count size-four blocks with $B(b)\ne0$, and $J_b$ count singleton blocks with $L_y(b)=1$. Empty blocks have $V=3Z$. Summing $(9Z^2-V^2)/128$ along the row and using the block list gives
$$
 40A_b+4k_1+3J_b=160+36d_b+2l_b.
$$
Of the four inactive rows at least one has $d_b=l_b=0$. In fact the two active rows use at least four zeros and the other four have at most two left. If one of those four uses two and the other three all have $d_b>0$, they have $d_b=1,l_b=0$ and the first has $d_b=0,l_b=2$. Their congruences for $k_1$ modulo ten are respectively 9 and 1, impossible.

Thus $10\mid k_1$ and $4\mid k_1$ by the total size, forcing $k_1=20$. On either active row this implies $10A_b=5+9d_b+l_b/2$. But $5-d_b+l_b/2$ is between three and eight, a contradiction.

## Residue two

Suppose $E\le64$. As in the cited proof an affine permutation and modulation allow $Z(b)\equiv2\pmod8$ for every $b,y$. On $O$ put
$$
 d_b=\delta_b/2,\quad e_b=\sum_u d_b(u)^2,\quad
 p_b=(e_b-1)/2,\quad c_b=d_b(0).
$$
The $e_b$ are odd, so $p_b$ are nonnegative integers with $w=\sum p_b\le3$. The normalization forces $c_b=1$ for $e_b=1$ and $c_b=0$ for $e_b=3$, since the binary sum of the odd sites is zero. For larger $e_b$ the same identity $\widehat h(b,0)=24c_b-8\sigma(b,0)$ and $|\widehat h|\le36$ force $|c_b|\le1$. In every block
$$
 |Z(b)/2-c_b|\le e_b-c_b^2
$$
by summing absolute values off the origin.

Index points by binary integers with the first bit least significant. The checker `two.py` verifies that affine changes preserving $Q$ take the ordered pair $(0,1)$ and triples $(0,1,2),(0,1,4)$ onto all ordered pairs and triples of distinct points of $O$. In increasing order on $O$ the possible $p$ profiles therefore have first four digits
$$
 0000,1000,2000,1100,3000,2100,1110,1101
$$
and remaining digits zero. The seven rows outside the designated triple have $Z(b)=2$. The checker enumerates every block by matching partial Walsh sums on those seven rows for two halves of eight entries in $\{-5,-1,1,5\}$. It imposes the normalization and individual bounds above. Each block determines $h,t,P$ uniquely.

For each profile and center, inversion and Parseval give the following constraints on the 64 blocks. The first line uses that $V/2$ is odd, so each $\sigma_b$ has odd support size at most 63. The last uses the total excess $\sum_{b\in N,u}(\delta_b(u)^2-1)=8(6-w)$.
$$
\begin{aligned}
 \sum_y k&=36, &\sum_y V(b)^2&\le256\cdot63,\\
 \sum_y Z(b)^2&=256e_b, &\sum_y Z(b)&=128c_b &&(b\in O),\\
 24c_b-8&\le\sum_y B(b)\le24c_b+8 &&&&(b\in O),\\
 4096&\le\sum_y Z(b)^2\le4096+512(6-w) &&&&(b\in N).
\end{aligned}
$$

Let $\lambda$ be the binary sum of the four-bit locations of negative marks. The [nine-flat bound](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/nine.md) gives at least eight marks on $j\cdot a=1$ for $j\ne0$. Their signed count is $(\widehat h(0,0)-\widehat h(j,0))/2\equiv2Q(j)\pmod4$. The unsigned count differs by twice the number of negative marks. Thus
$$
 \sum_y U(j)\le20-4[Q(j)+j\cdot\lambda=1],\qquad
 \sum_y\sum_{j\in N}U(j)\le112,
$$
with binary addition inside the bracket. At least two of the six points in $N$ have $j\cdot\lambda=0$, giving the second inequality.

For each bound $\sum_y f\le C$ assign the block score $64f-C$. The file `dual36.json` supplies nonnegative integer combinations indexed by profile and $c_0$, then by $\lambda$ or `None` for all choices. The keys `m`, `un` represent $k$ and $\sum_{j\in N}U(j)$. Indexed keys `v,e,z,b,u` refer to the upper bounds for $V^2,Z^2,Z,B,U$ respectively, with a leading minus for the corresponding lower bound. The checker verifies strict positivity on every allowed block for each of 14 profiles with centers and every $\lambda$. The smallest margin in the supplied certificate is 24. Summing would give a positive total, whereas feasibility requires a nonpositive total. This proves the proposition.
