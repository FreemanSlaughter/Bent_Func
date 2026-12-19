# A stronger local bound from all six pairs of layers

Take the first nine-bit sign $F$ in [Kavut and Yücel, §3.1](https://arxiv.org/abs/0808.0684) and its product $G(x,y)=F(x)(-1)^{y_1y_2}$ with the two-bit bent sign. The seed is given in `layers.py`. We improve the [earlier local bounds](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/odd_peak/distance.md) around this word and every affine equivalent.

| Exact nonlinearity | Walsh peak | Earlier lower bound on changes | New lower bound |
|---:|---:|---:|---:|
| 997 | 54 | 19 | 23 |
| 998 | 52 | 22 | 26 |
| 999 | 50 | 41 | 45 |
| 1000 | 48 | 52 | 54 |

These bounds also apply when the indicated level is merely a lower bound on nonlinearity. Nonlinearities above 1000 are impossible by the eleven-bit upper bound. This argument does not exclude a better function far from this product.

## Pair inequalities

Write $A_{ux}=F(x)(-1)^{u\cdot x}$ and $s=A\mathbf1$. Every entry of $s$ is $4\bmod8$ and its peak is 28. Let $m_i$ be the binary vector indicating changes in layer $i$ of the four layers, with size $l_i$. Write $d=\sum l_i$. The parity of $d$ equals the parity of the final nonlinearity, since all affine words have even weight. Put
$$
 R_i=s-2A m_i,\qquad L_i=\sum_j R_j-2R_i.
$$
The full spectrum at each nine-bit frequency consists of these $L_i$ up to sign and order. In fact multiplying each Walsh coefficient by the two-bit bent sign of its last two frequency bits makes exactly one of its four summands negative, with a distinct position for each choice of the two bits.

Take any two layers $i,j$, writing $k,l$ for the other two. Set $c=m_i+m_j$, $n=l_i+l_j$ and
$$
 w=s-Ac=(R_i+R_j)/2.
$$
The two complementary coefficients $L_k,L_l$ are $2w\pm(R_l-R_k)$. Consequently a peak at most $B$ requires
$$
 2|w|+|R_l-R_k|\le B
$$
pointwise. Also $w\equiv n\pmod2$ everywhere. The inputs of $c$ belong to $\{0,1,2\}$.

For any integer vector $z$ let $v=A^tz$ and $U=\max v$. Under a cap $|w|\le K$,
$$
 D=\sum_u(s_u z_u-K|z_u|)\le v^tc\le nU.
$$
If $nU-D=b$, every site of $c$ must satisfy $U-v_x\le b$. Also each row costs $|z_u|(K-\operatorname{sgn}(z_u)w_u)$ of this slack. The same inequality works with $s,w$ translated by the same known vector.

## Peak at most 54

**Pair bounds.** Every odd $n$ is at least 9. Every even $n$ is at least 12, and at 12 the vector $w$ is constantly two modulo four.

Use `dual52.txt` from the earlier note. We have $T=\sum |z|=500000002$, $U=100000004$, $z\cdot s=28T$. Write $\chi_t(u)=(-1)^{t\cdot u}$. All correlations $|\langle z,\chi_t\rangle|$ except $t=146$ are at most $184257538$, with correlation $T$ at 146. All $|\langle |z|,\chi_t\rangle|$ except $t=0$ are at most $184257538$.

For odd $n$, the representative $\rho$ of $w\bmod4$ in $\{1,-1\}$ is a signed character. This follows by expanding the integer character products, whose nonlinear coefficients are divisible by four. Since $|w|\le27$, we have $|w+\rho|\le26$. Thus $nU\ge2T+z\cdot\rho>7U$ unless $\rho=-\chi_{146}$. In that case the second certificate `odd146.txt` with $s-\chi_{146}$ and cap 26 gives $U=10000005$, $D=80000005>7U$.

For even $n$, the cap is 26, giving $nU\ge2T$ and $n\ge10$. At 10 the slack is only 36, permitting 89 columns. Each of the 114 nonzero dual weights exceeds 36 in magnitude, forcing $Ac=2\operatorname{sgn}(z)$ there. On these rows and columns the matrix has rank 84 modulo 1009. Try all $3^5$ choices of free entries, allowing only $0,1,2$ in the pivot positions. The 27 possibilities give peaks 30 or 38 for $w$, excluding ten. Finally $\rho=(-1)^{w/2}$ is again a signed character and $|w|\le25-\rho$. Therefore $nU\ge3T+\sum|z|\rho>12U$ unless $\rho=-1$ identically.

At nonlinearity 997, every partition into two pairs has one odd and one even total. Thus $d\ge21$. Equality requires three same-parity layers with each pair totaling 12, so each has six changes. On these three layers the even values $(A m_i)_u$ at any fixed row would have to be pairwise different modulo four, since each pair must sum to two modulo four. Impossible.

At nonlinearity 998 all pairs have $|w|\le26$, hence $n\ge10$ regardless of parity. We need the stronger bound for odd $n$ in this case. If $n$ is odd then $|w|\le25$, giving $nU\ge3T$ and $n\ge15$. Thus $d\ge24$. Equality makes every pair total 12, leading to the same contradiction.

## Peak at most 50

Here odd pairs have cap $K=25$ and even pairs have cap $K=24$. At peak 48 only the latter case occurs, since all Walsh coefficients are divisible by 16 and $4w=L_k+L_l$. The exact certificates are as follows, with slack at the indicated minimum.

| File | $K$ | $U$ | $D$ | Minimum $n$ | Slack |
|:---|---:|---:|---:|---:|---:|
| `d25.txt` | 25 | 100000010 | 1500000006 | 15 | 144 |
| `d24.txt` | 24 | 100000007 | 2582505548 | 26 | 17494634 |

At $n=15$ the 111 nonzero weights force $w=25\operatorname{sgn}(z)$ on those rows. Only 111 columns are admissible. The resulting system has full rank modulo 1009. It gives a unique possible $c$, binary, listed in the transcript. Its $w$ has magnitude at least 23 on a set $J$ of 436 frequencies.

At $n=26$ the slack permits just 265 columns $C$. Also $w=24\operatorname{sgn}(z)$ on the 120 rows with $4|z_u|$ larger than the slack. Indeed $w$ is divisible by four in this even-pair case. For peak 48 this follows immediately from divisibility by 16 of the full spectrum. For peak 50 the [odd-candidate argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/odd_peak/odd.md) gives each $L_j\equiv\pm2\pmod{16}$ after undoing normalization. Hence $4w$ is $0$ or $\pm4$ modulo 16, and parity of $w$ forces the zero case.

Three layers with 13 changes each are impossible. On the 120 mandatory rows all three pair sums $R_i+R_j$ would be the same $\pm48$ with sign fixed by the certificate. Thus each $R_i$ there would equal $\pm24$, contradicting its residue two modulo four.

For nonlinearity 1000 all pairs have at least 26 changes, so $d\ge52$. Equality would give 13 changes on each layer, excluded above.

For nonlinearity 999 each partition into two pairs has an odd and an even pair. Thus $d\ge41$. Denote by the first entry below the size of the unique layer of different parity, and list the other three in increasing order. Pair sums of at least 15 when odd and at least 26 when even leave exactly the following distributions at 41 and 43.
$$
 (2,13,13,13),\quad (1,14,14,14),\quad (2,13,13,15),\quad
 (3,12,14,14),\quad (4,13,13,13).
$$
Triples of 13 are excluded. Two 15-pairs sharing one layer are impossible because the unique $c$ forces the two other layers to be identical after removal of the bent signs. Their common transform would have peak at most 25 by the pair inequality, contradicting the nine-bit covering radius 242 established by [Li](https://arxiv.org/abs/2611.00890).

Only $(3,12,14,14)$ remains. For the pair with 15 changes we have $|w|\ge23$ on $J$, so the transforms $R_k,R_l$ of the two 14-layers differ by at most four there. This difference is divisible by eight. Indeed it is divisible by four by equal layer parity, and $2(R_l-R_k)=L_k-L_l\equiv0,\pm4\pmod{16}$ forces divisibility by eight. Thus $R_k=R_l$ on $J$. Both layers pair with the 12-layer to reach 26 changes, so both supports lie in $C$. But $A_{J,C}$ has column rank 265 modulo 1009. Hence their binary vectors are equal, the same contradiction. This proves the last bound.

Run `python3 -B layers.py` with the supplied integer files alongside. It checks all numerical certificates by integer arithmetic, including modular elimination. The linear programs used to select the weights need not be rerun.

## A second neighborhood around a switched word

For the first Kavut–Yücel sign $F$ define $F'$ by negating the twelve entries
$$
 74,81,124,137,164,191,271,276,290,471,481,506
$$
in zero-based, low-bit-first indexing. In the product $G$ use $F'$ in layers $00,11$ and $F$ in the other two. An optional affine output term $y_1+y_2$ gives the representative used in our construction search. Each disjoint pair of equal underlying layers admits the same pair inequality as before, now using its own seed. This word has nonlinearity 996 and requires at least **21, 24, 41, 52** changes to reach 997, 998, 999, 1000 respectively.

For the $F'$ pair, `e26.txt` gives $T=499999997$, $U=100000005$ with $z\cdot s=28T$. The correlation with $\chi_{146}$ is $T$ and the absolute correlations in all other directions are at most 176144777. For $-\chi_{146}$ the certificate `e146.txt` gives $U=100000006$ and $D=799999998$. This proves the same lower bound nine on odd pair sizes at peak 54. For even sizes the cap 26 forces at least ten, with ten permitting 93 columns and forcing 88 rows of rank 88. As before the 27 ternary possibilities give 21 peaks of 30 and six of 38. Thus an even pair needs at least twelve changes. For caps 25 and 24 the certificates `e25.txt` and `e24.txt` give respectively $D/U>14$ and $D/U>25$. These suffice by adding the two disjoint pair bounds, since odd total implies one pair of each parity.
