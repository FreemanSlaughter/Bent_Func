# A 25-change bound at three products

Let $F$ be any of the three nine-bit signs in [Kavut and Yücel, §3.1](https://arxiv.org/abs/0808.0684), indexed from the low bit of the hexadecimal table. A word of nonlinearity at least 997 must differ from $F(x)(-1)^{y_1y_2}$ in **at least 25 entries**. At even distance the bound is 26. The same holds after any invertible affine change of variables and affine output addition. This strengthens the earlier bound 23 for the first product. The conclusion is local.

## The pair constraints

Write $\chi_x(u)=(-1)^{u\cdot x}$, $A_{ux}=F(x)\chi_x(u)$ and $s=A\mathbf1$. For all three seeds, $\max|s|=28$, $s\equiv4\pmod8$, and $F(146)=-1$. Let $m_i$ mark changed entries of the four layers and let $l_i$ be their sizes. Put $R_i=s-2Am_i$. The eleven-bit Walsh coefficients at each $u$ are, up to signs and order, $L_i=\sum_jR_j-2R_i$. Indeed the bent factor makes one or three summands negative, with distinct exceptional positions at the four frequencies.

Assume a peak at most 54. For every pair $i,j$ with complement $k,l$ set $c=m_i+m_j$, $n=l_i+l_j$ and $w=s-Ac$. Then
$$
 |w|+|A(m_k-m_l)|\le27
$$
by taking $L_k,L_l$. If the total number of changes is even, the peak is divisible by four and the right hand side is 26.

For the certificate `balanced` at each seed let $v=A^tz$, $U=\max v$, $T=\sum|z_u|$, and $R=\operatorname{supp}z$. On $R$, $s=28\chi_{146}$ and $z$ has the sign of $s$. The verifier checks $3T>14U>0$ and $|v_x|\le U$ except at $146$. For any $|s-Ac|\le K$,
$$
 (28-K)T\le v^tc\le nU.
$$
The slack pays $U-v_x$ for each copy of $x$ and $|z_u|(K-\operatorname{sgn}(z_u)w_u)$ for each row. The same formula with the appropriate left side works for shifted $s$.

Here are details of the finite checks used below. Set $b=25U-5T$, $C=\{x:U-v_x\le b\}$, and $M_{ux}=\chi_{146}(u)A_{ux}$ on $R$. Every nonzero $|z_u|$ exceeds $b$.

| Seed | $b$ | $\#R$ | $\#C$ | Rank of $M_C$ modulo 1009 |
|---|---:|---:|---:|---:|
| 1 | 160 | 107 | 53 | 48 |
| 2 | 130 | 107 | 58 | 53 |
| 3 | 140 | 89 | 89 | 84 |

In particular **ten changes are impossible under cap 26 even allowing multiplicities up to three**. The slack $10U-2T\le b$ forces support in $C$ and $M_C c=2\mathbf1$. After modular elimination, checking all $4^5$ assignments to free entries leaves 27 possibilities per seed. Their actual peaks are 30 or 38.

* If $n$ is even then $w$ is even, giving cap 26. Hence $n\ge12$. At twelve changes $w\equiv2\pmod4$ everywhere. Indeed $r=(-1)^{w/2}$ is a signed character by expanding $\chi_x(u)$ modulo four. Since $|w|\le25-r$, the bound becomes $12U\ge3T+\langle|z|,r\rangle$. Every nonconstant character correlation has magnitude at most $U$, since $z=|z|\chi_{146}$. Thus only $r=-1$ works.
* If $n$ is odd, the representative $\rho$ of $w\bmod4$ in $\{1,-1\}$ is a signed character by the same expansion. Now $|w+\rho|\le26$. Write $\rho=\pm A_x$ for a column $A_x$. The minus sign would give a cap-26 vector with $n+1$ changes, excluding $n\le9$ by the ten-change check and the bound $2T\le(n+1)U$. For the plus sign $nU\ge2T+v_x$. For each $x$ with $2T+v_x\le9U$, the `odd` certificate uses $s+A_x$ and cap 26. It forces $n>9$ except at $x=146$, where it forces $n>7$. Thus $n\ge9$ and at equality $Ac\equiv\chi_{146}\pmod4$.
* If an odd pair has cap 25 then $n\ge15$ by $3T>14U$.

For an even total, all pairs need at least 12 changes. Equality at 24 requires every layer to have six changes. Three such layers are impossible since the even $Am_i$ at a fixed row cannot sum pairwise to two modulo four. For an odd total, each partition has totals at least 9 and 12. At 21 the three layers of common parity must each have six changes, again impossible.

## Excluding 23 changes

Label the exceptional parity layer zero and sort the other sizes. The pair bounds leave
$$
 (2,7,7,7),\quad(3,6,6,8),\quad(4,5,7,7),\quad(5,6,6,6).
$$
When two layers have size six, their sum under $A$ is two modulo four, so their difference is also two modulo four. Their complementary pair of size eleven then has cap 25, impossible.

In either remaining case $A(m_0+m_j)\equiv\chi_{146}\pmod4$ for $j=1,2,3$. This follows directly for every size-nine pair. In the second remaining case the size-twelve pairs imply $Am_1,Am_2,Am_3$ are congruent modulo four, since each is odd.

At each row with $|s|=28$ put $a_i=\operatorname{sgn}(s)(Am_i)$, $P=\sum a_i$ and $e=\operatorname{sgn}(s)\chi_{146}$. Then $P-2a_i\ge1$ by the four peak inequalities, hence $P\ge2$. Moreover $a_0+a_j\equiv e\pmod4$. Write $r=(-1)^{a_0/2}$, a signed character defined using $Am_0$ on every row.

When $e=1$, $P\equiv3\pmod4$ and
$$
 P\ge5-2r.
$$
Indeed if $r=-1$, equality $P=3$ would force $a_i\le1$ for all $i$, yet $a_0$ is even and the other three are $-1$ modulo four. If $r=1$ and $e=-1$, then $P\equiv1\pmod4$ and $P\ge9$, since $P\le5$ forces all $a_i\le2$, with $a_0$ zero modulo four and the others $-1$ modulo four.

For $r=1$ identically we get $P\ge6-3e$ on all peak rows. The second certificate `aligned` has weights $y$ signed like $s$ on those rows and zero elsewhere. It gives $\sum|y|(6-3e)>23\max A^ty$, impossible. The constant $r=-1$ is excluded by $7T>23U$ on $R$.

Otherwise write $r=\sigma\chi_{146}A_x$ with $\sigma=\pm1$ and $x\ne146$. For $c_*=\sum m_i$ the weighted bound is
$$
 23U\ge v^tc_*\ge5T-2\sigma v_x\ge5T-2U.
$$
Thus the slack is at most $b$. The support of $c_*$ lies in $C$ and $P=5-2r$ everywhere on $R$. Equivalently,
$$
 M c_*=5\mathbf1-2\sigma M_x.
$$

For $\sigma=1$ we also have $x\in C$ since $2(U-v_x)\le b$. The vector $c_*+2\mathbf1_x$ therefore solves $M_C q=5\mathbf1$. In the reduced system only 15 coordinates can be nonzero, since all other pivot expressions vanish identically modulo 1009 and $0\le q_i\le6$. In particular the size-nine pair is supported there. For its ternary multiplicities the singletons must XOR to 146 and their $F$ signs must multiply to $+1$, by expanding $Ac\equiv\chi_{146}\pmod4$ with total nine. All 9340 resulting vectors per seed violate cap 27.

For $\sigma=-1$ only six directions on seed three satisfy $23U\ge5T+2v_x$. Five yield inconsistent systems modulo 1009. For $x=73$, checking all $5^5$ free assignments with multiplicities at most four and total 23 leaves 87 possibilities. Each violates $P\ge2$ on a peak row. This excludes 23 changes.

Run `python3 -B local25.py` in this directory. The checker uses integer arithmetic and the standard library. Its transcript is in `local25.txt`.
