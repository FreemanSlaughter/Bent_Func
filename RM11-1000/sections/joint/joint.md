# Seven sparse sets at the endpoint of B2

Suppose the Walsh spectrum $W$ of an eleven-bit Boolean sign is divisible by 16 and bounded in magnitude by 48. Assume the even positions of $P=W/16$ form the eight-flat $t=0$ on three plus eight frequency bits $(t,z)$, and the total number of marks $|P|=1$ is 63. The [36-point bound](https://github.com/FreemanSlaughter/Bent_Func/blob/d713af1a5fa340a3f176a5c37f8e11a4c71b4656/RM11-third/implications.md) then gives nine marks on every nonzero slice. These arguments impose simultaneous conditions on the seven marked slices. They do not exclude the endpoint.

## A normal form and 35 histograms

Use the [slice identities](https://github.com/FreemanSlaughter/Bent_Func/blob/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next/branches/rows.md) with unnormalized eight-bit transforms. For $t\ne0$ write
$$
 P_t=3s_t-4h_t,\qquad h_t=s_t[|P_t|=1],\qquad d_t=\widehat h_t.
$$
On all eight slices let $X_t$ be half the three-bit input transform, so $\widehat X_t=8P_t$. The $X_t$ have common parity $Y$, with $A=\operatorname{wt}(Y)\le190$ and $A\equiv2\pmod4$ by the energy of $X_0$. For each nonzero $t$ we have
$$
 X_t\equiv d_t\pmod3,\qquad
 \sum X_t^2=558,\quad \sum X_td_t=-72,\quad \sum d_t^2=2304.
$$

For nonzero $c$ let $I_c=\{t:c\cdot t=1\}$. Let $v$ be such that a section $I_c$ has odd residue precisely when $c\cdot v=1$, allowing $v=0$. Normalize $d_t\equiv\eta_t=(-1)^{[t=v]}\bmod4$ as in the cited proof. The same normalization works here since each $d_t$ is odd and the product of the four residue signs over $I_c$ is $(-1)^{c\cdot v}$. In particular the nine marked positions within each slice have binary sum zero, by comparing $d_t$ at the origin and the units. The normalized marks $\eta_th_t$ have an even number of negative entries.

Put $e_t=\eta_th_t(0)$ and $p_t=\eta_tP_t(0)$. Each normalized $\eta_td_t$ has one of **35** histograms on $(-7,-3,1,5,9)$ before further tests. The program `shapes.py` chooses a basis of size $r$ from the nine points and takes them to the coordinate units. Since their sum is zero, their affine and linear spans coincide, and $4\le r\le8$. Enumerate all remaining points in the span subject to their prescribed sum. A character modulation can make all basis signs positive, preserving the histogram, $e_t$ and even sign parity. Thus it suffices to enumerate even numbers of negative signs on the other points. Each character of the span occurs $2^{8-r}$ times. The file `shapes.txt` lists the results by $r,e_t$. For instance rank eight forces the single histogram $(9,84,126,36,1)$.

The numbers of distinct histograms for a given span dimension and given $e_t$ are listed below. A histogram may occur at multiple dimensions.

| Dimension | $e_t=-1$ | $e_t=0$ | $e_t=1$ |
|---:|---:|---:|---:|
| 4 | 3 | 3 | 4 |
| 5 | 3 | 7 | 4 |
| 6 | 3 | 8 | 4 |
| 7 | 1 | 4 | 1 |
| 8 | 0 | 1 | 0 |

## A common weight bound

Let $j_t$ count occurrences of $-7$ and let $n_t$ count the positions with $|X_t|\ge3$. Then
$$
 q_t=\#\{x:3\nmid d_t(x)\}=144+48e_t+3j_t,\qquad
 n_t=A/4-3/2-16e_t-j_t .
$$
For the first identity sum $[3\nmid w]=(-w^2+6w+27)/32+3[w=-7]$ over $w=\eta_t d_t(x)$ and use $\sum w=256e_t$. The checker also verifies the identity on all histograms. The second follows from $4q_t=558+3A-12n_t$ by the slice counting identity.

Put $C=\sum_{t\ne0}(16e_t+j_t)$. Then
$$
 5A\ge8C-106,\qquad 7A\le4C+1066 .
$$
Indeed each row has at most one magnitude at least three, and every odd row has exactly one three. The zero slice can account for at most $(190-A)/8$ of these by its energy. Thus
$$
 A-(190-A)/8\le \sum_{t\ne0}n_t=7A/4-21/2-C\le256 .
$$
For example, if all seven marked spans have dimension eight then $C=63$ and $82\le A\le186$ after using the residue modulo four.

Write $u=(-1)^Y$ and introduce integer vectors
$$
 L_t=\eta_t(2X_t+d_t)/3,\qquad B_t=(1+uL_t)/4.
$$
Indeed $L_t$ is integral by the residue modulo three and satisfies $L_t\equiv-u\pmod4$. It is odd, of magnitude at most five by $|X_t|\le4$, $|d_t|\le9$, so $B_t$ takes values $0,1,-1$. Now
$$
 \widehat L_t=16\eta_t(s_t+4h_t),\qquad
 \sum L_t^2=472,\qquad
 |S_t|+2f_t=27
$$
where $S_t=\operatorname{supp} B_t$ and $f_t$ counts its negative entries. In fact $L_t^2=1+8[B_t=1]+24[B_t=-1]$.

Put $\gamma_t=(16e_t+p_t)/3$, which is $5e_t$ for nonzero $e_t$ and $\pm1$ otherwise. Taking the sum of $uB_t$ gives
$$
 D_t=64-A/2+4\gamma_t,\qquad |D_t|\le27-2f_t.
$$
Thus $A\ge34$. Moreover $A<66$ forces $e_t=-1$ on all seven slices, while $A>142$ forbids even one such slice. At $A=34$ every $S_t$ has size 27 and is disjoint from the support of $Y$.

## Incidences and collisions

Define $a_t=(\eta_t d_t-1)/4\bmod2$ and
$$
 g(x)=\sum_{t\ne0}a_t(x)t,\qquad b(x)=\sum_{t:x\in S_t}t
$$
over the binary field. The components of $g$ are quadratic by character expansion of $d_t$. We have
$$
 b=g+vY .
$$
Indeed $4B_t=u(u+L_t)$, so modulo two one can compute $B_t$ from $(3u+2\eta_t X_t+\eta_td_t)/4$. Sum this over $I_c$. The constant term $3u+1$ contributes zero modulo two and $\sum_{I_c}X_t$ is divisible by four since it equals twice a difference of input signs. The sign correction at $t=v$ then contributes $(c\cdot v)Y$.

For any even section, $c\cdot v=0$, the weight $w_c$ of $c\cdot g$ is 64 or 96, respectively for rank four or six of the ten-bit parity quadratic. Indeed that quadratic is $[j=0]+c\cdot g$ on two plus eight bits, of weight $256+2w_c$, and the earlier projection bound excludes rank two. The weight is at most $\sum\theta^2=472$ by Parseval with $\widehat\theta=16(s+4h)$, excluding ranks at least eight, which require at least 480. Put $r_c(x)=\#\{t\in I_c:x\in S_t\}$. Taking symmetric differences and comparing weights gives the exact constraint
$$
 \sum_{t\in I_c} f_t+\sum_x \lfloor r_c(x)/2\rfloor=(108-w_c)/2.
$$
In particular a rank-six section allows at most six such collisions and negative entries combined.

In every section let $m_c(x)$ be the number of negative $B_t(x)$ among its four indices. This is at most one. Indeed a negative entry requires $|L_t|=5$, hence $|X_t|\ge3$ by $|d_t|\le9$. The row bound applies. In an even section there is a further restriction
$$
 \#\{x:(r_c(x),m_c(x))\in\{(3,1),(4,0)\}\}\le
 \begin{cases}2&\text{at rank four},\\1&\text{at rank six}.\end{cases}
$$
To prove this, take the two-bit Walsh transform $H$ in affine coordinates on $I_c$. The ten-bit vector $\theta$ with transform $16(s+4h)$ equals $HL/4$ since $\eta=1$ on this section. Thus $\theta(j,x)=u(x)((HB)(j,x)-[j=0])$. At $j=0$ the magnitude is $|r_c-2m_c-1|$, giving a three only at $(4,0)$. At the other three indices the sum uses two plus and two minus signs. It can attain magnitude three only at $(3,1)$, then exactly once since the unique negative must be paired with the vacant slot. All magnitudes are at most three. The [rank-four bound](../four/four.md) gives at most two threes. At [rank six](../six/six.md) at least four units of squared cost on the even sites use at least 16 of the 24 excess energy, leaving room for at most one three.

## A graph on the seven slices

There is a further parity restriction across **all seven** sets. The parity of the size of $S_t\cap\{Y=1\}$ is independent of $t$. Indeed the signed sum of $B_t$ there is $(27-4f_t-D_t)/2$. Also $S_t$ have identical binary moments through degree two, because
$$
 \widehat{uB_t}=\widehat u/4+4\eta_t(s_t+4h_t)
$$
is independent of $t$ modulo eight. Taking multilinear coefficients on any $k$-set of coordinates for $k\le2$ yields $(-2)^k$ times a signed sum, whose parity after removing the factor agrees across the slices. Consequently $\sum_{x\in S_t}b(x)$ is a fixed vector $s$ since $g$ is quadratic and the remaining term is $vY$.

On the seven nonzero three-bit labels join $i,j$ when $|S_i\cap S_j|$ is odd. Since each $|S_i|$ is odd, the binary sum of neighbors of $i$ is exactly $s+i$. The checker tries all choices of edges to later vertices satisfying the required sum at each vertex. Up to linear change of labels it suffices to try $s=0,1$. There must be at least **nine edges for $s=0$ or three otherwise**.

In the all-even case $v=0$ write $k$ for the number of rank-four sections. Counting $x$ with $b(x)\ne0$ by the seven nonzero linear forms gives $168-8k$. Thus
$$
 2\sum_t f_t+\sum_x\left(\#\{t:x\in S_t\}-[b(x)\ne0]\right)=21+8k.
$$

## The four odd sections when $v\ne0$

Write $\lambda_c=(-1)^{c\cdot g}$. On an odd section put $H$ for the two-bit Walsh transform in affine coordinates on $I_c$. The auxiliary sign $\chi$ in the [odd-section theorem](../odd/odd.md) is
$$
 \chi(j,x)=(H\eta)(j)\lambda_c(x)/2.
$$
Indeed $\chi$ represents $(Hd)(j,x)/2$ modulo four, and $H\eta$ has entries $\pm2$ since exactly one $\eta_t$ is negative. The correction after dividing by two is $2c\cdot g(x)$ modulo four. The first factor is a nonsingular quadratic on two bits. Since $\chi$ has rank ten, **each of the four $\lambda_c$ is bent** on eight bits. Write $\beta_c=\widehat\lambda_c/16$. Transforming both factors gives
$$
 \chi^*(t,z)=\eta_t\beta_c(z).
$$

For $N_t=\#\{x:g(x)=t\}$ and $k$ the number of rank-four sections among the three even ones, this implies
$$
 N_0+N_v=112+16k,\qquad
 N_t-N_{t+v}=4\sum_{c\cdot v=1}(-1)^{c\cdot t}\beta_c(0).
$$
Indeed Fourier inversion of the counts uses $\sum\lambda_c=16\beta_c(0)$ in the odd cases and $128$ or $64$ in the even cases. Across the four pairs $\{t,t+v\}$, the absolute differences are therefore either $8,8,8,8$ or $16,0,0,0$ in some order, by the two-bit transform of a sign vector.

There is also a restriction on **triple intersections**. Let $p_c$ count the marks of the section where $s_t=\eta_t\beta_c$. Then
$$
 p_c+\#\{x:r_c(x)=3\}+\sum_{x:r_c(x)\ {\rm even}}m_c(x)\le9 .
$$
To see this, let $T_c$ count the entries $y\in\{-11,-15,17\}$ in the odd-section theorem. That theorem gives $p_c+T_c\le9$ and $288-4p_c-8T_c$ agreements between $s$ and $\chi^*$ on the entire section. Parseval now gives
$$
 \sum_{t\in I_c}\sum_x \lambda_c L_t
 =\sum_{t\in I_c}\sum_z\eta_t\beta_c(s_t+4h_t)
 =-592-16T_c .
$$
On the other hand $L_t=u(4B_t-1)$ and $u\lambda_c=(-1)^{r_c}$, so the same sum is
$$
 4\sum_x(-1)^{r_c(x)}(r_c(x)-2m_c(x)-1).
$$
Omitting the sign gives $-592-16\sum_xm_c(x)$ by $|S_t|+2f_t=27$. Restoring it adds $16\sum_{r_c\ {\rm odd}}m_c-16\#\{x:r_c=3\}$. Equating the formulas proves the claim.
