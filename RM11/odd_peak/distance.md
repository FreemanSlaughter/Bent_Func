# A Hamming neighborhood of the 996 witness

We certify a finite obstruction to improving the lower bound by modifying the nine-variable sign from [Kavut and Yücel, §3.1](https://arxiv.org/abs/0808.0684) tensored with the two-bit bent sign. Let $F(x)$ be this nine-bit seed, specified explicitly in `distance.py`, and set $G(x,y)=F(x)(-1)^{y_1y_2}$, where $y$ ranges over two bits. The sign $G$ has nonlinearity 996.

**Local bound.** The number of truth-table entries that must be changed in $G$ to reach a given nonlinearity satisfies the following lower bounds.

| Nonlinearity reached | Peak | Minimum required changes |
|---:|---:|---:|
| 997 | 54 | 19 |
| 998 | 52 | 22 |
| 999 | 50 | 41 |
| 1000 | 48 | 52 |

The same bounds apply to any image of $G$ under an invertible affine substitution and multiplication by an affine sign, since these preserve nonlinearity and Hamming distances. These statements do not exclude better functions beyond the certified neighborhoods.

## A weighted bound

Put $A_{ux}=F(x)(-1)^{u\cdot x}$, $s_u=\sum_x A_{ux}$. Let $m_y(x)$ be the binary indicator of changes in layer $y$, with total size $d$. Since the parity of the nonlinearity equals that of the weight and the initial weight is even, $d$ has the parity of the target nonlinearity.

For targets 1000 and 998 use the actual modified sign and set $B=48$ and 52, respectively. For target 999, the preceding odd-candidate argument shows that after adding or subtracting twice a point mass the spectrum is bounded by $B=48$. For target 997 the normalized spectrum satisfies $-54\le W\le50$ and $W\equiv2\pmod8$. Thus $W+2$ has peak at most 52, even if the corresponding correction at zero is not a Boolean flip. Undoing normalization preserves this description. In the odd cases, therefore, adjust one entry of $m_y(x)$ by $\tau=\pm1$ at some $(x_0,y_0)$, allowing a signed count. In the even cases set $\tau=0$. Write $m'_y$ for the adjusted counts.

Define $R_y=s-2A m'_y$. The four spectral values at fixed $u$, up to signs and order, are
$$
 L_j(u)=\sum_y R_y(u)-2R_j(u),\qquad j\in\mathbb F_2^2.
$$
After multiplication by $(-1)^{v_1v_2}$ at frequency $v$, the four coefficients $(-1)^{v_1v_2+y_1y_2+v\cdot y}$ have one negative entry, in a different position for each $v$. Thus $|L_j(u)|\le B$.

Choose any integer vector $z$ of length 512 and define
$$
 v=A^t z,\quad U=\max_x v_x,\quad M=\max_x |v_x|,\quad
 D=2\sum_u s_u z_u-B\sum_u|z_u|.
$$
The mean of the four $L_j$ equals $2s-A\sum_y m'_y$. Taking the inner product with $z$ gives
$$
 D\le\sum_{x,y}m_y(x)v_x+\tau v_{x_0}\le dU+|\tau|M.
$$
We used linear programming to choose the weights. The proof needs only the supplied integers. Direct evaluation gives

| $B$ | $D$ | $U$ | $M$ | First even bound | First odd bound |
|---:|---:|---:|---:|---:|---:|
| 48 | 516456 | 10009 | 108255 | 52 | 41 |
| 52 | 2000000008 | 100000004 | 500000002 | 20 | 15 |

## Ruling out 15 and 20 changes

At these two distances with $B=52$, the slack $dU+|\tau|M-D$ is at most 72. It is a sum of nonnegative terms. Every actual change costs $U-v_x$, so all occur among the 89 sites $X$ with $v_x\ge U-72$. In the odd case the only possible adjustment with $\tau v_{x_0}\ge M-72$ is $x_0=146$, $\tau=-1$.

Each row also contributes the nonnegative integer
$$
 |z_u|\left(B-\operatorname{sgn}(z_u)\,\frac{1}{4}\sum_j L_j(u)\right).
$$
The mean is integral by its formula above. Hence at every one of the 114 rows $I$ with $|z_u|>72$, all four $L_j$ must equal $52\operatorname{sgn}(z_u)$. The layer values $R_y$ must then all equal $26\operatorname{sgn}(z_u)$. Since $s_u=28\operatorname{sgn}(z_u)$ on $I$, each unadjusted layer satisfies
$$
 (A m_y)_u=\operatorname{sgn}(z_u)\qquad (u\in I).
$$
In the adjusted layer the right side becomes zero because $A_{u,146}=-\operatorname{sgn}(z_u)$. Such a layer must be unchanged. To see this, the script checks the binary solutions of the homogeneous system on the same columns separately.

We relax the equations modulo 1009. Elimination on $I\times X$ gives rank 84, leaving just five free coordinates. Testing the 32 binary choices and retaining binary pivot values leaves six possibilities for each unadjusted layer, each with five changes. The adjusted layer, when present, is unchanged. Testing all $6^3$ and $6^4$ ordered choices against the actual Walsh formula, without the adjustment, gives minimum peaks 66 and 68, respectively. Both exceed the target peaks. Symmetry in the layer formula allows fixing the location of the unchanged layer.

## Ruling out 17 changes

For $B=52$ let $T=\sum |z_u|=500000002$, so $D=4T$. All nonzero weights are in $I$. At distance 17 we need $\tau v_{x_0}\ge D-17U$, again forcing $(x_0,\tau)=(146,-1)$. Label the adjusted layer 0. For $u\in I$ write $\epsilon=\operatorname{sgn}(z_u)$ and
$$
 r_0=\epsilon(A m_0)_u,\qquad r_i=\epsilon(A m_i)_u-1\quad(i=1,2,3).
$$
Since $A_{u,146}=-\epsilon$, these are exactly the four values $\epsilon(A m'_j)_u-1$. The four bounds $\epsilon L_j\le52$ give $\sum_i r_i\ge 2r_j$ for each $j$, summing over all four layers. If $R=r_1+r_2+r_3$, this implies
$$
 R\ge\max(r_0,-3r_0)\ge|r_0|.
$$
Let $l_j$ be the number of changes in layer $j$. Summing this inequality with weights $|z_u|$ gives
$$
 \sum_{u\in I}|z_u|\,|r_0|\le (17-l_0)U-3T.
$$

If $l_0$ is odd, $|r_0|\ge1$ everywhere, impossible since $17U<4T$. If $l_0\ge2$ is even, $14U<3T$ forces $l_0=2$. Now $15U-3T=54$ is below every nonzero weight, so $r_0=0$ everywhere on $I$. This would require two opposite columns of $A$ restricted to $I$. The 512 columns and their negatives are all distinct.

Thus layer zero is unchanged. The inequalities for the other three layers reduce to the triangle inequalities, forcing $r_i\ge0$ for each. Consequently $l_i U\ge T$, so every $l_i\ge5$ and one must equal five. On such a layer the slack $5U-T=18$ forces all changes into $X$ and $r_i=0$ on $I$. It must therefore be one of the six possibilities already listed. For each candidate the maximum, over frequencies, of the sum of the magnitudes of its actual transform and that of the unchanged layer is 66. This cannot exceed the full peak because $L_j+L_k$ is twice the sum of the other two layer transforms, and $L_j-L_k$ is twice a difference. Here one uses the actual unadjusted layers and the peak bound 54. This contradiction excludes distance 17.

Run `python3 -B distance.py` with `dual48.txt` and `dual52.txt` alongside. All arithmetic in the checker uses integers. The expected output is in `distance.txt`.
