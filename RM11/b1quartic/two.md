# Two-dimensional affine behaviour in branch B1

Retain the notation of the coset obstruction. If $f$ is affine on all cosets of a two-space in B1, write $F(x,y)=(-1)^{x\cdot\pi(y)}h(y)$ with $x$ on two bits and $y$ on nine. Each of the four signed fibres $\sigma=h[\pi=a]$ on nine bits has transform $Z=W(a,\cdot)/4$ of magnitude four or twelve. The four sizes $k=|\operatorname{supp}\sigma|$ are even by parity and sum to 512.

**Claim.** Every fibre size is in $[104,136]$. Each fibre of size at least 128 has a special cubic phase $s=(-1)^{(Z+4)/8}$. Either $32\mid\widehat s$ or $k=128$ and the fibre lies in an affine hyperplane.

## Three congruence cases

Write $Z=4s(3-4t)$ with $t=[|Z|=4]$. The bit $(Z+4)/8\bmod2$ has degree at most three by character expansion. Thus $S=\widehat s$ has its degree-$j$ integer multilinear coefficients divisible by $2^{j+\lceil(9-j)/3\rceil}$. Indeed expanding the characters reduces this to the divisibility of a cubic sign sum on $9-j$ bits. Each term obtained from $l$ chosen factors in the sign expansion has a factor $2^{l+\max(0,9-j-3l)}$. In particular $S/8$ is affine modulo four with even nonconstant coefficients. By Parseval $\mathbb E Z^2=k$ and $\Pr(t=1)=(144-k)/128$. Hence
$$
 \sum S^2=512^2,\qquad \sum S\sigma=512(k/8-6).
$$
Assume $k\ge128$.

**Odd $S/8$.** Multiply $S,\sigma$ by a common affine sign to arrange $r=S/8\equiv1\pmod4$ everywhere. This translates and possibly negates $s,Z$ together. For $\sigma=0,1,-1$ use respectively the consecutive pairs $(-3,1),(1,5),(-7,-3)$ in that residue class. The resulting three inequalities are
$$
 r^2\ge(8\sigma-2)r+3+8\sigma-16\sigma^2.
$$
Since $\sum r=64s(0)$ and $\sum\sigma=Z(0)=4s(0)(3-4t(0))$, we have
$$
 -2\sum r+8\sum\sigma=-32s(0)(1+4t(0))\ge-160.
$$ Consequently
$$4096=\sum r^2\ge 48k-1696>4096,$$
a contradiction.

**Nonzero parity of $S/16$.** Otherwise $A=S/16$ is integral with affine parity, and
$$
 \sum(A-2\sigma)^2=1792-12k\le256.
$$
If the parity is nonzero, its weight is at least 256, forcing $k=128$. The residual $A-2\sigma$ vanishes off the affine hyperplane where $A$ is odd. Its transform $32s-2Z=8s(1+4t)$ therefore changes by a fixed sign upon translation by the normal vector. The same is true of $s$ and $Z$, since the transform determines both $s$ and $t$ pointwise. Thus $\sigma$ itself vanishes off that hyperplane.

**Divisibility by 32.** Finally suppose $B=S/32$ is integral. Then
$$
 \sum(B-\sigma)^2=448-3k,\qquad
 \sum(B-2\sigma)^2=640-4k.
$$
For $w=\operatorname{wt}(B\bmod2)$ the left sides are at least $k-w$ and $w$, respectively, by parity. Hence
$$
 4k-448\le w\le640-4k,
$$
giving $k\le136$. The other three fibres thus have total size at most $408$, proving the lower bound $104$ for every fibre.

At $k=136$, equality forces $w=96$. The odd positions of $B$ form a subset of the fibre. On those positions $B=\sigma$ and elsewhere $B=2\sigma$. Thus the signed fibre splits into disjoint parts $2\sigma-B$ and $B-\sigma$ of sizes 96 and 40. Their transforms are $8s(1-4t)$ and $4s(1+4t)$ respectively. This argument gives necessary conditions only.

## A single 136-point fibre exists

We give an explicit nine-bit signed fibre achieving the upper bound in isolation. A solution to the original problem in this class would require **four** signed fibres whose supports partition the cube.

Take $a,y$ on four bits each, $z$ on one bit. With coordinates numbered from one write
$$
 Q(a)=a_1a_2+a_3a_4,\qquad
 \pi(y)=(y_1y_2,y_3y_4,y_1y_3,y_2y_4),\qquad h(y)=y_1y_4.
$$
Define the prospective transform
$$
 Z(a,y,z)=4(-1)^{Q(a+\pi(y))+h(y)}(3-4[a=\pi(y)]).
$$
It is independent of $z$. The inverse transform therefore vanishes whenever the coordinate dual to $z$ is one. On the opposite half, first sum over $a$. Since the Walsh transform of $(-1)^Q$ is $4(-1)^Q$, the inverse on this half is
$$
 \sigma(r,x,0)=\frac{3(-1)^{Q(r)}-1}{16}\,W_{h+r\cdot\pi}(x).
$$
The polar matrix of $h+r\cdot\pi$ has upper triangle $(r_1,r_3,1,0,r_4,r_2)$ in lexicographic order. Its determinant is $Q(r)^2$. Thus at the six positions with $Q(r)=1$ the rank is four and the Walsh magnitude is four. At the ten positions with $Q(r)=0$ the matrix is nonzero of rank two, so its Walsh spectrum has magnitude eight on four positions and vanishes elsewhere. In both cases $\sigma$ takes values only in $\{0,\pm1\}$. Its support has size $6\cdot16+10\cdot4=136$.

The supplied script recomputes the inverse transform on all 512 points.
