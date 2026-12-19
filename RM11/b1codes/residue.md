# A small Walsh obstruction for the second transform in branch B1

Retain $F=(-1)^f$, $W_f=16s(3-4t)$ and $\mathbb E sW_f=40$ from the all-odd branch. Assume the second transform $S=\widehat s$ is divisible by 32. Put $r=S/32$ and $Q=r\bmod2$.

**Claim.** The weight of $Q$ is at least 1024. At weight 1024, if $Q$ is quadratic or lower, its polar rank must be at least six.

This applies in particular to a cubic residue sign $s$ whenever $32\mid S$. In that case $Q$ has degree at most two. Indeed the integer coefficient of degree $j$ in $S$ is divisible by $2^{j+\lceil(11-j)/3\rceil}$, since it is $(-2)^j$ times a cubic sign sum on $11-j$ bits. The latter divisibility follows by expanding products of monomial signs $1-2x^I$. Each selection of $k$ monomials contributes a multiple of $2^{k+\max(0,11-j-3k)}$. For $j\ge3$ the bound on the coefficient gives divisibility by 64.

## A support identity at equality

We have $\mathbb E r^2=2$ and $\mathbb E(Fr)=5/4$. For the integer $a=Fr$, $2a\le a^2+Q$ with equality only at $a=0,1,2$. Averaging gives $\mathbb E Q\ge1/2$. At equality, $r=F$ on $Q=1$ and $r\in\{0,2F\}$ elsewhere. In particular
$$
 (-1)^Q(r-F)=r-F,\qquad \mathbb E(-1)^Qr^2=1 .
$$

Let $H$ be the eleven-bit Walsh matrix, $N=2048$ and $K=H\operatorname{diag}((-1)^Q)H/N$. Since $Hr=64s$,
$$
 x=H(r-F)/16=s(1+4t),\qquad Kx=x,\qquad
 \langle s,Ks\rangle=N/2 .
$$
Here $s$ is exactly the pointwise sign of $x$. The last identity follows by taking the ratio of the two quadratic forms on $r$, namely $\sum(-1)^Q r^2/\sum r^2=1/2$.

## Paired blocks

Suppose $Q$ is balanced quadratic of polar rank $k$ (including $k=0$). In suitable linear coordinates $Q(z,u,v)=q(z)+u+c$ where $q$ is a nonsingular quadratic on $k$ bits, $u$ is a single bit and $v$ comprises the remaining bits. Indeed the affine part along the polar radical must be nonconstant for balance. Linear parts on the nonsingular summand may be included in $q$.

In the dual coordinates $K$ pairs the two values of the bit dual to $u$, preserving all bits dual to $v$. Its $2^k$ by $2^k$ off-diagonal blocks are normalized Walsh matrices up to signed permutations. To see this, write $\widehat{(-1)^q}(z)=2^{k/2}(-1)^{q^*(z)}$ by factoring into independent hyperbolic pairs. The block entries are $2^{-k/2}(-1)^{c+q^*(a+b)}$. Removing row and column signs leaves a nonsingular bilinear phase, hence the Walsh matrix up to a permutation.

Consequently, on each pair of blocks $Kx=x$ gives two vectors $X,Y\in\{\pm1,\pm5\}^{2^k}$ satisfying $Y=H_kX/2^{k/2}$, where $H_k$ denotes the unnormalized $k$-bit Walsh matrix. The contribution of this pair to $\langle s,Ks\rangle$ is $2L$ with
$$
 L=\langle\operatorname{sgn}Y, H_k\operatorname{sgn}X\rangle/2^{k/2}.
$$
Signed permutations preserve the relation between a vector and its sign.

## Finite test

For $k=0,2,4$ the only possibilities for $L$ are respectively $\{1\},\{4\},\{4,16\}$. Thus $L\equiv 2^k\pmod3$. Summing over pairs gives $\langle s,Ks\rangle\equiv N\pmod3$, contradicting $\langle s,Ks\rangle=N/2$. This proves the claim.

The accompanying exact checker computes the three lists. To justify exhaustiveness, multiplying $X$ by an affine sign permutes the Walsh values up to an overall sign and preserves $L$. Normalize $X$ to be positive on zero and on the coordinate units. Try every remaining sign pattern and every choice of magnitudes $1,5$. In dimension four we may skip odd negative counts since $H_4 X$ is divisible by four and $X\equiv\operatorname{sgn}X\pmod4$. A necessary sum congruence is also checked before each transform. No assumption on the degree of the two block signs is needed.

This restriction does not exclude higher polar ranks or a cubic parity $Q$. The dual convolution argument in this note concerns the case $32\mid S$ only.
