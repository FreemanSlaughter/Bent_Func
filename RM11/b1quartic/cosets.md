# Affine restrictions of an extremal function and its Walsh phase

Use the unnormalized binary Walsh transform. Let $F=(-1)^f$ on eleven bits and $W=\widehat F$. Assume $|W|\le48$, $16\mid W$ and either

- **B1.** Every $W/16$ is odd, or
- **B2.** The positions with even $W/16$ are exactly an affine eight-flat $E$.

Put $E=\varnothing$ in B1. Write $K$ for the count of magnitude 16. Parseval gives $K=256$ in B1 and $2K+\#\{W=0\}=192$ in B2. Define
$$
  s=(-1)^p,\qquad p=(W+16[\omega\notin E])/32\bmod2.
$$
This bit has degree at most four. The indicator of the complement of $E$ is a polynomial of degree at most three in suitable binary coordinates. In the integer expansion of $W$, coefficients of degree at least five are divisible by 64, by expanding each character as a product of factors $1-2\omega_i$ and summing over the free input bits. Pointwise divisibility by 32 suffices for coefficientwise divisibility by integer inclusion-exclusion.

**Claim.** No three-dimensional subspace has $f$ affine on all its cosets. No five-dimensional subspace has $p$ affine on all its cosets. The second conclusion in B2 also holds if $p$ is changed on $E$ by any affine bit.

## The original function

If $f$ were affine on all cosets of a three-space, write
$$
 F(x,y)=(-1)^{x\cdot\pi(y)}h(y),\qquad
 W(a,b)=8Z_a(b),\qquad Z_a=\widehat{\sigma_a},\quad
 \sigma_a=h\,[\pi=a]
$$
with $x$ on three bits, $y$ on eight, and $h$ a sign. A change of input basis only changes the dual basis. Put $k_a=|\operatorname{supp}\sigma_a|$, so $\sum_a k_a=256$. Each $Z_a$ is even with magnitude at most six. Thus $k_a$ is even by parity and $k_a\le36$ by Parseval. Equality would require $|Z_a|=6$ everywhere, which would make every entry of $256\sigma_a$ divisible by three by Walsh inversion. Hence $k_a\le34$.

The parity of $Z_a/2$ is affine in $b$ by character expansion, since $\sigma_a$ is integral. Consequently any block at fixed $a$ meeting $E$ uses at least 128 points of $E$. There are at most two such blocks.

In a block avoiding $E$, omit $a$ from the notation. We have $Z\in\{\pm2,\pm6\}$ and $q=(Z+2)/4\bmod2$ is quadratic by the same expansion. The sign $u=(-1)^q$ satisfies $uZ=6$ at magnitude six and $uZ=-2$ at magnitude two. Parseval gives $\Pr(|Z|=2)=(36-k)/32$. Thus
$$
 k/4-3=\mathbb E uZ=\mathbb E\sigma\widehat u
 \le \min(2^r,k/2^r)\le 34/8,
$$
where $2r$ is the polar rank of $q$. The quadratic spectrum has $2^{2r}$ nonzero entries of magnitude $256/2^r$. Use the first bound for $r\le2$ and the second otherwise. It follows that $k\le29$, hence $k\le28$ by parity. This contradicts $256=\sum k_a\le6\cdot28+2\cdot34=236$.

## The phase

Suppose instead that the phase has the form $s(x,y)=(-1)^{x\cdot\pi(y)}h(y)$ with $x$ on five bits and $y$ on six. Here $x,y$ are frequency coordinates. For every $y$, put
$$
 \delta_y=3-\mathbb E_x\,s(x,y)W(x,y)/16.
$$
The summands $3-sW/16$ are nonnegative. In B1, $\sum_y\delta_y=4K/32=32$. In B2, on $E$ we have $sW=-W$ before the optional change of phase. For any affine bit $L$ on $E$,
$$
 \left|\sum_{\omega\in E}(-1)^{L(\omega)}W(\omega)\right|\le2048
$$
since expanding $W$ selects eight input signs with factor 256. Therefore even with the optional change
$$
 \sum_y\delta_y\le K/8+24+4\le40.
$$

Fix $a$ and put $Y=\pi^{-1}(a)$, $k=|Y|$. Summing in $x$ first gives
$$
 \sum_{y\in Y}\delta_y
 =3k-\frac1{16}\sum_b F(a,b)\sum_{y\in Y} h(y)(-1)^{b\cdot y}
 \ge 3k-4\mathbb E_b\left|\sum_{y\in Y}h(y)(-1)^{b\cdot y}\right|.
$$
For $k=2,3$ the mean absolute value is $1,3/2$, respectively, by factoring out one signed character. The remaining one or two characters are independent. For $k\ge4$ the mean is at most $\sqrt k$ by orthogonality. Thus for each nonempty fibre
$$
 \sum_{y\in Y}\delta_y\ge \tfrac43(k-1).
$$
For $k=1$ use nonnegativity. For $k\ge4$ use $5k+4-12\sqrt k=(\sqrt k-2)(5\sqrt k-2)\ge0$. Summing over at most 32 nonempty fibres gives $\sum_y\delta_y\ge128/3>40$, impossible.
