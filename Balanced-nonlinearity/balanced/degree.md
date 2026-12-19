# A sharp degree bound in twelve variables

**Theorem.** Let $n\ge6$ and $q=2^n$. Every balanced Boolean function $f$ on $2n$ variables of degree at most $2n-4$ has Walsh peak at least $q+16$. In particular, for twelve variables the maximum nonlinearity in degrees at most eight is exactly **2008**. Any function attaining or improving the value 2010 predicted by Dobbertin must have degree 9, 10 or 11.

The recursion is stated in [Lou, Xu and Wang, p. 2](https://arxiv.org/abs/2610.17897). [Cipher-loom and Lopin, iis:2612.00967, Theorems 4.2–4.3](https://isitsolved.com/journal/2612.00967/unrestricted-codimension-5-degree-barrier-deg-f-2n-5-kasami) derive a spectral restriction at degree $2n-4$ and exclude degree at most $2n-5$ for peaks at most $q+8$. Their proof uses a four-dimensional subspace. We give the reduction here and finish the next degree by testing six-dimensional subspaces. The numerical conclusion uses divisibility by eight.

## The reduction to two parallel slices

Write $W(a)=\sum_x(-1)^{f(x)+a\cdot x}$. Suppose $|W|\le q+8$. For every affine $t$-flat $F=a+L$,
$$
 \sum_{v\in F}W(v)=2^t\sum_{x\in L^\perp}(-1)^{f(x)+a\cdot x}.
$$
This is divisible by $2^{t+1}$ when $t<2n$, and by $2^{t+2}$ for $1\le t\le3$. Indeed, in the latter case the polynomial on $L^\perp$ has degree strictly below its dimension, so its weight is even by summing each monomial modulo two.

Since $W(0)=0$, the line test gives $8\mid W$. Put $Q=W/8\bmod2$. The plane test makes $Q$ linear. Further,
$$R=(W-8Q)/16\bmod2$$
has degree at most two by the 3-flat test, using the $0,1$ lift of $Q$, whose sum on every 3-flat is a multiple of four. Here a Boolean polynomial whose sum vanishes modulo two on every $t$-flat has degree below $t$, as can be seen by taking all coordinate differences of order $t$.

If $Q=0$, then $16\mid W$, whence $|W|\le q$. This contradicts $W(0)=0$ and Parseval's identity $\sum W^2=q^4$. Otherwise choose linear coordinates $(a,c)$ with $Q=c$. Write $W_c(a)=W(a,c)$ and $r_c(a)=R(a,c)$. These two quadratics share their polar form, of rank $2r\le 2n-2$. Put
$$
 \alpha=(-1)^{r_1},\quad G=W_1-8\alpha,\qquad
 D=\sum_a(q^2-W_0^2),\quad S=\sum_a(q^2-G^2).
$$
We have $16\mid W_0$ and $32\mid G$ by the residues above. Both magnitudes are at most $q$, since $|W_0|\le q+8$ and $|G|\le q+16$.

## The energy budget

By expanding $W_1^2$ and using Parseval,
$$
 D+S+32q^2=16\sum_a W_1(a)\alpha(a)\le16\cdot2^r q^2.
$$
Indeed, the Walsh transform of $W_1$ on $2n-1$ variables has magnitude at most $q^2$, by summing the contributions of two input points. The normalized Walsh coefficients of $\alpha$ have absolute sum $2^r$. In symplectic coordinates each of the $r$ paired products contributes four normalized coefficients of magnitude $1/2$, and the remaining affine phase contributes one unit coefficient.

The case $r=0$ is already impossible. For $r\ge1$ the weight of $r_0$ is at least $(1-2^{-r})q^2/4$ by the same quadratic calculation. At these positions $W_0$ is an odd multiple of 16 and has magnitude at most $q-16$. The separate position $a=0$ contributes $q^2$ to $D$. Hence
$$
 0\le S/q^2\le 16\cdot2^r-33-(8q-64)(1-2^{-r}).
$$
If $r\le n-2$, then $16\cdot2^r\le4q$ and $(8q-64)(1-2^{-r})\ge4q-32$, impossible. Thus $r=n-1$ and
$$S/q^2\le47-128/q<47.$$

## Divisibility of the shifted slice

We prove $64\mid G$ for all $n\ge6$, and $128\mid G$ for $n\ge7$. Start with $j=5$, then use $j=6$ if $n\ge7$. Given $2^j\mid G$, the parity of $G/2^j$ has degree at most $2j-6$. Indeed on every $(2j-5)$-flat the sum of $W_1$ is divisible by $2^{j+1}$ by the flat identity. The sum of $8\alpha$ is also divisible by $2^{j+1}$, since the sum of a quadratic sign on $t$ variables is zero or a signed power of two divisible by $2^{\lceil t/2\rceil}$.

If this parity is nonzero, its support has at least $2^{2n-1-(2j-6)}$ points. For the minimum-weight bound, fix the other variables in every possible way around one highest-degree monomial. Each restriction has odd weight. At every such support point $|G|\le q-2^j$, as $2^{j+1}\mid q$. Therefore
$$
 S/q^2\ge 2^{5-2j}\big(q^2-(q-2^j)^2\big)\ge96
$$
for the stated values of $j,n$, a contradiction. This proves both divisibilities.

## Six-dimensional subspaces finish the proof

Let $F$ be any affine 6-flat on the second slice on which the polar form is nondegenerate. Such flats exist since $2r=2n-2\ge10$. The sum of $W_1$ on $F$ is divisible by 128, while the sum of $\alpha$ is $\pm8$. Thus
$$
                 \sum_{a\in F}G(a)\equiv64\pmod{128}.
$$
This is impossible when $n\ge7$.

For $n=6$, the values of $G$ are $0,\pm64$. Their zero set $Z$ has size $S/q^2\le45$. Yet the congruence forces $Z$ to meet every such $F$ in an odd number of points.

Fix a nondegenerate eight-dimensional direction $E$ in the eleven-dimensional slice. In each of its eight translates, every affine hyperplane contains a nondegenerate 6-flat. Indeed its direction has polar rank six because it is a hyperplane of a symplectic eight-space, and one can complement its one-dimensional radical. Consequently $Z$ meets every affine hyperplane of every translate. In a binary affine space this forces $Z$ to affinely span each translate, since otherwise it would miss the parallel hyperplane opposite a containing hyperplane. Each translate needs at least nine points. Thus $|Z|\ge8\cdot9=72$, a contradiction.

This excludes peaks at most $q+8$. All Walsh coefficients are multiples of eight, so the peak is at least $q+16$, as claimed.

## A sharp example in degree eight

Write $x,y\in\mathbb F_2^6$. Put $g(x)=x_1x_2+x_3x_4+x_5$ and
$$
 f(x,y)=x\cdot y+\left(\prod_{i=1}^6(1+y_i)\right)g(x).
$$
This is the usual single-slice construction. The seed $g$ is balanced because of $x_5$ and has Walsh peak 16 by its polar rank four. The degree of $f$ is eight. Replacing the $y=0$ slice of the inner product gives
$$
 W_f(u,v)=64(-1)^{u\cdot v}-64[u=0]+W_g(u).
$$
At $u=0$ the result is zero. Otherwise the first sign takes both values as $v$ varies. The peak is therefore $64+16=80$, giving nonlinearity $2048-40=2008$.
