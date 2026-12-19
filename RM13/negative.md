# Two exclusions of quadratic parities with negative bias

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Let $T=W/8$ be integral for a Boolean Walsh transform of peak 96 on thirteen bits. Take $T=q+2p\bmod4$ with binary $q,p$. We show that $q$ cannot have negative bias and polar rank four or six. Rank two with negative bias is immediately impossible since $\Pr(q=1)=3/4$ would give a mean square at most $144-23\cdot3/4<128$.

Write $r$ for the polar rank. With negative bias, $q$ depends only on $r$ core variables $x$, and its polar form there is nonsingular. Denote the remaining variables by $z$. Write $Z=\{x:q(x)=0\}$ and $\alpha=\Pr(q=1)$. The polynomial $p(x,z)$ has degree at most four with degree-four terms only in $x$, by the integer lift argument. Thus $p_x(z)=p(x,z)$ has a cubic part independent of $x$, a quadratic part affine in $x$, and linear coefficients of degree at most two in $x$.

Put $\epsilon=2^{-r}\sum_{x\in Z}\operatorname{wt}(p_x)$ using relative weights. On $q=0$ the cap for $|T|$ is 12, reduced to 10 for $p=1$. On $q=1$ we have $X=-(-1)^pT\equiv3\pmod4$ in $[-9,11]$ and $121-X^2\ge2(11-X)$. Since $\mathbb ET^2=128$,
$$
 23\alpha+44\epsilon\le16,\qquad
 \mathbb E[1_{q=1}X]\ge 11\alpha-(16-23\alpha-44\epsilon)/2. \tag{1}
$$
Every normalized Fourier coefficient of $T$ has magnitude $1/8$.

## Rank four

Here $\alpha=5/8$ and $Z$ consists of six points. Their sum is zero, because all degree-one moments of $1+q$ vanish on four variables. They affinely span the core space, since each nonconstant character sums to $\pm2$ on $Z$ by the quadratic bias formula and thus a hyperplane contains at most four of them. Their total slice weight is at most $16\epsilon\le13/22$. The cubic part of $p_x$ vanishes since otherwise all six weights are at least $1/8$. Each nonzero slice therefore weighs at least $1/4$, leaving at most two such slices.

The polar matrices of the $p_x$ are affine in $x$, so their sum on the six points vanishes. If any is nonzero, exactly two are nonzero and equal. Their common rank is two, since rank four would cost at least $2\cdot3/8>13/22$. By affine spanning, every polar matrix on the full core is either zero or this same matrix. For each $x$, the sign $(-1)^{p_x}$ therefore has normalized Fourier $\ell^1$ norm at most two. Every Fourier coefficient of $T(x,\cdot)$ has magnitude at most $2^4/8=2$ by summing over the sixteen core frequencies. This gives $\mathbb E[1_{q=1}X]\le4\alpha$, whereas (1) gives at least $97/16$.

## Rank six

Here $\alpha=9/16$, $|Z|=28$, and $64\epsilon\le49/11$. We prove that on $q=1$ the signs $(-1)^{p_x}$ together use at most sixteen distinct frequencies in the $z$ variables. Consequently $1_{q=1}(-1)^p$ uses at most $16\cdot64$ frequencies in all. Cauchy–Schwarz gives
$$
 \mathbb E[1_{q=1}X]\le\sqrt{16\cdot64\alpha}/8=3,
$$
contradicting the lower bound $149/32$ in (1).

We use two observations on $Z$.

* A nonzero affine bit takes value one on at least twelve points of $Z$, by the rank-six bias formula. An affine subspace of codimension two contains at most ten points of $Z$. Indeed its indicator is the sum of four signed characters divided by four, and the nonconstant Fourier coefficients of $1_Z$ have magnitude $1/16$.
* If $h$ has degree at most two on the core, the support of $h|_Z$ has even size and sum zero, since $(1+q)h$ times any affine function has degree at most five. Moreover $h|_Z=0$ implies $h=0$ or $q$. Otherwise the bias formula gives $\Pr(q=0,h=1)\ge(1-1/8-1/2-1/4)/4>0$, since the polar ranks of $h$ and $h+q$ sum to at least six. If either rank is zero, its nonconstant affine bit has bias zero, and a constant one has bias $-1$.

In particular, for any vector $\ell(x)$ of quadratic or lower-degree polynomials, suppose its restriction to $Z$ is supported on at most $k$ points. The dimension of the space spanned by its coordinate functions on $Z$ is at most four for $k\le8$, at most one for $k\le5$, and zero for $k\le3$. For a nonempty union of $s\le k$ support points, the zero moment conditions have rank at least $1+\lceil\log_2 s\rceil$ by affine spanning of these points in their own affine hull. Subtract this from $s$ to obtain the stated bounds. If the dimension is $d$, then $\ell(x)$ on $q=1$ takes at most $2^d$ values. Indeed every linear relation on $Z$ lifts to either zero or $q$, so the values on $q=1$ lie in a single translate of the span of the values on $Z$.

**Nonzero cubic part.** Some $p_x$ with $x\in Z$ has relative weight at most $49/(11\cdot28)<3/16$. By the low-weight polynomial lemma in [the neighborhood proof](nearby.md), its support is a codimension-three flat, so this slice is a product of three independent affine bits. Choose $z$ coordinates so the common cubic part is $z_1z_2z_3$. If any quadratic coefficient involving a further $z$ variable is nonzero, its affine dependence on $x$ makes it nonzero on at least twelve points of $Z$. Each such slice has weight at least $1/4$, because differentiating in that further variable gives a nonconstant affine bit. The remaining slices weigh at least $1/8$ apiece. This would cost $12/4+16/8>49/11$. Thus further variables occur only linearly with coefficient vector $\ell(x)$. Each slice where this vector is nonzero weighs $1/2$ instead of at least $1/8$, allowing at most two such points of $Z$. The second observation implies $\ell$ is constant on $q=1$. This gives at most eight frequencies.

**Zero cubic part.** Let $B(x)$ be the polar matrix of $p_x$. If $B$ vanishes identically, the linear coefficient vector is nonzero on at most eight points of $Z$, since each such slice weighs $1/2$. The second observation gives at most sixteen frequencies. Otherwise $B$ vanishes on at least eleven points of $Z$, since eighteen nonzero slices would cost at least $18/4>49/11$. By the first observation its zero set, an affine subspace, must be a hyperplane. Thus $B$ takes a single nonzero matrix value on at least twelve points of $Z$. Its rank must be two, since $12\cdot3/8>49/11$. Choose $z$ coordinates so this matrix corresponds to $z_1 z_2$. The other variables occur only linearly with vector $\ell(x)$. At least twelve slices cost $1/4$ each, and each occurrence of $\ell\ne0$ costs at least a further $1/4$, allowing at most five points of $Z$ with $\ell\ne0$. Thus at most two values of $\ell$ occur on $q=1$, giving at most eight frequencies. This completes the proof.
