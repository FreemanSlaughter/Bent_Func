# A restriction on optimal spectra of mixed residue

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Let $W$ be a Boolean Walsh transform on 13 bits with peak 96. Its entries are divisible by four since they are congruent modulo four. Suppose $t=W/4$ has both parities. The two sets $E,O$ of even and odd entries are parallel affine hyperplanes. In coordinates $(a,b)$ with $a$ on twelve bits and $b$ the parity, write
$$t=b+2q+4p\pmod8,$$
where $q,p$ are binary. Then **the polar rank $r$ of $q|_E$ belongs to $\{0,10,12\}$**. In rank zero $q|_E$ vanishes everywhere.

## Setup

Affine changes of frequency coordinates preserve the class of Boolean Walsh transforms. Expanding a character as a product of factors $1-2a_i$ shows the integer multilinear coefficients of $W$ of degree $j<13$ are divisible by $2^{j+1}$, since the sums defining them contain $2^{13-j}$ signs. The top coefficient is divisible by $2^{13}$. Thus $t\bmod 2$ is affine and $q$ has degree at most two. The integer polynomial $u=(t-b)/2$ has degree at most three modulo four, so $p=(u-q)/2\bmod 2$ has degree at most four. Here the integer lift of a binary polynomial with monomials $m_i$ is $\sum_i m_i-2\sum_{i<j}m_i m_j$ modulo four. On $E$ the degree-four part of $p$ therefore uses only variables appearing in the quadratic part of $q|_E$, in any chosen coordinates. In particular it vanishes for rank two in adapted coordinates. The rank of $q|_O$ is the same $r$.

Use uniform means on each hyperplane. Every normalized Fourier coefficient of either restriction of $t$ has magnitude at most $1/2$, since it is a sum or difference of two numbers $\pm1/4$. For any sign of a quadratic polynomial of polar rank $r$ the normalized Fourier coefficients have magnitude zero or $2^{-r/2}$, with $2^r$ nonzero. This follows by squaring the character sums and summing first along each difference, leaving only directions in the polar radical. In particular $\beta=\mathbb E_E(-1)^q$ is $0$ or $\pm 2^{-r/2}$.

Put $D_E=576-\mathbb E_E t^2$ and $D_O=529-\mathbb E_O t^2$. Parseval gives $D_E+D_O=81$. On $O$ we have $Z=-(-1)^q t\in[-21,23]$, so $Z^2\le483+2Z$ and
$$D_O\ge46-2^{r/2}.$$
On $E$ write $\alpha=(1-\beta)/2$, $\epsilon=\Pr_E(q=0,p=1)$. When $q=0,p=1$ the magnitude is at most 20. When $q=1$ we have $s=-(-1)^p t\equiv6\bmod8$ in $[-18,22]$, so $22^2-s^2\ge4(22-s)$. Consequently
$$
 176\epsilon+4(22\alpha-\mathbb E_E[1_{q=1}s])\le B=2^{r/2}-11+46\beta.
$$
Both terms on the left are nonnegative. In rank zero this forces $\beta=1$.

## Ranks four through eight

Write $q|_E$ as a function of $d=r$ coordinates if $\beta\ne0$, or $d=r+1$ otherwise, with its quadratic part using just the first $r$. Let $z$ range over the complementary space. For every direction $v$ in this space $h=D_v p$ on $E$ is quadratic by the degree-four observation above. Then
$$
 \Pr_E(q=0,h=1)\le 2\epsilon\le B/88.
$$
If $h$ is neither zero nor $q$, the probability is at least $(1+\beta-1/2-2^{1-r/2})/4$. Indeed, in the bias formula $(1+\beta-\beta_h-\beta_{h+q})/4$, either a constant one has bias $-1$, a nonconstant affine has bias zero, or the two positive even polar ranks sum to at least $r$. In the last case their bias sum is at most $1/2+2^{1-r/2}$ by convexity.

The table lists all rows with $B\ge0$. In each row the lower bound exceeds $B/88$. Thus each $D_v p$ is zero or $q$. The identity $D_{v+w}p=D_vp+D_wp(\cdot+v)$ implies the multiplier of $q$ is linear in $v$. Hence $1_{q=1}(-1)^p$ has only one frequency on the complementary space and at most $2^d$ frequencies in total. Cauchy–Schwarz and the Fourier bound for $t$ give
$$
 22\alpha-B/4\le\mathbb E_E[1_{q=1}s]\le\sqrt{2^d\alpha}/2.
$$
These bounds are incompatible in each row.

| $r$ | $\beta$ | $d$ | $B$ |
|---:|---:|---:|---:|
|4|1/4|4|4.5|
|6|1/8|6|2.75|
|8|1/16|8|7.875|
|8|0|9|5|
|8|−1/16|8|2.125|

## Rank two

Only $\beta=1/2$ survives, with $B=14$. Take $q|_E=xy$, leaving ten coordinates $z$. The three slices of $p$ where $xy=0$ have total relative weight $4\epsilon\le 56/176<3/8$. Each nonzero slice weighs at least $1/8$ since the degree is at most three. At least one slice is zero, so the others have degree at most two by differencing in $x,y$. Thus at most one is nonzero. If a nonzero slice occurs, the quadratic bias formula forces weight $1/4$ and polar rank two. The $11$ slice equals the sum of these three up to an affine function, so its sign uses at most four frequencies in $z$. In all there are at most sixteen frequencies of $1_{q=1}(-1)^p$, giving by Cauchy–Schwarz
$$
 2=22/4-14/4\le\mathbb E_E[1_{q=1}s]\le\sqrt{16/4}/2=1.
$$
This finishes the rank restriction.
