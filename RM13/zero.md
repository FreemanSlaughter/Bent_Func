# Two exclusions for spectra with an affine parity bit

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Let $W$ be a 13-variable Boolean Walsh transform of peak 96. We exclude both of the following cases.

1. In [the mixed-residue notation](mixed.md), the polar rank is zero.
2. All entries of $W$ are divisible by eight and $W/8\bmod2$ is nonconstant affine.

In case 1 take $E,O$ as in the mixed-residue argument. There $W/4$ is divisible by four on $E$. On $O$ its second bit is affine. Multiply $W$ by an affine sign so that $W/4\equiv-1\pmod4$ on $O$. This is a translation of the input and a possible global sign change. In case 2 let $E,O$ be the two hyperplanes where $W/8$ is even and odd respectively.

## Common estimates

Use coordinates $(a,b)$ with $a$ on twelve bits and $b=0,1$ on $E,O$ respectively. Put $t=W/4$ and let $\lambda=1$ in case 1 or $0$ in case 2. Then $t|_E$ is divisible by four, and on $O$ we have $t-\lambda\equiv2\pmod4$, $|t-\lambda|\le22$. Every normalized Fourier coefficient of $t$ on either hyperplane is zero or $\pm1/2$, being a sum or difference of two numbers $\pm1/4$. In particular,
$$
 \mathbb E_O t^2\le484
$$
in case 2 directly and in case 1 by expanding $\mathbb E_O(t-1)^2\le484$ and using $\mathbb E_O t\le1/2$. Write
$$
 P=(t|_E/4)\bmod2,\quad u=(t|_O-\lambda+2)/4,\quad
 Q=u\bmod2,\quad X=(-1)^Q(t|_O-\lambda)/2.
$$
Then $-9\le X\le11$ and $X\equiv3\pmod4$. Put
$$
 R=\mathbb E_O(484-(t-\lambda)^2),\qquad D=576-\mathbb E_E t^2 .
$$
Parseval gives $D+R=36-\lambda^2+2\lambda\mathbb E_Ot\le36$. Also $D\ge176\Pr_E(P=1)$. Since $R=4\mathbb E_O[(11-X)(11+X)]$,
$$
 \mathbb E_O[(-1)^Q(t-\lambda)]\ge22-R/4. \tag{1}
$$
For the bit $C=1+\lfloor u/2\rfloor\bmod2$, the values $u\bmod4=0,1$ give $C=1$, hence $X\equiv7\pmod8$. They force $4(121-X^2)\ge160$. Thus
$$
 \Pr_O(C=1)\le R/160. \tag{2}
$$
The integer multilinear coefficients of $t$ in degree four are divisible by eight, so its coefficients of degree three agree modulo eight on both slices. Thus $P,Q$ have degree at most three and $Q+P$ has degree at most two. Likewise degree-five divisibility by sixteen implies that degree-four coefficients agree modulo sixteen after fixing any subset of coordinates.

We use the [support lemma](high_rank.md). If on a slice of $O$ the integer polynomial $u$ has degree at most three modulo four and its bit $Q$ is quadratic of polar rank $m$, then $C$ has degree at most four with degree-four part the sum of products of two distinct quadratic pairs, in symplectic coordinates. This follows by subtracting the integer lift of $Q$ from $u$ before dividing by two. Restrict the remaining coordinates arbitrarily and apply the support lemma on the $m$ paired variables. The resulting lower bounds on the fraction where $C=1$ are

| $m$ | 6 | 8 | 10 | 12 |
|---|---:|---:|---:|---:|
| bound | $8/64$ | $46/256$ | $232/1024$ | $1092/4096$ |

The ranks for this table are computed by [gram.py](gram.py).

## When $P$ vanishes

Here $Q$ has degree at most two. Its sign has $2^m$ nonzero normalized Fourier coefficients of magnitude $2^{-m/2}$. Thus $|\mathbb E_O(-1)^Qt|\le2^{m/2}/2$. For $m=12$ this improves to $1936/128$, since each nonzero Fourier coefficient of $t|_O$ has magnitude $1/2$ and their number is $4\mathbb E_Ot^2\le1936$. Inequality (1) and $R\le36$ imply $m\ge10$. In both remaining ranks (1) gives $22-R/4\le17$, so $D\le16$.

On $E$, $t$ is divisible by eight. If its quotient by eight were even anywhere, it would be even on at least $1/16$ of $E$, by the minimum weight bound for polynomials of degree at most four. This would give $D\ge(576-16^2)/16=20$. Hence $t|_E\equiv8\pmod{16}$. All degree-four coefficients on $O$ thus vanish modulo sixteen. Consequently $u$ has degree at most three modulo four. The table now gives $\Pr_O(C=1)\ge232/1024>36/160$, contradicting (2).

## When $P$ is nonzero

Its relative weight $w$ lies between $1/8$ and $36/176=9/44$. We first derive the possible forms. For every direction $v$, the derivative $D_vP$ has weight at most $2w<7/16$. The quadratic bias formula gives weight zero, $1/4$, or $3/8$. A derivative of weight $1/4$ must occur. Otherwise, quotienting out the period space of $P$ leaves at least three variables since a nonzero function on fewer has weight at least $1/4$. The average derivative weight would then be at least $(7/8)(3/8)=21/64$, exceeding $2w(1-w)\le2(9/44)(35/44)$. But the average derivative weight equals $2w(1-w)$ by counting pairs.

In coordinates along such a direction $z$, $D_z P=xy$ after an affine change of the other variables. Thus $P=zxy+R_0(x,y,v)$, where $v$ denotes all remaining variables. The three slices of $R_0$ with $xy=0$ have total relative weight $4(w-1/8)\le7/22<3/8$. At least one vanishes by the minimum weight bound for cubics. The others then have degree at most two by differencing, so at most one is nonzero. The two zero slices give an affine hyperplane on which $P$ vanishes. After renaming coordinates $P=xQ_0$, where $Q_0$ is quadratic in the remaining variables with relative weight $2w\le9/22<7/16$. Its rank is two or four by the bias formula. Thus the two possible forms are $xyz$ and $x(yz+vw)$, of relative weights $1/8$ and $3/16$. In particular $R\le14$.

Fix $x,y,z$ in the first form or $x,y,v$ in the second. On each resulting nine-dimensional slice of $O$, $Q$ is quadratic with the same polar rank $m$ since $Q+P$ has degree at most two and $P$ is affine in the free variables. In the first form seven of the eight corresponding slices of $E$ have $P=0$. In the second at least the four with $x=0$ have $P=0$. If a degree-four coefficient in the nine free variables were nonzero in $t/8\bmod2$ on one such slice, it would be the same on all these slices by degree-five divisibility. Each then has even quotient on at least $1/16$ of its points. The cost in $D-176w$ would be at least $320\cdot7/128>14$ in the first form or $320\cdot4/128>3$ in the second. This exceeds $36-176w$ in both cases.

Thus the degree-four coefficients in the free variables vanish modulo sixteen in $t$ on all slices. Hence $u$ has degree at most three modulo four on each slice. If $m\ge6$ the table gives $\Pr_O(C=1)\ge1/8>14/160$, impossible. For $m\le4$ the sign $(-1)^Q$ uses at most $8\cdot8\cdot2^4=1024$ frequencies, since each of eight slices uses at most sixteen and each frequency in the free variables has eight extensions. By Cauchy–Schwarz and the Fourier bound its correlation with $t$ is at most $16$ in absolute value. This contradicts (1), whose left side is at most $17$ and right side at least $22-14/4=18.5$.

The minimum weight bound used above follows by restricting to the coordinates of a highest-degree monomial while fixing all others. Each resulting slice has odd weight.

## Consequence for every optimal word

A coefficient of magnitude 96 occurs, so all entries of $W$ are divisible by four and $W/4$ has even parity somewhere. If that parity were nonconstant, the mixed-residue argument would leave ranks zero, ten and twelve. These have all been excluded. Hence $8\mid W$ everywhere. In particular the weight of the original word is a multiple of four, by $W(0)$. The count of support points with any given coordinate equal to one is even, by subtracting $W(0)$ from the coefficient at that unit vector. The coefficient of the full monomial in the Boolean polynomial is therefore zero by total parity, and each coefficient of degree twelve is zero by parity on a coordinate hyperplane. Thus the degree is at most eleven.

The second exclusion above also shows that if $W/8\bmod2$ is nonzero it is genuinely quadratic, since it vanishes at a peak. The remaining sections analyze some of its possible ranks.
