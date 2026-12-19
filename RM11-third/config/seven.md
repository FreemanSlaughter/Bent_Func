# A four-bit projection for model 7

The model has label zero five times, label one three times and the other eight isotropic labels once each. Use the representative in `seven_check.py`, writing each point as $(a,b)$ with six low bits $a$ and four high bits $b$. As in the cubic moment argument put $T=E+d$. We use the equality of the binary moments of $U$ and $T$ through degree three, and the fact that every affine hyperplane contains at least eight points of $U$. With $q$ the paired quadratic form on any of these even-dimensional spaces, set
$$
 w(u)=\#\{e\in E:q(u+e)=1\}.
$$
Since $Z(e)=14$ on $E$, exactly nine of the 32 terms are negative at each of these sixteen points. Thus $\sum_{u\in U}w(u)=144$. The possible weights are $3,7,11,15$, by direct enumeration. Giving each site the cost $(w(u)-3)/4$ yields total cost twelve. In particular at least twenty sites have weight three.

## Enumerating the fiber sizes

Let $f_b$ count the points of $U$ over $b$, and let $h_b$ be the sum of $(-1)^{q(a)}$ over those points. For each four-bit $i$,
$$
 z_i=Z(0,i)=\sum_b(-1)^{q(i+b)}h_b.
$$
This matrix squares to $16I$ by nonsingularity of the polar form. Eight of the values $z_i$ are fixed at 14 because $(0,i)\in E$. Try the four values $-18,-10,-2,6$ on the other eight entries, as allowed by the sixteen-point count table. Invert to obtain $h$, requiring integrality and $\sum_b|h_b|\le32$. The parity vector of $h$ equals that of the fiber sizes of $T$ or its complement, because their difference is orthogonal to all cubics on four bits. This gives 526 signed vectors.

Write $n_b$ for the number of sites in the fiber with $q(a)=1$. Starting with $n_b=\max(0,-h_b)$, distribute $(32-\sum_b|h_b|)/2$ additional units among the sixteen fibers, so $f_b=h_b+2n_b$. Require the binary sum of $n_b(1,b)$ over all $b$ to equal the sum of $q(a)(1,b)$ over $T$, a mixed moment through degree three. This leaves 8,927 choices. Requiring between eight and 24 sites on each of the fifteen nonzero linear cuts in $b$ leaves 1,325. For each $b$ sum the $n_b$ cheapest costs with $q(a)=1$ and the $f_b-n_b$ cheapest costs with $q(a)=0$. A total at most twelve leaves 52 choices.

## Affine sums

In every fiber of $T$ the binary sum of $a+51$ vanishes, with 51 written as a six-bit integer. Let $X_b$ be the corresponding sum for $U$. Each coordinate of $X$ is orthogonal to every quadratic bit on four variables by the mixed cubic moments. Thus each coordinate is affine. Its support must avoid all empty fibers. For each $b$ with $f_b=2$, at least one such affine support must contain $b$, since two distinct points cannot have binary sum zero. Checking the 32 affine bits leaves just four choices.

For each choice, summing over $b$ the smaller of $f_b$ and the number of available weight-three sites in that fiber gives exactly twenty. Consequently every singleton fiber must take its unique available weight-three point, which has $a=51$ in all those fibers. Thus $X$ vanishes there. Yet every nonempty affine support avoiding the empty fibers contains at least one singleton. Hence $X$ vanishes everywhere, contradicting the presence of a fiber with $f_b=2$ in each choice.

The standard-library checker `python3 seven_check.py` verifies the counts and the final four obstructions.
