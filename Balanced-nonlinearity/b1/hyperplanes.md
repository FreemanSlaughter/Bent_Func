# A 16-point inequality for the eleven-variable radius

This strengthens the all-odd hyperplane threshold in [Cipher-loom and Lopin, Theorem 2](https://isitsolved.com/journal/2611.00017/a-2-adic-spectral-cascade-for-odd-variable-covering-radii). Write $W$ for the unnormalized Walsh transform of an eleven-variable Boolean sign. In branches B1 and B2 assume $16$ divides $W$ everywhere and $|W|\le48$. Let $H$ be any affine ten-dimensional hyperplane on which all coefficients have magnitude 16 or 48.

**Claim.** The number $m$ of coefficients of magnitude 16 on $H$ is divisible by four and is at least 28. At $m=28$ the quartic residue sign on $H$ must have all its Walsh coefficients congruent to 8 modulo 16. This result leaves the eleven-variable covering radius open.

## Reduction

Relabel frequencies affinely to put $H$ at last coordinate zero. This corresponds to a linear input change and sign modulation. For the two input halves let $\sigma$ be their half-sum, a function with values $0,\pm1$. On $H$ set $P=W/16$, write $t=[|P|=1]$ and $P=s(3-4t)$ for a sign $s$. Hats denote unnormalized ten-dimensional Walsh transforms. Thus
$$
\widehat\sigma=8P,\qquad M=|\operatorname{supp}\sigma|=576-m/2.
$$
The underlying sign in eleven variables has an even number of negative entries since $16\mid W(0)$. The number of opposite pairs is even, hence $M$ is even and $4\mid m$.

Since $P\equiv-s\pmod4$, the Boolean polynomial representing $s$ has degree at most four. Indeed its bit is $(W+16)/32\bmod2$. In the multilinear frequency expansion, each coefficient of degree $j\ge5$ is divisible by 64 by expanding the characters as products of $1-2a_i$ and summing over the remaining coordinates.

Write $S=\widehat s$. The integer expansion of a Walsh transform of a quartic sign on $d$ variables is divisible by $2^{\lceil d/4\rceil}$ pointwise. To see this, expand the sign (including any linear mask) as a product of factors $1-2x^I$, with $|I|\le4$. Each product of $k$ chosen monomials contributes a multiple of $2^{k+\max(0,d-4k)}$. Consequently the multilinear frequency coefficients of $S$ of degree $j$ are divisible by $2^{j+\lceil(10-j)/4\rceil}$, by restricting $j$ input variables to one. Thus $S$ is constant modulo 16, with residue 0 or 8. Also
$$
\sum S^2=2^{20},\qquad \sum S\sigma=8\sum sP=8(3072-4m).
$$

If $S=8r$ with $r$ odd everywhere, then
$$
1024\le\sum(r-6\sigma)^2=30m+256.
$$
This gives $m\ge28$. At $m=28$ the right side is 1096, so at most nine points have $|r-6\sigma|>1$.

For the rest assume $S=16r$ and $m\le28$. By the coefficient bound $Q=r\bmod2$ is quadratic. For $w=\operatorname{wt}(Q)$,
$$
w\le\sum(r-2\sigma)^2=256+6m,\quad
M-w\le\sum(r-3\sigma)^2=64+15m/2.
$$
It follows that $288\le w\le424$. The possible quadratic weights in this interval consist only of 384, of polar rank four. Indeed nonbalanced quadratics of rank $2a$ have weights $512\pm2^{9-a}$ by completing hyperbolic pairs. After an affine change, $Q$ depends on four coordinates and is $x_1x_2+x_3x_4$. The other six coordinates are free. Such relabeling of $r,\sigma$ corresponds to common permutations and sign changes on $P,s$ and preserves $P=s(3-4t)$.

## A four-variable inequality

Let $O$ be the ten zeros of $x_1x_2+x_3x_4$ on four bits. For an arbitrary sign $s'$ and indicator $t'$ of weight $k$ on four bits put $z'=s'(1+4t')$ and $P'=s'(3-4t')$. With unnormalized four-bit transforms,
$$
\sum_{O} (\widehat{P'})^2\le 9\sum_{O}(\widehat{z'})^2+640 k. \tag{1}
$$

Let $A$ be the Walsh matrix retaining just the ten rows in $O$, and put $K=A^t A$. Its diagonal is 10 and its off-diagonal entries are $\pm2$ by the Walsh transform of the displayed quadratic sign. Also $K^2=16K$. Put $h=s't'$ and $E=h^tKh$. The left side minus $9\sum_O (\widehat{z'})^2$ is
$$
 -96 (s')^tKh-128E.
$$
The case $k=0$ is immediate. On the support of $h$, the inner product contributes $E$. There $Kh$ has squared norm at least $E^2/k$ by Cauchy–Schwarz. On the complement, its squared norm is at most $16E-E^2/k$. Hence the difference divided by $k$ is at most
$$
96\sqrt{(16-k)(16x-x^2)/k}-224x,\qquad x=E/k.
$$
At $k=1$, $x=10$, giving 640. At $k=2$, $x\ge8$ by the off-diagonal bound, so this is at most $768\sqrt7-1792<640$. For $k\ge3$ rewrite $16x-x^2=64-(x-8)^2$ and use Cauchy–Schwarz. The bound is at most $8(\sqrt{224^2+96^2\cdot13/3}-224)<640$. This proves (1).

## Contradiction by slicing

Put $\delta=r-2\sigma$ and $z=s(1+4t)$. Then $\widehat\delta=16z$ and $\widehat\sigma=8P$. For each $y$ on the last six frequency coordinates, apply (1) to $s'(a)=s(a,y)$ and $t'(a)=t(a,y)$. For fixed four-bit $b$, the corresponding four-bit transform of $z'$ at $b$ equals the six-bit transform of $\delta(b,\cdot)$ at $y$. That of $P'$ equals twice the six-bit transform of $\sigma(b,\cdot)$. Summing (1) over $y$ and using Parseval gives
$$
256\sum_{b\in O,u}\sigma(b,u)^2
\le 9\cdot64\sum_{b\in O,u}\delta(b,u)^2+640m.
$$
The left sum before its factor is at least $M-384$. The right sum before its factor is at most $256+6m-384$, because $\delta$ is odd on the 384 points with $Q=1$. Already at $m=28$ this would require
$$
45568=256(562-384)\le 9\cdot64\cdot40+640\cdot28=40960.
$$
The contradiction strengthens as $m$ decreases. This proves the claim.

## Consequences for B1 and B2

In B1 all 2048 coefficients have magnitude 16 or 48. By Parseval the 256 positions of magnitude 16 therefore meet each affine hyperplane in at least 28 and at most 228 points. More is true about the directions of these sections. Define the residue sign $s$ on the full eleven-dimensional frequency space in the same way. It is quartic, and its transform $S$ satisfies
$$
 S(x)\equiv 8c+16L(x)\pmod {32}
$$
for a bit $c$ and an affine bit $L$, by the coefficient estimate above in dimension eleven. On the hyperplane $H=\{a:x\cdot a=b\}$ the sum of the residue sign is $(S(0)+(-1)^bS(x))/2$. Thus if $c=1$, one hyperplane in every parallel pair has residue sum divisible by 16 and at least 32 positions of magnitude 16. If $c=0$, both hyperplanes have the stronger bound for every nonzero $x$ with $L(x)=L(0)$. There are at least 1023 such directions.

In B2 the positions of magnitudes zero and 32 together form an affine eight-flat. There are seven hyperplanes disjoint from the exceptional eight-flat, with every point outside that flat counted four times. Thus $4N_1\ge196$ where $N_1$ counts entries of magnitude 16. The relation $N_0+2N_1=192$ gives $N_0\le94$ for the number of zeros, as a first bound. The seven-hyperplane argument in the next note improves it to 88.
