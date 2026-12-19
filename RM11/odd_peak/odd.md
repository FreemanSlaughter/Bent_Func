# The two odd candidates and the exceptional point

Write $W=\widehat F$ for the unnormalized Walsh transform of the sign $F=(-1)^f$ on eleven bits. Nonlinearity is $1024-\|W\|_\infty/2$. Put $p(f)=\bigoplus_{x:f(x)=1}x$. The normalization follows [Yi Li, §4](https://arxiv.org/abs/2611.00890) on nine variables. The proof below distinguishes the argument that extends to eleven variables from a remaining sign obstruction.

**Claim.** At nonlinearity 999 there is at most one point whose flip increases the nonlinearity. It must be $p(f)$. Either flipping that point gives nonlinearity 1000 or, after translating that point to the origin and possibly negating $F$,

$$
 F(0)=-1,\qquad W=2+16P,\qquad P\in\{0,\pm1,\pm2,\pm3\}.
$$

In the second case the sign with the origin flipped has degree at most eight and peak 52. All its coefficients are $4\bmod16$. The following are the only two possibilities left by this argument for $P$.

* All entries are odd. There are 248 entries of magnitude one, meeting every affine hyperplane in at least 32 points.
* The even entries occupy an affine eight-flat. If $K$ counts entries of magnitude one and $Z$ counts zeros, $2K+Z=176$ and $56\le K\le88$. Hence $Z\le64$. If $K=56$, each of the seven parallel eight-flats outside the even set has eight entries of magnitude one.

These are necessary conditions, without an existence claim.

## An even residue despite odd weight

For an odd-weight function direct expansion gives
$$
 W(a)\equiv -2\operatorname{wt}(f)+4a\cdot p(f)\pmod8.
$$
Translation by $p(f)$ makes the support sum zero. Negate the sign if necessary to arrange $W\equiv 2\pmod8$. Suppose the peak is 50. Define $h=F-2\mathbf1_{\{0\}}$, so $h(0)$ is either $-1$ or $-3$, and
$$
 V=\widehat h/8=(W-2)/8,\qquad |V|\le6,\qquad \mathbb E V^2\ge32.
$$

We include the divisibility argument because its input now has one exceptional coordinate. The parity $Q$ of $V$ is quadratic. Indeed in the integer multilinear expansion of $W$, coefficients of degree $j<11$ are divisible by $2^{j+1}$ by expanding characters. The degree-11 coefficient is divisible by $2^{11}$. Pointwise divisibility implies coefficientwise divisibility by inclusion-exclusion. Each odd value costs at least 11 in $36-V^2$, so the weight fraction of $Q$ is at most $4/11$. By the quadratic weight formula, a nonzero $Q$ has weight fraction $1/4$ and becomes $st$ in affine frequency coordinates. Such a frequency change only permutes and modulates the input, keeping the exceptional coordinate at zero.

The parity $R=(V-st)/2\bmod2$ is cubic by the same expansion. On the three slices $st=0$, each zero of $R$ costs at least 20 in $36-V^2$. The four mean deficits sum to at most 16, and slice $11$ costs at least 11. Thus the sum of the three zero fractions is at most $1/4$. A cubic term in the other nine variables would occur on all three slices and cost at least $3/8$ in this sum by Reed–Muller minimum distance. All restrictions are therefore quadratic. At most one of the first three can differ from constant one, and that one has polar rank two. The four polar forms sum to zero since the quadratic coefficients are affine in $s,t$. Hence $R$ on slice $11$ has rank at most two.

There $Y=(-1)^R V$ lies in $[-3,5]$ and is $1\bmod4$. Each normalized Fourier coefficient of $V$ on the slice is a signed sum of four values of $h$, divided by eight, of magnitude at most $6/8$. The normalized Fourier coefficients of the quadratic sign have absolute sum at most two. Thus $|\mathbb E_{11}Y|\le3/2$, while
$$
 20\le 4\cdot32-3\cdot36\le\mathbb E_{11}Y^2
 \le15+2\mathbb E_{11}Y\le18.
$$
This proves $Q=0$ and $\widehat h=16P$ as claimed.

## Flipping and the residual counts

When $F(0)=1$, $h$ is the flipped sign. Its peak is 48 since Parseval excludes peak at most 32. Conversely, a sign of peak 48 has all Walsh coefficients divisible by 16 by the eleven-variable divisibility result. Flipping any point gives peak 50. Indeed the new peak is at most 50, and an odd-weight sign of peak at most 46 is impossible after the same normalization, since $-46\le W\le42$ gives $\mathbb E W^2\le1932-4\mathbb EW\le1936$. Any flip from peak 50 to 48 must remove the affine residue modulo eight, so only the original support sum is eligible. Thus the number of functions in the lifting case equals $2048$ times the number of peak-48 functions.

Suppose now $F(0)=-1$. A peak of 50 requires some $W=50$, since $-50$ has the wrong residue. Flipping the origin increases all coefficients by two and gives peak 52. The new sign has Walsh coefficients $4\bmod16$, so its Boolean degree is at most eight. Indeed the weight and every first and second binary support moment vanish modulo two by expanding the constant, linear and quadratic coefficients of the Walsh transform.

Since $h(0)=-3$, Parseval gives $\sum P^2=16448$. Consequently, writing $E$ for the number of even positions,
$$
 9\cdot2048-16448=1984=5E+4Z+8K.
$$
The parity indicator of the even set is cubic. By the Kasami–Tokura low-weight classification for $RM(3,11)$, as used in [Cipher-loom and Lopin, Theorem 2](https://isitsolved.com/journal/2611.00017/a-2-adic-spectral-cascade-for-odd-variable-covering-radii), its weight at most 396 is either 0, 256 or 384. At 256 the support is an eight-flat. At 384 it is affinely equivalent to the support of $x_1(x_2x_3+x_4x_5)$ and misses a hyperplane. The latter case has $K\le8$, impossible by the hyperplane estimate below. The case $E=0$ gives $K=248$. At $E=256$ the seven hyperplanes disjoint from the eight-flat count each outside point four times. Thus $4K\ge7\cdot32$, yielding the stated bounds. At equality all seven counts are 32, so the seven eight-flat counts equal eight by inversion of the three-bit Walsh transform.

## The hyperplane estimate with an exceptional input

Here are the modifications required to the [earlier hyperplane proof](https://github.com/FreemanSlaughter/Bent_Func/blob/main/Balanced-nonlinearity/b1/hyperplanes.md) and the new argument excluding 28. On a hyperplane where $P$ is odd, write $P=s(3-4t)$ with $t=[|P|=1]$, $m=\operatorname{wt}(t)$, $\widehat\sigma=8P$, $S=\widehat s$, with transforms in ten variables. The projected input $\sigma$ is a half-sum of pairs of $h$ after linear relabeling and modulation. It takes values $0,\pm1$ except for a possible single value of magnitude two. Its squared norm $M=576-m/2$ is even. Indeed $h$ reduced modulo four agrees with the flipped Boolean sign. The latter has even weight after modulation, so an even number of pairs have equal signs. This gives $4\mid m$.

The sign $s$ is quartic by the same residue expansion, so $S$ is constantly zero or eight modulo 16. For $S=16r$ the previous proof applies with $M-w-4$ as a lower bound for $\sum(r-3\sigma)^2$ by omitting the distinguished point. For the energy of $\sigma$ off the quadratic support of size $w$ we use $M-w-3$ since that support can carry at most $w+3$. At $m\le28$ this gives $284\le w\le424$, still forcing $w=384$. The four-bit inequality then requires
$$
 44800=256(562-384-3)\le9\cdot64\cdot40+640\cdot28=40960,
$$
again impossible.

For $S=8r$ with $r$ odd put $\delta=r-6\sigma$. As before $\sum\delta^2=256+30m$, forcing $m\ge28$. At 28 the excess $\sum(\delta^2-1)/8=9$. Set $w=3\delta+2\sigma$ and let $\chi$ be the sign congruent to $w$ modulo four, as in the argument excluding 28. The estimate $\sum\chi\delta\le136$ still holds because replacing one unit value of $\sigma^2$ by four only decreases the count of odd values used there. For $\sum\chi\sigma$, at the distinguished site with $|\sigma|=2$ we need an explicit error estimate. Write $d$ for the representative $\pm1$ of $\delta$ modulo four at that site. Then $\chi=-d$ and
$$
 |(\chi-\delta)\sigma|=2|d+\delta|\le4+4(\delta^2-1)/8 .
$$
This inequality holds directly at magnitudes one and three, and for magnitudes at least five follows from $2(1+|\delta|)\le4+(\delta^2-1)/2$. Thus the earlier bound increases by at most four, giving $\sum\chi\sigma\le-412+40$. Consequently
$$
 \sum\chi r\le136+6(-412+40)=-2096<-2048.
$$
This forces full polar rank ten as before. The auxiliary indicator in the argument excluding 28 can now contain the one distinguished site in addition to the at most nine exceptions. Its degree-eight part and binary second moment rank are unchanged, so its support must have size at least twelve, contradicting the upper bound ten. This proves $m\ge32$.

## The next odd candidate

At nonlinearity 997 the normalized spectrum has peak 54, with $-54$ present and $+54$ impossible. If $F(0)=-1$, flipping the support sum gives peak 52. Otherwise the flip gives a sign $G$ with peak 56, all coefficients multiples of eight in $[-56,48]$, and $G(0)=-1$. Conversely any sign with this last property gives peak 54 by flipping zero. Equivalently, a peak-56 sign permits a one-point improvement exactly when all its extreme coefficients align with the character of a single input point, with orientation prescribed by the sign at that point. Indeed all other magnitudes are at most 52 by the common residue modulo four, and a flip changes each by at most two. This provides a test for the witnesses at the known lower bound.
