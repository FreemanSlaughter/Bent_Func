# Eight small coefficients on every all-odd nine-flat

**Theorem.** Let $W$ be the Walsh transform of a sign on eleven bits. On any affine nine-flat where $|W|\in\{16,48\}$, at least eight coefficients have magnitude 16. This conclusion needs no assumption on $W$ off the flat.

Use affine coordinates on the flat and write $P=W/16=3s-4h$ with $s$ a sign and $h=s[|P|=1]$. Write $k=|\operatorname{supp}h|$. The nine-bit transform satisfies
$$
 \widehat P=64a,\qquad a\in\{0,\pm1,\pm2\}.
$$
Indeed $\widehat P$ is $512/16$ times the sum of four input signs, with fixed modulations. The bit of $s$ is $(W+16)/32\bmod2$ on the flat, of degree at most four by the character expansion. Hence $8\mid\widehat s$, so $2\mid\widehat h$ and $k$ is even.

## A test using the span of the small positions

Let $b$ be the representative in $\{0,\pm1\}$ of $-\widehat h\bmod3$. Then $a\equiv b\pmod3$. At $b=0$ we have $a=0$, and elsewhere $a=b$ or $-2b$. In particular
$$
 a^2=2b^2-ba,\qquad \sum a^2=576-k
$$
by Parseval. This already rules out $k=0$.

Translate a point of the support of $h$ to zero. Write its affine span as $R$ of dimension $r$, put $n=2^r$ and choose $R$ to be the first $r$ coordinates. Write $P_R$ for the restriction. The value of $b$ now depends only on the dual coordinates $u$ of $R$. Let $q$ be the number of nonzero entries of this shorter vector of length $n$. For each $u$ the mean of $a$ over the remaining coordinates is $\widehat{P_R}(u)/64$. In particular $\widehat{P_R}=0$ wherever $b=0$. Thus
$$
 2q/n-(576-k)/512=\frac1{64n}\sum_u b(u)\widehat{P_R}(u).
$$
By Cauchy–Schwarz and Parseval on $R$,
$$
 \left(2q/n-(576-k)/512\right)^2\le \frac{q(9n-8k)}{4096n}.
 \tag{2}
$$
Also $q\equiv nk\pmod3$ since $b^2\equiv(\widehat{h|_R})^2\pmod3$.

For $k=2,4,6$ we have $k\le n\le2^{k-1}$. The complete list below uses the congruence together with $1\le q\le n$. In the two rows with $n=2^{k-1}$ and $k\ge4$, the marked points are affinely independent. Make them zero and the units and set their signs to one by multiplying by an affine sign. Then $\widehat{h|_R}(u)=k-2\operatorname{wt}(u)$, giving the indicated values directly.

| $k$ | $n$ | Values of $q$ to test | Passing (2) |
|---:|---:|:---|:---|
| 2 | 2 | 1 | none |
| 4 | 4 | 1, 4 | none |
| 4 | 8 | 5 | none |
| 6 | 8 | 3, 6 | none |
| 6 | 16 | 3, 6, 9, 12, 15 | 9 |
| 6 | 32 | 21 | none |

## Excluding the remaining six-point support

The six points spanning a four-flat have exactly one nonempty affine dependence, of size four or six. In the size-six case normalize five signs on an affine basis to one. The points are zero, the four units and their sum, so the transform is $5-2\operatorname{wt}(u)\pm(-1)^{\operatorname{wt}(u)}$. This gives $q=15$ or $6$.

In the size-four case take coordinates $(x,z)$ on two bits each. The four dependent points are the plane $z=0$, and the other two points are $(0,10),(0,01)$. Normalize all signs of $h$ to one except possibly at $(11,0)$. A negative sign there gives $q=12$ by summing the four-bit transform. Thus all six signs are positive. In dual coordinates $(u,v)$ we obtain
$$
 \widehat{h|_R}(u,v)=4[u=0]+(-1)^{v_1}+(-1)^{v_2}.
$$
The seven zeros of $b$ are $(0,0)$ and the six sites with $u\ne0$ and $\operatorname{wt}(v)=1$. The vanishing of $\widehat{P_R}$ at the latter six says that $P_R(x,10)-P_R(x,01)$ is constant in $x$. It is zero at $x=0$, so those rows agree everywhere.

Let $A$ be the sum of the six signs $P_R(x,z)/3$ with $x\ne0$ and $\operatorname{wt}(z)=1$, and let $B$ sum the four signs with $z=11$. Vanishing at the origin gives $A+B=2$. The transform of the sixteen-entry $b$ has value $-1$ on the plane $z=0$, value $5$ at the two other marked points, value $-3$ on the six sites counted by $A$, and value $3$ on the four counted by $B$. Hence the exact mean identity gives
$$
 12=\sum_u b(u)\widehat{P_R}(u)=\sum_{x,z}\widehat b(x,z)P_R(x,z)=-6-9A+9B .
$$
This forces $A=0$, impossible because it is twice the sum of three signs. This proves the theorem.

For a qualifying ten-flat at $m=32$, every hyperplane section of the 32 marked sites therefore has between eight and 24 points. Equivalently every nonconstant character sum of their indicator has magnitude at most 16.

## When the nine-flat has exactly eight small positions

At $k=8$, inequality (2) and $q\equiv8n\pmod3$ exclude $n=8,16$. In particular the eight positions must span at least five dimensions. There is a further quick test. Set $c=\widehat b$ in the span coordinates, and write $h_R=h|_R$. Since $P_R=-h_R$ on the marked sites and $|P_R|=3$ elsewhere, the exact mean identity implies
$$
 \left|128q-71n+\sum_{x\in R}c(x)h_R(x)\right|
 \ \le\ 3\sum_{h_R(x)=0}|c(x)|.
$$
Here $128q-71n=64n(2q/n-568/512)$. For the remaining dimensions one may again move an affine basis to zero and the units, and make those $r+1$ signs positive. Enumerating the other $7-r$ locations and their signs gives the following necessary possibilities by the two inequalities. The script called `nine.py` checks the list.

| Span dimension | Normalized choices before the tests | Values of $q$ left |
|---:|---:|:---|
| 5 | 1,300 | 16, 19 |
| 6 | 114 | 38, 41 |
| 7 | 1 | 85 |

This test does not establish that any of these signed supports extends to an eleven-variable spectrum.
