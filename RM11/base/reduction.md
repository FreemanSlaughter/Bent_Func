# A necessary spectral condition in eleven variables

The Kavut–Yücel example, verified in the lower-bound section, gives 996. Parseval and the odd-weight exclusion below give the upper bound 1000. The proof uses the low-degree Walsh residue method exemplified by Yi Li [arXiv:2611.00890](https://arxiv.org/abs/2611.00890). The point here is to compare the ranks of residues on *parallel* slices and to charge their simultaneous energy losses.

**Claim.** If a Boolean function on 11 variables has nonlinearity at least 1000, then its Walsh coefficients all belong to
$\{0,\pm16,\pm32,\pm48\}$. In particular the function has algebraic degree at most 8. This is a necessary condition, with no existence conclusion.

**Comparison with prior work.** [Cipher-loom and Lopin, iis:2611.00017](https://isitsolved.com/journal/2611.00017/a-2-adic-spectral-cascade-for-odd-variable-covering-radii), §4, lists a remaining case B3 in which exactly 512 positions have an odd quotient $W/8$. The four-slice argument below rules out B3. Their B1 and B2 remain possible under this argument. The linked manuscript is an AI-assisted preprint. The proof below does not assume any of its results.

Write $W(a)=\sum_x(-1)^{f(x)+a\cdot x}$. The hypothesis gives $|W|\le48$ and Parseval gives $\mathbb E W^2=2048$. We use the following elementary facts.

* In the integer multilinear expansion of $W$ in the frequency bits, every degree-$j$ coefficient for $j<11$ is divisible by $2^{j+1}$. Indeed, expand $\prod_{i:x_i=1}(1-2a_i)$ and sum with signs. The coefficient is $(-2)^j$ times a sum of $2^{11-j}$ signs. The degree-11 coefficient is divisible by $2^{11}$. Hence after subtracting a known polynomial of degree $\le k-1$ to make the result divisible pointwise by $2^k$, for $k\le4$ the quotient mod 2 has degree $\le k-1$. This follows by integer Möbius inversion. Affine relabelling of frequencies preserves the Walsh form, with a corresponding signed permutation of the input.
* On an affine slice of codimension $d$, for a quadratic Boolean phase $q$ of polar rank $r$, we have
$$
 |\mathbb E_{\rm slice} W(-1)^q|\le 2^d 2^{r/2}.
$$
Every normalized Walsh coefficient on the slice of the restricted $W$ is a sum of $2^d$ signs by orthogonality. The normalized Walsh spectrum of $(-1)^q$ has $2^r$ nonzero entries of magnitude $2^{-r/2}$, by squaring a coefficient and summing over the radical of the polar form. Thus the estimate follows by Parseval on the slice. Also the weight fraction of a quadratic is $1/2$ or $(1\pm2^{-r/2})/2$, and $r$ is even.

**First residue.** If $f$ has odd weight, $W\equiv 2\pmod4$, so $|W|\le46$. Translating the input by the XOR of its support makes the support XOR zero, and then $W$ is constant modulo 8 by the expansion above. Complementing the output if needed makes $W\equiv46\pmod8$. Now $-42\le W\le46$, so
$\mathbb E W^2\le 4\mathbb E W+1932\le1936$, a contradiction since $\mathbb E W=\pm1$.
Thus $4\mid W$.

**Parallel hyperplanes.** The parity of $W/4$ is affine and cannot be constantly one since $44^2<2048$. If nonconstant, use frequency coordinates $(t,u)$ making it $t$. Put $q=(W-4t)/8\bmod2$, a quadratic. Its restrictions to both hyperplanes have the same polar rank $r$. On $t=1$, set $Z=-(-1)^qW$. Then $Z\equiv44\pmod{16}$ and $-36\le Z\le44$. From the other hyperplane's cap,
$$
1792=4096-48^2\le \mathbb E_{t=1} W^2\le 1584+8\mathbb E_{t=1} Z\le1584+16\cdot2^{r/2}.
$$
Thus $r\ge8$. On $t=0$, at least $15/32$ of the values have $q=1$ and hence $|W|\le40$. Summing the two slice averages of $W^2$ gives at most $44^2+48^2-(15/32)(48^2-40^2)=3910<4096$, impossible. Therefore $8\mid W$.

**Four parallel slices.** Write $T=W/8$, with $|T|\le6$ and $\mathbb E T^2=32$. Its parity $Q$ is quadratic. Odd positions cost at least 11 in the deficit $36-T^2$, so their fraction is at most $4/11<3/8$. A nonzero such $Q$ must have rank 2 and weight fraction $1/4$, and is the product of two affine coordinates $s,t$ after a change of variables. (In a rank-two basis any nonconstant linear part on the radical would force balance, and weight one quarter selects a single point in the remaining two bits.)

Put $h=(W-8st)/16\bmod 2$, a cubic. On the three even slices $(s,t)\ne(1,1)$, every occurrence of $h=0$ costs at least 20, since then $4\mid T$. The four mean deficits sum to 16 and the odd slice costs at least 11. Thus the sum over the three even slices of the fractions where $h=0$ is at most $1/4$. If the pure cubic part in the nine free variables were nonzero, it would occur on all three even slices. Each would contribute at least $1/8$, since a nonzero polynomial of degree at most three has weight fraction at least $1/8$ (sum over the variables of any highest monomial). Thus all restrictions have degree at most two. Among the three even slices, at most one can differ from constant one, and such a restriction has polar rank 2. The polar matrices on the four slices sum to zero over $\mathbb F_2$, since the quadratic coefficients in the free variables are affine in $(s,t)$. The odd slice therefore has polar rank at most 2.

On that slice $Z=(-1)^h T\equiv1\pmod4$, so $-3\le Z\le5$. Its mean square is at least $4\cdot32-3\cdot36=20$, while
$$
 \mathbb E_{11} Z^2\le15+2\mathbb E_{11}Z\le15+2(4/8)2^{2/2}=17.
$$
This contradiction forces $Q=0$, proving $16\mid W$. In the first expansion all degree-$j$ coefficients for $0\le j\le2$ now imply even support size on each input coordinate slice fixing up to two variables to one. Equivalently, $f$ is orthogonal mod 2 to all monomials of degree at most two. Reed–Muller duality gives $\deg f\le8$.

