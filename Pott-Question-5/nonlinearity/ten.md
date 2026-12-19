# The nonlinearity bound for all maximal maps on ten inputs

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** Let $F:\mathbb F_2^{10}\to\mathbb F_2^{10}$ have exactly 992 bent components. Then its component nonlinearity satisfies
$$
 \operatorname{NL}(F)\le384.
$$
Equality is attainable. This answers [Pott et al., Question 5](https://doi.org/10.1109/TIT.2017.2749421) in dimension ten without a plateauedness assumption.

Write $V=\mathbb F_2^{10}$, $U=\mathbb F_2^5$ and $N=1024$. The Walsh transform of a Boolean function $f$ is $W_f(u)=\sum_x(-1)^{f(x)+u\cdot x}$. A component $c\cdot F$ is bent when all its Walsh magnitudes are 32. Here $\operatorname{NL}(F)=512-\frac12\max_{c\ne0,u}|W_{c\cdot F}(u)|$.

By [Pott et al., as restated in Anbar et al., Fact 1](https://arxiv.org/abs/2010.03801), the masks of non-bent components, including zero, form a five-dimensional subspace.

Here is the argument. Let $M$ denote the non-bent masks. No six-dimensional mask subspace can meet $M$ only at zero. Otherwise the six basis components define a map to six bits whose zero fiber has size $16+\frac12\sum_{i=1}^{63}\epsilon_i$ by Fourier inversion, for signs $\epsilon_i$. This is impossible. Any subspace $L$ meeting $M$ only at zero with dimension below five extends by a vector outside $M+L$, since $|M|=32$. At dimension five this forces $M+L=V$ with unique representations by counting. If $s,t\in M$ and $s+t\notin M$, extend $\langle s+t\rangle$ to such a five-space $L$. Then $s,t$ represent the same coset, a contradiction.

Changing the output basis we may write $F=(B,H)$ with $B,H:V\to U$, where $b\cdot B+h\cdot H$ is bent whenever $b\ne0$.

## 1. Divisibility and a large fourth moment

For $f=h\cdot H$, $h\ne0$, every $W_f(u)$ is divisible by 64. Indeed $B^{-1}(0)$ has odd size, as Fourier inversion expresses that size as 32 plus 31 signs. In
$$
 W_f(u)+\sum_{b\ne0}W_{b\cdot B+f}(u)
  =32\sum_{x:B(x)=0}(-1)^{f(x)+u\cdot x}
$$
both the sum over $b\ne0$ and the right side are 32 modulo 64.

For $a\ne0$ let $D_aF(x)=F(x+a)+F(x)$ and $n_a(y,z)=\#\{x:D_aF(x)=(y,z)\}$. The Fourier transform of $n_a$ vanishes at every $(b,h)$ with $b\ne0$ by the derivative criterion for bentness. Thus $n_a(y,z)$ is independent of $y$, and it is even by pairing $x$ with $x+a$. All counts for $D_aH$ are therefore multiples of 64, so the autocorrelation $C_f(a)=\sum_x(-1)^{D_af(x)}$ is divisible by 128, also at $a=0$.

Put $J(f)=\sum_u W_f(u)^4/N^3$. Parseval first for the counts and then for the autocorrelations yields
$$
 992+\sum_{h\ne0}J(h\cdot H)
 =\frac1N\sum_{a\ne0,y,z} n_a(y,z)^2\ge 2(N-1).
$$
Indeed the Fourier transforms of the counts are the component autocorrelations, whose transforms in $a$ are the squared Walsh coefficients. The zero direction and zero mask contribute equally and cancel. Each bent mask contributes one, and each count is even. The average over the remaining 31 masks is at least $(2046-992)/31=34$.

Suppose $\operatorname{NL}(F)>384$. Every nontrivial component then has Walsh magnitude strictly below 256. Choose $f=h\cdot H$ with $J(f)\ge34$, and put $k(u)=W_f(u)/64$. Hence
$$
 k(u)\in\{0,\pm1,\pm2,\pm3\},\qquad
 \sum_u k(u)^2=256,\qquad
 \sum_u k(u)^4\ge2176.
$$
Write $n_i=\#\{u:|k(u)|=i\}$, $P=\{u:k(u)\text{ odd}\}$, $s=|P|$ and $E=\{u:|k(u)|=2\}$. Subtracting the fourth moment from nine times the second gives
$$
 8n_1+20n_2\le128,\qquad
 9s=256+8n_1-4n_2\le384-24n_2. \tag{1}
$$
In particular $0<s\le42$ and $s$ is divisible by four.

## 2. The odd support is a five-flat

The binary function $1_P$ has algebraic degree at most five. Indeed
$$
 W_f(u)=1024[u=0]-2\sum_{x:f(x)=1}\prod_{i:x_i=1}(1-2u_i).
$$
All integer multilinear coefficients are divisible by 64 by subset inversion of the values, and those of degree at least six are divisible by 128 by inspection. Divide by 64 and reduce modulo two.

Recall that a nonzero function of degree at most $d$ on ten bits has weight at least $2^{10-d}$. This follows by taking a monomial of maximum degree and fixing the other bits arbitrarily. The restriction retains the monomial, so each such assignment contributes at least one point. Hence $s\in\{32,36,40\}$.

For a set $X$ put $X_a=\{u\in X:a\cdot u=1\}$ and let $T=\{u:|k(u)|=3\}$. The autocorrelation identity $C_f(a)=4\sum_u k(u)^2(-1)^{a\cdot u}$ and the divisibility by 128 give
$$
 |P_a|+4|E_a|+8|T_a|\equiv0\pmod{16}. \tag{2}
$$
Indeed $C_f(0)-C_f(a)=8\sum_{a\cdot u=1}k(u)^2$.

For $s=36$ or $40$ there is a translate $P'$ of $P$ whose cuts are all multiples of eight. If $s=36$, translate by $z=\sum_{u\in E}u$ in $V$. For $a\cdot z=1$ the cut size changes from $4\bmod8$ to $36-4\equiv0\pmod8$, while the other cuts are unchanged. For $s=40$, (1) gives $n_2\le1$, and $256=s+4n_2+8n_3$ forces $n_2$ even, hence zero. Take $P'=P$.

Let $m$ be the number of nonzero points of $P'$. For uniform $a$, the cut size $X=|P'_a|$ has mean $\mu=m/2$ and variance $m/4$ by pairwise independence. Since $X$ is a multiple of eight, $(X-16)(X-24)\ge0$. This forces
$$
 m/4\ge(\mu-16)(24-\mu),
$$
which fails for each of $m=35,36,39,40$. Thus $s=32$.

For any two distinct points of $P$, let $d$ be their difference. The derivative $D_d1_P$ has degree at most four and weight strictly below 64, since $P$ intersects its translate by $d$. The minimum weight bound forces the derivative to vanish. Thus all pair differences are periods, so $P$ is an affine five-flat.

## 3. Elimination of even nonzero coefficients

Now (1) gives $n_2\le4$. Every cut of $P$ has size divisible by 16. By (2) each cut of $E$ has even size, so $\sum_{u\in E}u=0$. As $256=32+4n_2+8n_3$ implies that $n_2$ is even, either $E$ is empty or it consists of four distinct points summing to zero, an affine plane. In the latter case (2) gives
$$
 |E_a|/2\equiv |T_a|\pmod2.
$$
The left side is odd precisely when $a$ is nonzero on the direction space of this plane, for three quarters of all $a$. The right side has parity $a\cdot\sum_{u\in T}u$, a linear form, impossible. Hence $E$ is empty.

The Walsh support of $f$ is therefore the five-flat $P$. Adding a linear form translates it to a subspace. Inversion then makes the function constant on cosets of the annihilator, so it factors through a function $p$ on five inputs. Its nonzero Walsh values are multiplied by 32 in the lift. Consequently every Walsh value of $p$ belongs to $\{\pm2,\pm6\}$.

This last spectrum is impossible. Put $d=\sum_{x:p(x)=1}x$ in $\mathbb F_2^5$. Expanding the transform modulo eight gives
$$
 W_p(v)\equiv -2\operatorname{wt}(p)+4v\cdot d\pmod8.
$$
The weight is odd, so for a fixed sign $\epsilon$ the residues equal $2\epsilon(-1)^{v\cdot d}$ modulo eight. Thus $W_p(v)+2\epsilon(-1)^{v\cdot d}$ always equals $4$ or $-4$. Its squared norm is 512. But the inverse transform changes only one entry of the original sign sequence by adding $2\epsilon$ there, so its squared norm cannot decrease. Parseval gives an original spectral squared norm of 1024. This contradiction proves the upper bound.

## 4. Attainment

On $K=\mathbb F_{32}$ take $F(x,y)=(xy,y^3)$ with the trace pairing. Summing over $x$ shows that every component with nonzero first mask is bent. For $h\ne0$, the polar form of $p_h(y)=\operatorname{Tr}(hy^3)$ has radical given by $hz^2+(hz)^{16}=0$. Squaring shows the nonzero solutions satisfy $hz^3=1$, with a unique solution since $\gcd(3,31)=1$. Thus the quadratic has rank four, so its nonzero Walsh magnitudes are 8. This also follows by transforming its autocorrelation, which vanishes off the two-element radical. The lift has peak $32\cdot8=256$, giving $\operatorname{NL}(F)=512-128=384$.

[Anbar et al., Theorem 1](https://arxiv.org/abs/2010.03801) treat plateaued maps in all dimensions. The proof here covers all maps with the stated component count on ten inputs. See also the [exhaustive check of the example](ten_check.py).

AI-assisted research draft. No priority claim or independent peer review.
