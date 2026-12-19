# Five possible spectra for a high fourth moment on eight inputs

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Let $V=\mathbb F_2^8$. Write $F=(B,H)$ with four output bits per block and suppose each $b\cdot B+h\cdot H$ with $b\ne0$ is bent. Every function with 240 bent components can be put in this form by a change of output basis, by [Pott et al., as restated in Fact 1 of Anbar et al.](https://arxiv.org/abs/2010.03801). No special form of $B$ is used below.

Suppose $\operatorname{NL}(F)>64$. For $f=h\cdot H$, $h\ne0$, put $w(u)=W_f(u)/32$ and $J(f)=\sum_u W_f(u)^4/256^3$. Put $P=\{u:w(u)\text{ is odd}\}$, $E=\{u:|w(u)|=2\}$ and $T=\{u:|w(u)|=3\}$.

**Proposition.** At least one such component has $J(f)>16$. Every component with this property satisfies one of the following five rows. The last column gives an upper bound on the number of linear input coordinates needed after removing an affine summand. Here $s,t,e$ denote the cardinalities of $P,T,E$, respectively. These are necessary conditions, with no assertion that the rows are realizable by a vectorial counterexample.

| $s$ | $t$ | $e$ | $J(f)$ | Coordinates |
| --- | --- | --- | --- | --- |
| 16 | 2 | 8 | 19 | 7 |
| 16 | 3 | 6 | 22 | 5 |
| 16 | 4 | 4 | 25 | 5 |
| 16 | 6 | 0 | 31 | 4 |
| 32 | 4 | 0 | 22 | 8 |

## Divisibility and moments

Every $W_f$ is divisible by 32. The fiber $B^{-1}(0)$ has odd size by Fourier inversion, being 16 plus fifteen signs. Summing $W_{b\cdot B+f}(u)$ over $b$ gives 16 times a signed sum on this fiber, congruent to 16 modulo 32. The terms with $b\ne0$ likewise sum to 16 modulo 32, proving the claim. The strict nonlinearity hypothesis gives $|w|\le3$.

For $a\ne0$ write $N_a(y,z)=\#\{x:(D_aB(x),D_aH(x))=(y,z)\}$. The Fourier transform in $(y,z)$ vanishes at $(b,h)$ with $b\ne0$ by bentness, so the counts are independent of $y$. Each count is even by pairing $x$ with $x+a$. Thus all counts for $D_aH$ are divisible by 32, and
$$
 C_f(a)=\sum_x(-1)^{D_af(x)}\equiv0\pmod{64}
$$
also at $a=0$. Applying Parseval to the autocorrelations and the count functions gives
$$
 240+\sum_{h\ne0}J(h\cdot H)
 =\frac1{256}\sum_{a\ne0,y,z}N_a(y,z)^2
 \ge 510.
$$
Indeed the transforms of the counts are the autocorrelations of the components, and their transforms in $a$ are the squared Walsh coefficients. The zero direction and the zero mask contribute equally and cancel, and each bent mask contributes one. The inequality uses evenness of the counts. The average over the other 15 masks is therefore at least 18.

Set $s=|P|$, $e=|E|$ and $t=|T|$. Parseval and a count of fourth powers give
$$
 s+4e+8t=64,\qquad 16J(f)=\sum_u w(u)^4=256-3s+48t.
$$
From now on $J(f)>16$, so $s<16t$, $s>0$ and $s$ is a multiple of four. In particular $s\le40$ by the first equality and strict inequality.

## Excluding intermediate support sizes

Let $z=\sum_{u\in E}u$ in $V$. As $C_f(a)=4\sum_u w(u)^2(-1)^{a\cdot u}$, the weighted cut $\sum_{a\cdot u=1}w(u)^2$ is divisible by eight. Thus
$$
 |\{p\in P:a\cdot p=1\}|\equiv4(a\cdot z)\pmod8. \tag{1}
$$

If $s\equiv4\pmod8$, translate $P$ by $z$ to make every cut a multiple of eight. Let $n=s$ or $s-1$ be the number of nonzero points after translation. For uniform $a$ the cut size has mean $n/2$ and variance $n/4$ by pairwise independence. A random variable supported on multiples of eight with mean $\mu$ between successive multiples $l,r$ has variance at least $(\mu-l)(r-\mu)$, by averaging $(X-l)(X-r)\ge0$. Here $n/2$ is at distance between $1.5$ and $2.5$ from the nearest multiple of eight, so this lower bound is at least $1.5\cdot6.5=9.75$. This contradicts $n/4\le9$ since $s\le36$ in this case.

If $s=8$ or $24$, take uniform $a$ in $z^\perp$. The projected multiset modulo $\langle z\rangle$ has multiplicities at most two. With $j\le2$ occurrences of zero, the cut has mean $(s-j)/2$ and variance at most $(s-j)/2$ by pairwise independence for distinct nonzero quotient points. Its mean squared distance from $s/2$ is at most $(s-j)/2+j^2/4\le12$. This is impossible since the cut is a multiple of eight while $s/2$ is midway between consecutive multiples.

For $s=40$, necessarily $t=3,e=0$ and all cuts are multiples of eight. The same mean squared distance is at most $40/4+1/4<16$ because there are no repeated points. Hence $s=16$ or $32$.

For either remaining size $z=0$. Indeed, if $z\ne0$ then by (1) the 128 coefficients of the Fourier transform of $1_P$ at $a\cdot z=1$ are 8 modulo 16. Their squares already sum to at least $128\cdot64=8192$, exhausting or exceeding the total $256s$ before the positive zero-frequency term. In particular $e=2$ is impossible. The two counting identities now give precisely the first four columns of the table.

## Effective dimension when $s=16$

All cuts are multiples of eight. For $s=16$ the transform of $1_P$ therefore has values $0,\pm16$. Its support has size 16 by Parseval, and consists exactly of the characters constant on $P$. This proves $P$ is an affine four-flat. Translate frequencies by adding a linear form to $f$ so $P$ is linear.

Choose a linear complement of $P$ in frequency space and write points as $(p,j)$ with $p\in P$. Use corresponding dual coordinates $(x,y)$ on $V$. Define
$$
 A(x)=\sum_{p\in P}w(p,0)(-1)^{p\cdot x},\qquad
 B_j(x)=\sum_{p:(p,j)\in E}\frac{w(p,j)}2(-1)^{p\cdot x}\quad(j\ne0).
$$
Fourier inversion and Parseval in $y$ give
$$
 A(x)+2\sum_{j\ne0}B_j(x)(-1)^{j\cdot y}=\pm8,\qquad
 A(x)^2+4\sum_{j\ne0}B_j(x)^2=64. \tag{2}
$$
Here $e$ is even, so $A$ is divisible by four by the first identity. Also $\sum_x A(x)^2=16(16+8t)>16\cdot16$. Some $|A|=8$, forcing all $B_j$ to vanish there. Thus every occupied outside coset has even population.

If $t=6$ there are no outside points. If $t=4$ and two outside cosets were occupied, each would have population two. At a point with some $|B_j|=2$ this would contradict (2), since the sum of their squares would have to be 12 or 16. Hence at most one coset occurs.

If $t=3$, suppose some occupied coset has population two. Wherever its $B_j$ is nonzero, it has magnitude two. Then (2) requires at least two further nonzero terms, and all three must have magnitude two since $e=6$. Thus there are three occupied cosets of population two, and their three $B_j$ have identical nonzero supports. Each support is an affine hyperplane normal to the difference of the two points in that coset. Hence all three differences are the same nonzero vector $p$, which gives $z=p$, a contradiction. A partition of six into positive even numbers without a two has just one part, so the outside points occupy a single coset.

For $t=2$ the eight outside points occupy at most four cosets. If four occur each has population two. At some $x$ at least one $B_j$ is nonzero. Since each nonzero $B_j(x)$ has magnitude two, (2) forces at least three nonzero terms. Their indices are linearly dependent. Otherwise their signs could be chosen independently by varying $y$, giving more than two values in (2). Consequently the outside indices span dimension at most three, also true if fewer cosets occur.

The dimension of the frequency span is thus bounded by the last column, which gives the asserted factorization by Fourier inversion. This argument controls individual components. The subspaces used for different masks need not agree.

## Scalar checks

The accompanying [verification script](peaks_check.py) exhibits scalar Boolean functions attaining each of the five dimension bounds under the single-component conditions $32\mid W_f$, $|W_f|<128$, $64\mid C_f$. For example, with $x,y$ three-bit blocks and $r,z$ single bits, use $f=[x=0]$ when $r=0$. When $r=1$ take $f=y_1y_2+y_3$ for the first row or $f=[y=0]+z$ for the last row. The script verifies the full transforms and the dimensions by counting directions of constant derivative. It does not supply a common $H$ or a compatible $B$.

AI-assisted research draft. No priority claim or independent peer review.
