# Exclusion of cubic complements on a six-input quotient

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** Under the hypotheses of the [six-input quotient argument](six.md), if the bent complement $P$ has degree at most three, then $\operatorname{NL}(F)\le64$.

Use $f_h=hP$, $k_h(v)=W_{f_h}(v)/8$, and the bit $S_h=k_h\bmod2$. Suppose to the contrary that all nonzero components have $|k_h|\le3$. For each nonzero mask, write $s=\operatorname{wt}(S_h)$, $E_i=\{v:|k_h(v)|=i\}$, $t=|E_3|$, $e=|E_2|$. As in the six-input argument $S_h$ is affine since $f_h$ has no quartic part. Thus $s\in\{0,32,64\}$. By Parseval

$$
s+4e+8t=64,\qquad J_h=\sum_v k_h(v)^4=256+48t-3s.
$$

For $s=32$, $t=3$ is impossible. Indeed $k_h^2=S_h+4\,1_{E_2}+8\,1_{E_3}$ has Fourier transform divisible by 16 by the autocorrelation identity. The transform of $S_h$ is divisible by 32. If $t=3$ then $e=2$, and a frequency separating these two points makes the middle term vanish and the final term eight modulo 16. Consequently the only way to have $J_h>256$ is $s=32,t=4,e=0$. Call such a mask **high**. Then $J_h=352$ and its Walsh support is an affine hyperplane, so there is a unique nonzero direction $p_h$ where $D_{p_h}f_h$ is constant. This follows by translating the sign sequence and comparing its Fourier coefficients.

For $a\in\mathbb F_2^6$ let $c_a(w)$ count $D_aP=w$, a multiple of eight. Parseval gives
$$
\sum_{h\ne0}J_h=\frac1{64}\sum_a\left(16\sum_w c_a(w)^2-64^2\right)\ge960+63\cdot64=4992,
$$
since $\sum_w c_a(w)^2\ge8\cdot64$ for $a\ne0$. Thus at least twelve of the fifteen masks are high.

## The second binary digit of the autocorrelation

Write $D_h(a)=A_h(a)/16$ with $A_h$ the autocorrelation of $f_h$. For fixed $a$, the second binary digit of $D_h(a)$ modulo four is a polynomial of degree at most two in $h$. Indeed

$$
D_h(a)=4-\sum_w (c_a(w)/8) [h\cdot w=1].
$$

A sum of bits has second digit equal to the parity of the products over unordered pairs of bits. Integer coefficients are implemented by repeating bits with multiplicities reduced modulo four.

For fixed high $h$, Fourier transformation of $k_h^2$ gives
$$
D_h(a)\equiv2\,1_{\{0,p_h\}}(a)+2-\sum_{v\in E_3}[a\cdot v=1]\pmod4.
$$
Hence its second digit as a function of $a$ is $1_{\{0,p_h\}}$ plus a polynomial of degree at most two. No three-dimensional mask subspace has all seven nonzero elements high. Otherwise summing their second digits gives zero at every $a$ by the degree bound in $h$ (the zero mask has $D_0=4$). Thus the sum modulo two of seven two-point indicators would have degree at most two, yet be nonzero at zero and have weight at most eight, below the minimum weight 16.

Therefore precisely twelve masks are high, and the other three are the nonzero members of a two-dimensional subspace $L$. Otherwise a functional taking value one on every non-high nonzero mask would have a kernel consisting of high masks and zero. Equality now holds in the moment bound. Each remaining mask has $J_h=256$, so $s=0$ or $32$. For every $a\ne0$, the eight nonempty derivative fibers have size eight. In particular the twelve $p_h$ are distinct. Two constant derivatives in independent masks would constrain the image of that derivative to at most four values. At $a=p_h$ the image is the full affine hyperplane specified by that constant derivative, with uniform multiplicities. Thus $A_j(p_h)=0$ for every nonzero $j\ne h$.

For a remaining mask $j$, if $s=32$ let $p_j$ be the nonzero direction normal to the affine hyperplane supporting $S_j$. If $s=0$ omit its two-point indicator. Then in either case the second binary digit of $D_j$ differs from this indicator by a polynomial of degree at most three. To verify this, the contribution from $S_j$ modulo four is exactly twice the stated indicator. The remaining integer-valued function is

$$
R(a)=\tfrac14\sum_{v\in E_2}(-1)^{a\cdot v}
    +\tfrac12\sum_{v\in E_3}(-1)^{a\cdot v}.
$$

Its integer multilinear expansion has integral coefficients by subset inversion. Coefficients of degree at least four are multiples of four by expanding the signs. Additionally $R\bmod2=D_j\bmod2$ is affine in $a$ since the high masks span the mask space under consideration, $D_h\bmod2$ is linear in $h$, and the high formula has affine parity. Hence the coefficients of degree two and three are even. The carry from the constant and linear terms has degree at most two, proving the claim.

## Incidence and the contradiction

Any three-dimensional mask space meeting $L$ in dimension one consists of zero, six high masks and one remaining mask. Summing the second digits shows that the sum of their two-point indicators has degree at most three. This sum includes six distinct nonzero points and possibly one further indicator. In particular it cannot vanish and has weight at most eight. The minimum weight in degree at most three on six bits is eight, attained only on affine three-flats. Thus the additional indicator must be present and distinct. All six high directions lie in one linear three-space, since zero is in the resulting support.

For completeness, the minimum-weight fact follows by inducting on the number of variables, splitting on one coordinate. If one restriction vanishes, the other drops in degree by one. If neither vanishes, their individual weight bounds add. For equality at weight eight, every hyperplane that splits the support has four points on each side. Translate a support point to zero. All character sums of its indicator are then zero or eight, so precisely eight characters annihilate the span by Parseval. The support thus fills a three-dimensional subspace.

We record the resulting contradiction in a form that also applies to a three-dimensional subspace of cubic masks in a larger family. Let $j$ denote the one non-high nonzero mask in the chosen three-space, and $Z$ the three-space of directions just found. Since the extra indicator is present, $s_j=32$ and $J_j=256$, which require $t_j=2,e_j=4$. The total $k_j^2$ on the odd hyperplane is $32+8\cdot2=48$, and the total outside is 16. Hence $|D_j(p_j)|=2$. At the other six nonzero directions in $Z$ we have $D_j(a)=0$ by derivative uniformity at the high directions. As $D_j(0)=4$, Fourier projection gives
$$
\sum_{v\in u+Z^\perp} k_j(v)^2
=\frac{16}{8}\sum_{a\in Z}D_j(a)(-1)^{u\cdot a}
=8\pm4.
$$
Taking $u$ in the odd hyperplane gives a contradiction. The entire coset lies in that hyperplane since $p_j\in Z$, and the squares of eight odd integers sum to zero modulo eight. $\square$

Thus, in any three-space of cubic masks, seven high masks are impossible. Six high masks with the seventh having $J=256$ are also impossible if their six periods are distinct and the seventh component has zero autocorrelation at those six directions. Only these properties were used in the second-digit and incidence arguments above.

AI-assisted research draft. No priority claim is made.
