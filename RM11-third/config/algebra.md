# Quartic equations on the sixteen-point models

Continue in the all-odd ten-flat case with 32 marked sites. This supplementary argument checks six models without the affine-cut enumerations. It is independent of the proof of the 36-point bound after the common reduction. Use the notation of the opening section, including $w=\widehat h/2$.

Suppose all sixteen exceptional points have $y=-7$. Write $L$ for the eight sites with $y=9$. Write $r=\widehat s/8$. Let $K$ be convolution with $\chi=(-1)^q$, let $H$ be the ordinary Walsh matrix and write $B(u,v)=u^t Jv$ for the polar form of $q$. Set $G=1_E+2\,1_L$. The value table gives
$$
 R=\chi r=(y^2-11)/2-16G,\qquad R^2=6y+19+32(1_E-2\,1_L).
$$
For a ten-bit point $x$, let $n(x)$ count the unordered pairs of distinct $u,v\in U$ with $B(x+u,x+v)=1$. The transform of $\chi(\cdot+u)\chi(\cdot+v)$ under $K$ takes the value $32(-1)^{B(x+u,x+v)}$ at $x$. Hence $K(y^2)=8(1024-4n)$ from $y=-K1_U/2$. Also $(KR)(x)=128\chi(x)s(Jx)$ because $Hr=128s$. Thus
$$
 n(x)+(KG)(x)=245-8\chi(x)s(Jx). \tag{1}
$$

## Counts modulo eight

Write $m_A(I)$ for the **integer** count of points in a set $A$ with all bits of $I$ set. Use $i'$ for the mate of $i$, $JI$ for the set of mates and $\mathcal J$ for the five coordinate pairs. Let $b_I=[I\in\mathcal J]$. We have
$$
 m_U(i)\equiv 2d_i\pmod4,\qquad
 |\,\{u\in U:u\cdot z=1\}\,|/2\equiv q(z)+d\cdot z\pmod2.
$$
Indeed the count of negative terms among $\chi(u+x)$ is $16+y(x)\equiv1\bmod4$. Comparing $x=0$ and $x=e_{i'}$ gives the first congruence. Expansion of the binary dot product as an integer, using the second moments of $U$, gives the second.

In fact $n(Jz)-n(0)$ is divisible by eight. Put $A=\{u\in U:u\cdot z=1\}$ and $k=|A|$. The difference counts the pairs crossing the cut with signs $(-1)^{B(u,v)}$, so it equals
$$
 \sum_{u\in A}(H1_U)(Ju)-k^2+4n_A
$$
where $n_A$ counts pairs inside $A$ with $B(u,v)=1$. The congruence above gives $(H1_U)(Ju)\equiv4(q(u)+B(d,u))\bmod8$. The first term therefore vanishes modulo eight, since $\sum_A u=Jz$ and $\sum_A q(u)=d\cdot z$ over the binary field. Finally $n_A\equiv q(Jz)+\sum_A q(u)\equiv k/2\bmod2$. This proves the assertion. By (1), $KG$ is also constant modulo eight. Its difference from zero to $e_{i'}$ gives
$$
 \sum_x G(x)\chi(x)x_i\equiv0\pmod4. \tag{2}
$$

For each two-set $I$ define binary variables
$$
 N_I=(m_U(I)-b_I)/2\bmod2,\qquad M_I=N_I+m_L(I)\bmod2,
 \qquad t=\sum_{p\in\mathcal J}m_L(p)\bmod2.
$$
Put $T=E+d$, $m(I)=m_T(I)\bmod2$ and
$\tau=\sum_{|I|=3,\ I<JI}m(I)m(JI)$, where the order just takes one of each pair. Expanding $B$ as a binary sum on ordered pairs gives
$$
 2n(0)=\sum_{I\ne\varnothing}(-2)^{|I|-1}m_U(I)m_U(JI).
$$
Modulo sixteen, terms of size at least five vanish. On dividing by two, singletons give $4q(d)$ modulo eight. Two-sets give $-5$ since the paired counts are odd and the nonpaired counts are even and occur in matched pairs. Triples give $4\tau$. At size four only unions of two pairs contribute. Their counts sum to $\sum_{p\in\mathcal J}N_p$ modulo two by expanding $\sum_U q(u)\equiv1\bmod4$. Equation (1) at zero now gives
$$
 4\sum_{p\in\mathcal J} M_p\equiv4q(d)-10+4\tau+\sum_{x\in E}\chi(x)+16\pmod8. \tag{3}
$$

## Extracting the quartic

Write $s=(-1)^S$. Here $\deg S\le4$ because $S=(W+16)/32\bmod2$ on the ten-flat. Indeed the degree-$j$ coefficient of the restricted Walsh transform is $(-2)^j$ times a sign sum over $2^{11-j}$ points, hence is divisible by 64 for $j\ge5$. Write $P_I$ for the coefficient of $S$ on a four-set $I$. Substituting $x=Jz$ in (1), the coefficient of $z^I$ on the right is $16P_I$ modulo 32. Use Boolean multilinear coefficients throughout. Write $e(I)=\sum_{x\in E,\ x_I=1}\chi(x)$ and $v(A)=\sum_{x\in T,\ x_A=1}x$ in the binary field. Let $\sum_{A|D}$ denote the three unordered splits of $I$ into two pairs. Define the following integer, taking binary quantities as zero or one.
$$
 a_I=\sum_{i\in I}2d_i m(I\setminus i)+\sum_{A|D}m(A)m(D)
 -2\sum_{i\ne j\in I}m(\{i,j\})m(I\setminus j)
 -2\sum_{A|D} B(v(A),v(D)).
$$
In the third term the indices $i,j$ run through all twelve ordered choices of distinct elements of $I$. Put $b_I^{(2)}=1$ if $I$ is the union of two members of $\mathcal J$, and zero otherwise. The fixed part of the coefficient is
$$
 C_I=-8a_I+16e(I)+4b_I^{(2)}(e(\varnothing)+16)
 -8\sum_{p\in\mathcal J,\ p\subset I}e(I\setminus p)
 +16\sum_{p\in\mathcal J,\ p\subset I}\sum_{i\in p}m_E(I\setminus i).
$$
Then
$$
 P_I=C_I/16+t b_I^{(2)}
 +\sum_{p\in\mathcal J,\ p\subset I}M_{I\setminus p}\pmod2. \tag{4}
$$

## Coefficient calculation

For the calculation, the coefficient in $n(Jz)$ is $-8$ times
$$
 \sum_{\{u,v\}\subset U}(-1)^{B(u,v)}\prod_{i\in I}(u_i+v_i-2u_iv_i).
$$
Reduce this sum modulo four. Without the sign, terms with no overlap give the first two terms of $a_I$ and the correction $2\sum_{p\subset I}N_{I\setminus p}$ over hyperbolic pairs. Terms with a single overlap give the third term. The corrections from the sign use only disjoint splits modulo two. The empty side has vector sum zero. The four singleton splits each give the same contribution $m_U(I)$ modulo two by the second moments, hence cancel. The remaining splits give the fourth term. In these expansions terms with an empty or singleton side also use $|U|=32$ and the even first counts.

For $(KG)(Jz)$ multiply $\prod_{p\in\mathcal J}(1-2z^p)$ by $\sum_xG(x)\chi(x)(-1)^{x\cdot z}$. With one pair selected, the degree-two terms on its complement give $-8e(I\setminus p)$ and the $L$ correction. Degree-three terms overlapping the selected pair give the final sum in $C_I$. With two pairs selected, the linear terms vanish by (2) and the quadratic terms vanish since $\sum_{A\subset I,\ |A|=2}m_E(A)$ is even for such $I$. The constant term gives $4(e(\varnothing)+16)-16t$. This proves (4).

## Two constraints on the quartic

The relation $3r-16\sigma=w$ implies $r\equiv-\chi\bmod4$. In $r=Hs/8$, the coefficient on a two-set $I$ is half the sign sum on the eight-space with these two coordinates fixed to one. Expanding the sign in monomial factors modulo eight leaves only products of two disjoint quartics covering the eight free variables. Thus
$$
 \sum_{\{A,D\}:\ |A|=|D|=4,\ A\sqcup D=I^c}P_A P_D=b_I\pmod2. \tag{5}
$$
For fixed $t$ this is linear in $M$. Indeed a change in $M_A$ adds quartics $A\cup p$ for all hyperbolic pairs disjoint from $A$. For two such changes, each disjoint product is paired with the product exchanging the two adjoined pairs. Products from a single change cannot be disjoint.

Finally let $\mathrm{AC}_s(z)=\sum_x s(x)s(x+z)$. The second identity for $R^2$ and $Hy=-16\chi H1_U$ yield
$$
 \frac{\mathrm{AC}_s}{16}
 =\frac{-3\chi H1_U+H(1_E-2\,1_L)}8+76\,1_{\{0\}}.
$$
Expanding the coefficient at $I=\{i,j\}$ and reducing modulo two gives
$$
 M_I+(m_E(I)-3b_I)/2+b_I(1+d_i+d_j). \tag{6}
$$
For nonzero $z$ choose $i$ with $z_i=1$. The autocorrelation is twice the sign sum of $S(x)+S(x+z)$ on $x_i=0$. This degree-at-most-three polynomial has cubic part with coefficients $D_A=\sum_{j\notin A} z_j P_{A\cup j}$ for triples $A$ avoiding $i$. The sign sum on nine variables modulo sixteen has only contributions from three disjoint cubic terms. Thus $\mathrm{AC}_s(z)/16\bmod2$ is the sum of $D_A D_B D_C$ over all unordered partitions into three triples. At zero the parity is zero. The binary sum of these evaluations at $e_i,e_j,e_i+e_j$ must equal (6), which supplies the final test.
