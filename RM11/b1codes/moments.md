# Excluding twelve exceptional points in the odd hyperplane case

Use the notation of the odd hyperplane argument at $m=32$ and full polar rank ten. We show that **$E$ cannot have twelve points**. The moment identity forces at least two points with $y=13$, contradicting the nine-flat theorem. This leaves the two cases $(p,B,|E|)=(0,0,16)$ and $(0,1,14)$.

## Matching cubic moments

Use symplectic coordinates with paired indices $i,i'$. Translate the input and change the overall sign so that $\chi=(-1)^q$, $q(x)=\sum_{\text{pairs}}x_ix_{i'}$. These operations just multiply $h$ and $s$ by a common affine sign, preserving their marked sites. Write $J$ for the matrix exchanging each pair. The dual sign $\chi^*$ equals $\chi$. Write
$$
 T=\operatorname{supp}h,\quad U=JT,\quad
 d=\sum_{u\in U}q(u)u
$$
with sums of vectors taken over the binary field. Use $E$ also for the support of the exceptional polynomial.

**Claim.** $U$ and $E+d$ have the same binary moments of all orders through three. In particular $U\mathbin{\triangle}(E+d)$ is a word of $RM(6,10)$ by Reed–Muller duality.

Both sets have even cardinality, vanishing first moments, and matrix $J$ of second moments by the earlier coefficient calculation. For a set $D$ let $m_D(I)=\sum_{x\in D}\prod_{i\in I}x_i$ over the binary field. Recall
$$
 w=\widehat h/2,\quad \alpha=(1-\chi w)/4,\quad
 E=1+\sigma+\binom{\alpha+1}{2}\pmod2.
$$
The cubic coefficient of $\alpha$ modulo two on a triple $I$ is $m_T(I)$. Indeed the cubic coefficient of $w$ is $-4\sum_{a\in T} h(a)\prod_{i\in I}a_i$. In multiplying by $\chi$, linear terms of $w$ are divisible by four since $w\equiv\chi\pmod4$, and quadratic terms with coefficient two modulo four occur only on hyperbolic pairs. Two such pairs cannot overlap in one index. Thus all other contributions on a triple vanish modulo eight.

The degree-seven terms of $E$ come exactly from multiplying disjoint cubic and quartic terms of $\alpha$ modulo two. Indeed $\sigma$ and $\alpha\bmod4$ have degree at most six, $\alpha\bmod2$ has degree four with top terms all unions of two pairs, and two such unions cannot intersect in just one index. This uses the integer binomial expansion from the odd hyperplane argument.

For a triple $I$, $m_E(I)$ is the coefficient of the monomial on its complement plus the degree-eight coefficients on all supersets of that complement. If $I$ uses three different pairs, the only quartic term that fits in its complement uses the other two pairs, leaving the three paired mates of $I$ for the cubic term. No degree-eight term contributes. Hence $m_E(I)=m_U(I)$. For $I=\{i,i',j\}$ a single degree-eight term contributes, and the three ways to select the quartic term give
$$
 m_E(I)+m_U(I)
 =1+\sum_{\{k,k'\}\ne\{j,j'\}}m_U(\{k,k',j\})=d_j .
$$
This is precisely the change of the third moment under translation by $d$, by the known lower moments. This proves the claim. Also $\sum_{e\in E}q(e)e=d$, since on comparing with $U$ each component changes by four copies of itself.

## Coordinates for the twelve points

Suppose $|E|=12$, say $E=\{e_1,\ldots,e_{12}\}$. The points span the ten-space affinely, because their second moment matrix remains nonsingular after any translation. Thus there is exactly one nontrivial affine dependence, their total sum. Put $E_A=\sum_{i\in A}e_i$. For even $D\subseteq\{1,\ldots,12\}$,
$$
 \chi(d+E_D)=-(-1)^{|D|/2}.
$$
To see this, translate $E$ so that $e_{12}=0$. This preserves each even sum and also $d=\sum_{e\in E}q(e)e$. Indeed translation by $v$ adds $v\sum_E q(e)+\sum_E e(e^tJv)=v+v=0$ since $\sum_E q(e)=1$ and the second moment matrix is $J$. Let $N$ have the eleven nonzero translated points as columns. Then $NN^t=J$ and $N\mathbf1=0$. Hence $N^tJN=I+\mathbf1\mathbf1^t$ since both sides fix the even subspace and kill the all-ones vector. This gives $e_i^tJe_j=1$ for distinct $i,j\le11$. Thus $d^tJe_i=1+q(e_i)$ for $i\le11$. Expanding $q(d+E_D)$ adds $r+\binom r2$ to $q(d)$, where $r=|D\setminus\{12\}|$. This is $|D|/2$ modulo two. Even subsets represent each vector twice, in complementary pairs. Since $\sum_x\chi(x)=32$ and $\frac12\operatorname{Re}(1+\mathrm i)^{12}=-32$, we get $\chi(d)=-1$.

Each $u\in U$ now has a unique label $A$ of size $1,3$ or $5$ with $u=d+E_A$, using the original, untranslated $E$. Indeed complementary odd subsets give the only duplications. Let $n_j$ count labels of size $j$, and $p_j$ count those among them with $K(u)=1$, where $K(u)=s(Ju)\chi^*(Ju)$. Thus $\sum n_j=32$, $\sum p_j=p$, $n_1\le12$. We have
$$
 y(x)=\chi(x)w(x)=\tfrac12\sum_{u\in U}K(u)\chi(x+u).
$$
For a label of size $j$, $\chi(e_i+u)=-(-1)^{(j+1)/2}(-1)^{[i\in A]}$. Summing $y$ over $E$ gives
$$
 -84+20k_{13}-8k_{-15}
 =-5n_1+3n_3-n_5+10p_1-6p_3+2p_5.
$$
Consequently
$$
 n_1-n_3=13-5k_{13}+2k_{-15}+(5p_1-3p_3+p_5)/2. \tag{3}
$$
At any $e_i$ with $y(e_i)=13$, exactly three of the 32 summands before division by two are negative. Every singleton label except possibly $\{i\}$ and the $p_1$ positive $K$ labels gives a negative term. Thus $n_1\le4+p_1$ whenever $k_{13}>0$.

## Forcing a pair

By the odd hyperplane argument either $p=0$ or $p=2$. If $p=0$, (3) excludes $k_{13}=0$ by $n_1\le12$ and $k_{13}=1$ by $n_1\le4$. If $p=2$, rewrite the last term in (3) as $-3+4p_1+2p_5$. For $k_{13}\le1$ we would have
$$
 n_1\ge 12-5k_{13}+3p_1+p_5
$$
using $n_3\ge p_3=2-p_1-p_5$. At $k_{13}=1$ this contradicts $n_1\le4+p_1$. At $k_{13}=0$ it forces $n_1=12$, making the symmetric difference in the claim a word of weight 20.

Here is a direct exclusion of weight 20. If a set of 20 points has vanishing binary moments through order three, any affine halfspace cuts out a subset with vanishing moments through order two. A nonempty such subset has size at least eight by Reed–Muller duality and minimum distance. A cut of size ten is impossible. Indeed the affine evaluation rows on those ten points would span a self-orthogonal binary space of dimension at most five, so the points lie on a four-flat. Their six-point complement on that flat would then have vanishing moments through order two, contradicting the same lower bound. Therefore on the affine span of the 20 points, say of dimension $b$, every nonconstant linear functional splits them into eight and twelve. Parseval for their indicator gives $400+16(2^b-1)=20\cdot2^b$, or $2^b=96$, impossible.

This forces $k_{13}\ge2$. For any two distinct frequencies $x,x'$ in the ten-space, orient their characters to agree with $h$ on as many marked sites as possible. The numbers of disagreements are $16-|w(x)|$ and $16-|w(x')|$. The two oriented characters differ precisely on an affine nine-flat. By the preceding theorem their disagreements with each other include at least eight marked sites, so
$$
 |y(x)|+|y(x')|=|w(x)|+|w(x')|\le24 .
$$
This forbids two values of 13, completing the contradiction. The only cases left in the table are $(p,B,|E|)=(0,0,16)$ and $(0,1,14)$. Thus $s=-\chi^*$ on all 32 marked sites in both remaining cases.
