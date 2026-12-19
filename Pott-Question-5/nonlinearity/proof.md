# The eight-input nonlinearity bound with three common linear structures

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Let $F=(B,H)$ on $V=\mathbb F_2^8$ have four output bits in each block. Suppose every component $bB+hH$ with $b\ne0$ is bent. For a map with 240 bent components this form always exists after changing output basis, by [Pott et al., as restated in Fact 1 here](https://arxiv.org/abs/2010.03801).

**Theorem.** If $H$ has three linearly independent common linear structures, meaning directions where its derivative is constant, the nonlinearity of $F$ is at most 64. Equivalently, this holds whenever $H$ factors through at most five linear coordinates after adding an affine map. This places no restriction on $B$ beyond the stated bentness condition.

The directions form a linear space on which the constants are additive. Subtracting a linear extension from $H$ makes a three-dimensional subspace of these directions periods. This operation preserves the assumptions and the nonlinearity. Write $H$ as a map $P:\mathbb F_2^5\to\mathbb F_2^4$ on the quotient.

## Derivatives and fourth moments

Write $D_a$ for the derivative in direction $a$. For each $a\ne0$ in $V$, the counts for $(D_aB,D_aH)$ are independent of the first output at fixed second output, because every Fourier coefficient indexed by $(b,h)$ with $b\ne0$ is zero by the derivative criterion for bentness. Each joint count is even, by pairing $x$ and $x+a$. Thus every count for $D_aH$ is divisible by 32, and every count for $D_aP$ on five inputs is divisible by four.

For a scalar component $f=hP$, $h\ne0$, its weight is even. Indeed, the number of unordered pairs in a fixed nonzero direction on which $f$ changes is even and has the parity of its weight. Hence $\deg f\le4$. Write $k_f(u)=W_f(u)/4$. These values are integral, and Parseval gives $\sum_u k_f(u)^2=64$. If $\operatorname{NL}(F)>64$, then $|k_f(u)|\le3$ since the corresponding eight-variable Walsh coefficients include $8W_f(u)$.

Put $J_f=\sum_u k_f(u)^4$ and $A_f(a)=\sum_x(-1)^{D_af(x)}$. Parseval on the autocorrelation gives $J_f=\frac18\sum_a A_f(a)^2$. If $c_a(v)$ counts $D_aP=v$, orthogonality gives

$$
\sum_{h\ne0}J_{hP}=\frac18\sum_a\left(16\sum_v c_a(v)^2-32^2\right).
$$

At $a=0$ the inner squared count sum is $32^2$. For the other 31 directions it is at least $4\cdot32$ by divisibility. Consequently

$$
\sum_{h\ne0}J_{hP}\ge1920+31\cdot128=5888.
$$

## The degree-four obstruction

For any two scalar components $f,g$ the binary correlation $\sum_x f(x)g(x+a)$ is constant in $a$ modulo two. Indeed, its difference from the value at zero is the parity of the number of unordered pairs in direction $a$ on which both functions change. This number is even by the same divisibility.

If there is a component $f$ of degree four, pick coordinates $(x,t)$ with $x\in\mathbb F_2^4$ such that $f=f_0(x)+tR(x)$, with $f_0$ of odd weight and $\deg R\le2$. To see this, set $v_f=\sum_z z f(z)$ over the binary field. Its entries are the degree-four coefficients missing the respective variables, because the degree-five coefficient is zero. Choose the last basis vector to be the nonzero vector $v_f$.

Write any other component $g=p(x)+tQ(x)$. Here $\deg p\le4$ and $\deg Q\le3$. Correlation at $(a,0)$ gives the constant polynomial in $a$

$$
\sum_x \big(f_0(x)Q(x+a)+R(x)p(x+a)+R(x)Q(x+a)\big).
$$

The second and third sums have degrees at most two and one respectively, since summing over $x$ retains only terms containing all four $x$ variables. The degree-three part of the first sum equals the cubic part of $Q$ by oddness of $f_0$. Thus $\deg Q\le2$. This proves that all quartic parts lie in the span of the quartic part of $f$.

There are seven nonzero masks in the kernel of this quartic-part map. For each such $g$ we have $\deg p\le3$. The same degree count now shows that $Q$ is affine, say $Q(x)=L(x)+c$. Comparing linear parts gives

$$
L(a)=\sum_x R(x)D_a p(x).
$$

Let $u=\sum_x x p(x)$ in $\mathbb F_2^4$. Then $\deg D_u p\le1$. Indeed, the cubic part of $p$ is $\sum_i u_i\prod_{j\ne i}x_j$, whose derivative in direction $u$ has all quadratic terms cancel in pairs. It follows that $L(u)=0$ since $\deg(R D_u p)\le3$. Therefore $\sum_x p(x)Q(x)=L(u)+c\sum_x p(x)=0$ in the binary field. In integer arithmetic

$$
\operatorname{wt}(g)=2\operatorname{wt}(p)+\operatorname{wt}(Q)-2\operatorname{wt}(pQ)\equiv0\pmod4.
$$

## Contradiction

For any even-weight function $g$ on five inputs,

$$
k_g(w)\equiv \operatorname{wt}(g)/2 + w\cdot v_g\pmod2,\qquad v_g=\sum_z zg(z).
$$

This follows by expressing $W_g(w)$ through the weight of $g+w\cdot z$. Thus each kernel component just considered has only even $k_g$, so $J_g=256$ under the assumed peak bound. For a quartic component the parity is nonconstant affine, so exactly 16 entries are odd. More generally, writing $s$ for the number of odd entries and $t$ for the number of entries of magnitude three, one has

$$
J=256+48t-3s,\qquad 8t+s\le64.
$$

Quartics therefore have $J\le496$, giving $\sum_{h\ne0} J_{hP}\le7\cdot256+8\cdot496=5760$, a contradiction. If there are no quartics then each parity is constant, so $s=0$ or $32$ and $J\le352$. This gives at most $15\cdot352=5280$, again a contradiction. $\square$

The unrestricted eight-input case with fewer than three common independent linear structures is outside the theorem. This AI-assisted draft has not been peer reviewed. No priority claim is made.
