# A second exclusion for the completed Maiorana–McFarland class

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

**Theorem.** Write the even integer $n$ as $2^r h$, with $h$ odd. Suppose that $h$ divides $2^k+1$ for some $k\ge1$. A homogeneous rotation-symmetric bent function on $n$ variables of even degree greater than two is outside the completed Maiorana–McFarland class.

In particular this covers every power of two, and every dimension $2p^a$ with $p$ an odd prime, $a\ge1$ and $2$ of even order modulo $p$. In those prime-power half-dimensions the conclusion covers all degrees greater than two, because odd degrees are impossible by the Walsh congruence below. The proof uses the intersection principle of [the companion note](primitive.md), but has no hypothesis on the periods of a diagonal restriction.

## 1. How a derivative determines its own linear part

Use $V=\mathbb F_2^n$ with unit vectors $e_i$, and write $D_a f(x)=f(x+a)+f(x)$. For $J$ a set of indices put $\partial_J=\prod_{i\in J}D_{e_i}$, a product of commuting operators. For an integer $j\ge1$ put
$$
T_j(a)=\sum_{J\subseteq\mathrm{supp}(a),\ |J|=j}\partial_J.
$$
The expansion of translation as $\prod_{i\in\mathrm{supp}(a)}(1+D_{e_i})$ gives $D_a=\sum_{j\ge1}T_j(a)$. Also $T_i(a)T_j(a)=\binom{i+j}{i}T_{i+j}(a)$ because $D_{e_i}^2=0$.

Let $f$ be homogeneous of even degree $d\ge4$, let $H=D_a f$, and let $H_1$ denote the degree-one part of its algebraic normal form. Since each $T_j(a)f$ is homogeneous of degree $d-j$ or zero,
$$
T_{d-2}(a)H
=(d-1)T_{d-1}(a)f+\binom d2 T_d(a)f
=H_1+\text{constant}.
$$

Two consequences will be useful.

* If $H$ is affine, then $H_1=0$, since the left side takes at least two differences. For a bent $f$ no nonzero direction can therefore have affine derivative.
* If $H$ is invariant under translations by a subspace $S$, then $H_1$ is too, because all the difference operators commute with translations.

## 2. A linear map on the quotient

Suppose such a bent function is rotation symmetric and belongs to the completed Maiorana–McFarland class. Then it admits a subspace $U$ of dimension $n/2$ on every coset of which it is affine. Let $I$ be the intersection of all rotations of $U$, and $S$ their sum. Both are invariant under rotation $\rho$, and $I\subseteq S$. The intersection principle in Lemma 1 of the companion note gives $\dim I\ge3$ and a rotation-equivariant bijection
$$
\pi:V/S\longrightarrow I^*,\qquad
\pi(x+S)(a)=D_a f(x).
$$

For each $a\in I$, the linear part of $D_a f$ factors through $V/S$ by Section 1. It depends linearly on $a$ by the displayed formula. Thus it defines a rotation-equivariant **linear** map $L:V/S\to I^*$, since taking linear parts commutes with a coordinate permutation. In particular
$$
L(e_i+S)=\pi(e_i+S)+\pi(0+S).
$$
This holds because at a unit vector all terms of degree greater than one vanish.

Let $\tau=\rho^{n/2}$ and $D=\ker(1+\tau)=\operatorname{im}(1+\tau)$, the vectors with equal opposite coordinates. We claim that the image of $L$ cannot be fixed pointwise by $\tau$.

Indeed otherwise every $\pi(e_i+S)$ is fixed by $\tau$, since $\pi(0+S)$ is fixed. Equivariance and injectivity give $e_i+S=\tau e_i+S$ for every $i$. Thus $D\subseteq S$. Now $\tau$ is trivial on $V/S$, hence on $I^*$ by surjectivity, so $I\subseteq D$.

For $a\in I$, the support of $a$ is then a union of opposite pairs. On functions factoring through $V/S$, the operators $D_{e_i}$ and $D_{\tau e_i}$ agree because $e_i+\tau e_i\in S$. Thus, with $t$ formal,
$$
\prod_{i\in\mathrm{supp}(a)} (1+t D_{e_i})=1
$$
on these functions, since each paired factor is a square and $D_{e_i}^2=0$. The coefficient of $t^{d-2}$ acting on $D_a f$ is zero. By Section 1 this means its linear part is zero. This holds for every $a\in I$, so $L=0$. The unit-vector formula and injectivity of $\pi$ would give $e_i\in S$ for all $i$, contradicting $\dim I\ge3$. This proves the claim.

## 3. The cyclic module obstruction

Put $N=2^r$. Extend scalars to a splitting field of $X^h-1$. The shift on $V$ is cyclic with polynomial $X^n-1=(X^h-1)^N$. Thus there is a single Jordan block of size $N$ at each $h$-th root $\lambda$. Rotation-invariant subspaces split into their generalized eigenspaces. Write $i_\lambda,s_\lambda$ for the dimensions contributed there by $I,S$, respectively. Then
$$
i_\lambda\le s_\lambda,\qquad
i_{\lambda^{-1}}=i_{\lambda^{2^k}}=i_\lambda,
$$
where the second equality uses binary Frobenius invariance and the first equality on the right uses the hypothesis on $h$.

The $\lambda$-part of $V/S$ has dimension $N-s_\lambda$ and the $\lambda$-part of $I^*$ has dimension $i_{\lambda^{-1}}$, since the dual action uses inverse transpose. As $L$ is equivariant and linear its image on that part has dimension at most
$$
\min(N-s_\lambda,i_\lambda)\le N/2.
$$
Consequently $X^{n/2}-1=(X^h-1)^{N/2}$ annihilates its image, so $\tau$ fixes the entire image. This contradicts Section 2 and proves the theorem. $\square$

## 4. Odd prime-power half-dimensions

**Corollary.** Let $p$ be any odd prime and $a\ge1$. A homogeneous rotation-symmetric bent function on $2p^a$ bits has even degree. If $2$ has even order modulo $p$ and the function is in the completed Maiorana–McFarland class, it is quadratic.

Put $m=p^a$. Odd homogeneous degree would force the function to vanish on $D$ since no monomial is fixed by the half-turn and paired monomials agree there. As $D=D^\perp$, character orthogonality gives
$$
\sum_{u\in D}W_f(u)=2^m\sum_{x\in D}(-1)^{f(x)}=2^{2m}.
$$
Each term must therefore equal $+2^m$. In particular $W_f(0)=+2^m\equiv2\pmod p$ by repeated use of Fermat's congruence. Only the four inputs of period dividing two contribute to this sum modulo $p$, because the rotation by two places has order $p^a$. The two constant words contribute $+1$ each, and the two alternating inputs have equal signs. The residue would be $0$ or $4$, impossible for every odd prime.

If $2$ has even order modulo $p$, it has even order modulo $p^a$ too. Raising it to half that order modulo $p^a$ gives $-1$, the unique element of order two, since $p$ is odd and $p^a\mid(x-1)(x+1)$ forces $p^a$ to divide one of the factors. Thus the theorem applies. Constant and affine functions are never bent in positive even dimension. $\square$

This is a partial result on the Stănică–Maitra conjecture. It leaves open functions outside the completed Maiorana–McFarland class. This AI-assisted research draft has not been peer reviewed. No priority claim is made.
