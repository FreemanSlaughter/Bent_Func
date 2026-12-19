# Rank bounds in diagonal and transverse directions

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Let $f$ be a homogeneous rotation-symmetric bent quartic on $V=\mathbb F_2^{14}$, and $T$ its alternating four-form. Write $C_a=T(a,\cdot,\cdot,\cdot)$ and
$$
r(a)=14-\dim\{x:T(a,x,\cdot,\cdot)=0\}.
$$
Let $e$ be the all-ones word, $\tau$ the half-turn and $D=\{(x,x)\}$ the diagonal. Then

* $r(a)\ge10$ for $a\in D\setminus\{0,e\}$,
* $r(a)\ge5$ whenever $(1+\tau)a\notin\{0,e\}$,
* $2r(a)\ge r(e)$ whenever $(1+\tau)a=e$.

These three bounds use no search.

## The opposite-pair form

Identify $D$ with $L=\mathbb F_2^7$ and denote its all-ones vector by $h$. Let $p(u,v)=u+v$. By page 2 of [the fourteen-variable note](../fourteen.pdf), there is a cyclic alternating four-form $\Omega$ on $L$ such that
$$
T((x,x),(y,y),(z,z),a)=\Omega(x,y,z,p(a)).
$$
Its restriction to the even-weight subspace $W$ is nonzero because wedging with the polar form of the diagonal restriction yields a nonzero volume form there.

**Lemma.** For $s\in L\setminus\{0,h\}$, the alternating three-form $\Omega(s,\cdot,\cdot,\cdot)$ on $W$ has radical of dimension at most one.

Write $W=Y\oplus Z$ for the two nonisomorphic dual three-dimensional simple modules of the order-seven cyclic group. This follows by factoring $X^7+1$ over $\mathbb F_2$. Both volume forms are invariant, so $\Lambda^2 Y\simeq Y^*\simeq Z$ and $\Lambda^2 Z\simeq Z^*\simeq Y$. The components of $\Omega|_W$ of bidegree $(3,1)$ and $(1,3)$ vanish since neither simple module has a nonzero invariant linear form. Thus $\Omega|_W$ is a nonzero invariant pairing between $\Lambda^2 Y$ and $\Lambda^2 Z$. Its kernels are invariant, so the pairing is nonsingular.

In dimension three over $\mathbb F_2$, changing a basis by $P$ changes the basis of complementary pairs by $P^{-t}$ since $\det P=1$. Consequently we can choose bases of $Y,Z$ such that, in their dual bases $y_i^*,z_i^*$,
$$
\Omega|_W=\sum_{1\le i<j\le3} y_i^*\wedge z_i^*\wedge y_j^*\wedge z_j^*.
$$
Put $\omega=\sum_i y_i^*\wedge z_i^*$. The three-form $\Omega(h,\cdot,\cdot,\cdot)|_W$ can have only pure $Y$ and pure $Z$ volume terms. Indeed an invariant mixed term would give a nonzero homomorphism from $\Lambda^2Y$ to $Z^*$ or from $\Lambda^2Z$ to $Y^*$, impossible by the module identifications above.

Write $s=\delta h+t$ with $t=(y,b)\in Y\oplus Z$ nonzero. Suppose $v=(u,c)\in W$ is in the radical of the three-form in the lemma. Contracting the displayed four-form twice gives
$$
\Omega(t,v,\cdot,\cdot)|_W
=\omega(t,v)\omega+\omega(t,\cdot)\wedge\omega(v,\cdot).
$$
The contribution from $\delta h$ has no mixed terms. The mixed coefficients of $\Omega(s,v,\cdot,\cdot)|_W$ therefore give, with rows indexed by $Z$ and columns by $Y$,
$$
\omega(t,v)I_3 + y c^t + u b^t=0.
$$
The two outer products have combined rank at most two, forcing $\omega(t,v)=0$ and $y c^t=u b^t$. When $y,b$ are both nonzero this forces $v\in\langle t\rangle$. If $y\ne0$ and $b=0$, it gives $c=0$. The pure $Z$ component then gives $y\wedge u=0$, again implying $v\in\langle t\rangle$. The case $y=0$ is symmetric. This proves the lemma.

## Consequences

When $p(a)\notin\{0,h\}$, restriction of $C_a$ to the even-weight diagonal has rank at least five by the lemma. Restriction cannot increase rank.

Now let $a=(s,s)$ with $s\notin\{0,h\}$. The image of $D$ in $V/\operatorname{rad} C_a$ has dimension at least five. Indeed, if $(x,x)\in\operatorname{rad} C_a$ with $x\in W$, then $\Omega(s,x,y,z)=0$ for all $y,z\in W$, by taking two more directions $(y,y)$ and $(0,z)$. The lemma bounds the kernel on $W$ by one dimension. Since $\tau$ fixes $a$, it preserves $C_a$. On the quotient $1+\tau$ has square zero and image precisely the image of $D$. The quotient therefore has dimension at least ten.

Finally if $p(a)=h$, then $C_e=C_a+C_{\tau a}$. The two summands have equal rank by symmetry, proving the last bound by subadditivity.

## A uniform lower bound

Combining the preceding proof with [the computer-assisted bound](radical14.md) $r(e)\ge9$ gives the stronger conclusion
$$
r(a)\ge6\qquad\text{for every } a\ne0.
$$

Put $R_a=\operatorname{rad} C_a$ and let $d$ denote rotation by two positions. By the preceding bounds it suffices to rule out $a$ outside $D$ with $r(a)=5$. Suppose such a direction exists.

**Case 1.** Suppose $s=p(a)\ne h$. Since the restriction to the even-weight diagonal already has rank at least five, this diagonal surjects onto $V/R_a$. Hence some $v\in W$ has $(h+v,h+v)\in R_a$. In particular
$$
\Omega(s,h+v,\cdot,\cdot)|_W=0.
$$
The term $\Omega(s,h,\cdot,\cdot)|_W$ has only pure components. Consequently the mixed matrix equation in the lemma still holds for $v$. Writing $s=\delta h+t$ with $t=(y,b)$ as in the lemma, if both $y,b$ are nonzero this gives $v\in\langle t\rangle$. If $b=0$, the added term has no pure $Z$ component, so the proof using $y\wedge u=0$ still applies. The case $y=0$ is symmetric. Thus $v\in\langle t\rangle$. The lemma's radical on $W$ has dimension exactly one since the restriction has rank exactly five. Its radical must therefore equal $\langle t\rangle$. Since $W$ maps onto $V/R_a$ under the diagonal embedding, $(v,v)\in R_a$. This gives $e\in R_a$, or equivalently $a\in R_e$.

However $R_e$ is shift invariant of dimension at most five. On $R_e$ the map $1+\tau$ has square zero, so its image has dimension at most two and is invariant under $d$. Such a subspace lies in the fixed plane of $d$ because its other simple modules have dimension three. This contradicts $(1+\tau)a=(s,s)$ with $s\notin\{0,h\}$.

**Case 2.** Suppose $p(a)=h$. If $da=a$, then $R_a$ is $d$-invariant and contains the nonzero fixed word $a$. The quotient has fixed part of dimension at most one, and every other simple constituent has dimension three. Its dimension cannot be five.

We may therefore assume $da\ne a$. For each $1\le j\le6$, the word $a+d^j a$ is a nonzero diagonal word. Its seven diagonal coordinates sum to zero since $d$ preserves each parity layer and the sum on that layer cancels. It differs from $e$, so
$$
10\le r(a+d^j a)\le r(a)+r(d^j a)=10.
$$
The radical of $C_{a+d^j a}$ contains $R_a\cap R_{d^j a}$, which has dimension at least four. Equality of the ranks therefore gives equality of these subspaces. Since an alternating contraction contains its own direction in the radical, $a+d^j a\in R_a$. The span of these diagonal differences is a nonzero $d$-invariant subspace of the even-weight diagonal. It has dimension at least three, so the image of $D$ in $V/R_a$ has dimension $k\le4$.

The map $x\mapsto(x+R_a,\tau x+R_a)$ has rank at most $5+k$. Indeed adding the first component to the second gives $((1+\tau)x)+R_a$ there. Its kernel $R_a\cap R_{\tau a}$ lies in $R_e$. Thus
$$
9\le r(e)\le\operatorname{rank}\big(x\mapsto(x+R_a,\tau x+R_a)\big)\le5+k\le9.
$$
Consequently $k=4$ and $R_e=R_a\cap R_{\tau a}$. In particular $e\in R_a$, in addition to the at least three independent even-weight diagonal differences. This gives $k\le3$, a contradiction.
