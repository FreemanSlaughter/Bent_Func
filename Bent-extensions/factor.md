# Excluding cubic parts with a linear factor

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

**Theorem.** Let $F$ be a quadratic binary vectorial bent function. If $F$ has a bent extension by $g=hq+r$, where $h$ is linear and $q,r$ have degree at most two, then $F$ has a quadratic bent extension. In particular this entire class is impossible for the quadratic $(14,6)$ map whose fiber of degree eleven rules out quadratic extensions. There is no restriction on the rank of $q$.

### A criterion for replacing a cubic by a quadratic

Put $T(a,b,c)=\Delta_a\Delta_b\Delta_c g(0)$, the alternating trilinear part of $g$. Suppose some cubic $p$ with the same trilinear part satisfies
$$
 T(a,b,\cdot)=0\quad\Longrightarrow\quad\Delta_a\Delta_b p(0)=0 .
$$
Then $g+p$ is a quadratic extension. Indeed, by the [derivative test](cubic-tests.md), each nonzero $a$ has some $b$ with $P_F(a,b)=0$ and $\Delta_a\Delta_b g$ identically one. Thus $T(a,b,\cdot)=0$. The second derivative of $p$ is constant on this pair, hence identically zero. The same pair witnesses the derivative test for $g+p$. The third derivative of $g+p$ vanishes, proving the claim.

### Proof of the theorem

Assume $h\ne0$. Write $V=H\oplus\langle e\rangle$, with $H=\ker h$ and $h(e)=1$. Let $B$ be the polar of $q|_H$, and let $R$ be its radical. Choose a quadratic $Q$ on $H$ with polar $B$, constant term zero and $Q|_R=0$. This is possible since a quadratic with zero constant term is linear on the radical of its polar, so this restriction can be subtracted by extending the linear function to $H$.

Set $p(x+t e)=t Q(x)$ for $x\in H$ and $t\in\mathbb F_2$. The difference $p+g$ has degree at most two because $Q(x)+q(x+e)$ is affine in $x$. For $a=x+t e$ and $b=y+s e$,
$$
 T(a,b,z+w e)=t B(y,z)+s B(x,z)+w B(x,y).
$$
If this is zero for all $z,w$, then $B(x,y)=0$ and $ty+sx\in R$. Consequently
$$
 \Delta_a\Delta_b p(0)=t Q(y)+s Q(x)+(s+t)B(x,y)=Q(ty+sx)=0.
$$
The criterion completes the proof. For a general quadratic map the derivative test used here has the same proof in every dimension.

### Consequences for support

The support dimension of an alternating trilinear form is the codimension of its radical. On at most five variables every alternating trilinear form has a linear factor. In dimension five, contraction with a volume form identifies alternating three-forms with bivectors. The latter have normal form $0$, $e_1\wedge e_2$, or $e_1\wedge e_2+e_3\wedge e_4$. Each corresponding three-form is divisible by the fifth dual coordinate. Lower dimensions follow by adjoining unused coordinates and restricting back.

More generally, direct sums of such forms on disjoint sets of linear coordinates also satisfy the criterion. The vanishing of $T(a,b,\cdot)$ holds separately on each summand, so the sum of their correcting functions works. In particular the split six-dimensional form $x_1x_2x_3+x_4x_5x_6$ is excluded. The [support calculation](support.md) strengthens this lower bound to eight for the specified map.
