# A test for the remaining cubic case

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

Let $F$ be a quadratic $(14,6)$-bent map, for instance the [example](quadratic14.py) where [only the cubic case remains](reduction.md). Write $\Delta_a f(x)=f(x+a)+f(x)$ and $P_F(a,b)=\Delta_a\Delta_b F(0)$.

## Test for a fixed cubic

For any $g$ of degree at most three, $(F,g)$ is bent if and only if for every $a\ne0$ some $b$ satisfies
$$
 P_F(a,b)=0,\qquad \Delta_a\Delta_b g(x)=1\quad\text{for all }x .
$$
In particular a cubic part whose third derivative $T$ has
$$
 \ker P_F(a,\cdot)\ \cap\ \{b:T(a,b,\cdot)=0\}=\langle a\rangle
$$
for even one $a\ne0$ can be rejected without searching the lower terms.

**Proof.** Write $q=\Delta_a g$, a quadratic, and let $R$ be the radical of its polar. The map $b\mapsto\Delta_b q(0)$ is linear on $R$. A quadratic is balanced precisely when this functional is nonzero. In fact the squared sign sum of $q$ is $2^{14}$ times the sign sum of that functional over $R$, by summing the autocorrelation over all differences. The derivative $\Delta_a(g+u\cdot F)$ has the same radical, and its functional is shifted by $u\cdot P_F(a,\cdot)$ on $R$. All shifts are nonzero precisely when the functional is outside the row span of $P_F(a,\cdot)|_R$. By duality this means it is one somewhere on $R\cap\ker P_F(a,\cdot)$. The derivative characterization of bentness proves the criterion. The claimed rejection follows since $\Delta_a\Delta_a=0$.

## Cubics with a linear factor in the highest-degree part

Suppose $g=hq+r$, with $h$ a nonzero linear bit and $q,r$ of degree at most two. On $H=\ker h$, the polar of $q|_H$ must have **rank at most six** for any extension.

Choose $e$ outside $H$. For each $u$ in the six-dimensional output dual, restrict $g+u\cdot F$ to $H$ and $e+H$, identifying both with $H$. The restrictions are quadratic. Their two Walsh transforms at a shared frequency have sum and difference of magnitude 128 by bentness. Thus one transform is zero and the other has magnitude 128. Each has exactly half the frequencies in its support by Parseval.

For a quadratic on $H$, the support of the Walsh transform consists of those linear forms agreeing on the radical with the functional $b\mapsto\Delta_b q(0)$ of that quadratic. This follows by the sign-sum argument above after adding a linear form. Consequently the two restrictions have complementary affine hyperplanes as supports, and the same one-dimensional radical, with nonzero vector $b_u$. Subtracting their polars shows $b_u$ belongs to the radical of $q|_H$.

All 64 vectors $b_u$ are distinct. Otherwise for $u\ne v$ with the same $b$, subtracting the two first-half polars gives $P_{(u+v)\cdot F}(b,H)=0$. Nonsingularity forces $P_{(u+v)\cdot F}(b,e)=1$. Yet complementary supports require the two half-derivatives in direction $b$ to differ by one for each of $u,v$. Adding those two differences gives $P_{(u+v)\cdot F}(b,e)=0$, a contradiction. A radical with 64 distinct nonzero vectors has dimension at least seven, leaving rank at most six on the 13-dimensional space $H$.

This excludes a family of candidate cubic parts. It does not exclude general cubics or those satisfying the rank bound.
