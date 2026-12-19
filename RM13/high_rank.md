# A support bound and the rank-twelve exclusion

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Use the mixed-residue notation $t=W/4=b+2q+4p\pmod 8$ on thirteen bits, where $b$ is the nonconstant affine parity of $t$, and $E,O$ are its zero and one hyperplanes. Write $r$ for the common polar rank of $q$ on these hyperplanes. We show $r\ne12$.

**A support lemma.** Compute over $\mathbb F_2$. For a Boolean polynomial $R$ on $k$ bits of degree $h$ with leading homogeneous part $D$, form the linear maps $M_j$ from squarefree degree-$j$ forms to degree-$(j+h)$ forms by multiplying by $D$ and deleting products with repeated variables. Then
$$
 |\operatorname{supp}R|\ge\sum_{j=0}^{k-h}\operatorname{rank} M_j.
$$
Indeed $M_j u$ is the top possible degree part of the Boolean product $Ru$ for $u$ homogeneous of degree $j$, because repeated variables lower the degree upon multilinearization. Choose forms whose images give a basis in each degree. Their products by $R$ are independent by taking the highest degree in any proposed relation, and are all supported on $\operatorname{supp}R$.

**Application.** Assume $r=12$ and choose the twelve free coordinates so that the quadratic part on both hyperplanes is $D_1$ where
$$
 D_d=\sum_{|I|=d}\prod_{i\in I}x_{2i-1}x_{2i}, \qquad I\subseteq\{1,\dots,6\}.
$$
By the integer lift of the quadratic bit, $p$ on each hyperplane has degree-four part exactly $D_2$. Indeed, $(t-b)/2$ has degree at most three modulo four and the lift of $q$ contributes $-2$ times all pair products of its monomials. Thus on $E$ the indicator $(1+q)p$ has leading part $D_3$, since each triple occurs three times. On $O$ the indicator $p+q$ has leading part $D_2$. The ranks in the support lemma are as follows.

| Leading part | Ranks in increasing degree | Sum |
|---|---|---:|
| $D_3$ | 1, 12, 65, 208, 65, 12, 1 | 364 |
| $D_2$ | 1, 12, 66, 220, 494, 220, 66, 12, 1 | 1092 |

The companion script computes these small binary ranks directly. Put $\alpha=\Pr_E(q=1)$, $\epsilon=\Pr_E(q=0,p=1)$ and $\gamma=\Pr_O(p\ne q)$. The quadratic bias formula gives $\alpha\ge63/128$, while $\epsilon\ge364/4096$ and $\gamma\ge1092/4096$. On $E$, the cap 24 drops to 22 for $q=1$ and to 20 for $q=0,p=1$. On $O$, the cap 23 drops to 21 for $p\ne q$, since $t$ is then congruent to $3$ or $5$ modulo eight. Hence
$$
 \begin{aligned}
 81&=(576-\mathbb E_E t^2)+(529-\mathbb E_O t^2)\\
 &\ge 92\alpha+176\epsilon+88\gamma\\
 &\ge \frac{92\cdot2016+176\cdot364+88\cdot1092}{4096}
 =\frac{10801}{128}>81.
 \end{aligned}
$$
This excludes rank twelve.
