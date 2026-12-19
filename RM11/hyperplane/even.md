# Equality at 32 when the transform is divisible by 16

Assume $m=32$ on a ten-dimensional frequency hyperplane with all $P=W/16$ odd. As in the threshold argument, write $P=s(3-4t)$, $\widehat\sigma=8P$ and $S=\widehat s$. Suppose $S=16r$ for an integer vector $r$. Then **the quadratic $Q=r\bmod2$ has weight 384 and polar rank four**. This section treats rank two. The next treats rank six.

Indeed $M=|\operatorname{supp}\sigma|=560$. The earlier identities become
$$
 \sum(r-2\sigma)^2=448,\qquad \sum(r-3\sigma)^2=304.
$$
The first sum is at least the weight $w$ of $Q$. The second is at least the size of the symmetric difference of $\operatorname{supp}Q$ and $\operatorname{supp}\sigma$, hence at least $560-w$. Thus $256\le w\le448$. The quadratic weight formula leaves only 256, 384 and 448, with respective ranks two, four and six.

## Rank two is impossible

At weight 256 the set $A=\operatorname{supp}Q$ is an affine eight-flat. The second inequality above becomes equality. Thus $A\subseteq\operatorname{supp}\sigma$, and $\varepsilon=r-3\sigma$ vanishes on $A$. In fact, the $304$ sites in $\operatorname{supp}\sigma$ outside $A$ already use the entire squared norm.

Translate the origin into $A$. On the other side of the transform this multiplies $s$ and $P$ by the same character, preserving their relation. Now $A$ is a linear space. Since
$$
 \widehat\varepsilon=64s-24P=-8s+96st,
$$
orthogonality gives, on every coset $C$ of the two-space $A^\perp$,
$$
 0=\sum_C\widehat\varepsilon=-8\sum_C s+96\sum_C st .
$$
The sum of four signs has magnitude at most four, so $\sum_C s=12\sum_C st$ forces both integer sums to vanish. Hence $\sum_C P=0$ as well. Every character indexed by a point of $A$ is constant on each $C$. Walsh inversion of $\widehat\sigma=8P$ gives $\sigma=0$ on $A$, contradicting $A\subseteq\operatorname{supp}\sigma$.
