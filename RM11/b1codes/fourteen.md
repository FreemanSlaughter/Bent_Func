# Restrictions on fourteen exceptional points

Continue the odd hyperplane case at $m=32$ with the cubic moment notation. Suppose $|E|=14$. Then $p=0$, $B=1$, so
$$
 -2y(x)=\sum_{u\in U}\chi(x+u),\quad
 \chi(x)=(-1)^{q(x)},\qquad
 d=\sum_{e\in E}q(e)e=\sum_{u\in U}q(u)u.
$$
Here $q$ is the standard sum of five hyperbolic pairs. We show $k_{-15}=0$, hence $k_{-11}=1$. Also, in two of the three affine types of $E$, a value of $13$ must occur.

## The three types

Let $N$ have the points of $E$ as columns. Its row space has nonsingular Gram matrix $NN^t=J$ and is orthogonal to the all-ones vector $\mathbf1$. The code $R$ of affine dependencies is the orthogonal complement of the span of these rows and $\mathbf1$. Thus $R$ has dimension three, consists of even words, and contains $\mathbf1$. Its radical is exactly $\langle\mathbf1\rangle$, since the rows of $N$ span a nondegenerate space. Write $R=\langle\mathbf1,r,s\rangle$ with $r\cdot s=1$.

Label each point by the corresponding pair of bits in $(r,s)$. All four class sizes are odd, since both rows are even and their intersection is odd. The sum of any two sizes is at least four, since every two-class union is a nonzero affine dependency and the points are distinct. Thus the sizes up to order are
$$
 (1,3,3,7),\qquad(1,3,5,5),\qquad(3,3,3,5).
$$
Every permutation of the four labels is affine on two bits. It follows that the sizes determine $R$ up to coordinate permutation. For a fixed $R$, translate the last point to zero. The rows of $N$ are then a symplectic basis of the ten-dimensional subspace of $R^\perp$ with last bit zero. Thus all choices are equivalent by affine symplectic transformations.

Both $q(d)$ and the multiset of sums $\sum_{e\in E}a_e\chi(e+u)$ over all $u$, with weights carried along with their points, are invariant under those transformations. Translation preserves $d$ by the calculation in the twelve-point argument and just permutes the sums. For a symplectic linear map $L$ write $q(Lx)=q(x)+x^tJc$ for a vector $c$. Comparing the sums of the signs over the whole space gives $q(c)=0$ since the sum is $32$. Hence $q(Lx)=q(x+c)$, which also permutes the sums. The vector $d$ changes to $L(d+c)$ by $NN^t=J$, so its quadratic value stays fixed.

## Short enumeration

When the first class has size one, give its point weight three and give the other points weight one. The following counts use all 1024 choices of $u$ for the weighted sum. The script `fourteen.py` chooses a symplectic basis by successive orthogonal complements of pairs and computes all counts by integer arithmetic.

| Class sizes | $q(d)$ | $-10$ | $-2$ | $6$ | $14$ | Sum of 32 largest |
|---|---:|---:|---:|---:|---:|---:|
| $1,3,3,7$ | 0 | 64 | 576 | 384 | 0 | 192 |
| $1,3,5,5$ | 1 | 61 | 585 | 375 | 3 | 216 |
| $3,3,3,5$ | 0 | — | — | — | — | — |

If $y$ never equals 13 on $E$, then its values there are $-7,-15$. In either of the first two types, summing $-2y$ with the displayed weights would require at least $14\cdot16=224$, exceeding even the sum of the 32 largest values. Thus a 13 must occur in these types.

A 13 and a $-15$ cannot coexist. The corresponding signed characters on $T$ disagree with $h$ at three and one points respectively, since $w=\widehat h/2$. Their disagreement set, of size at most four, is the intersection of $T$ with an affine nine-flat. Such an intersection has at least eight points by the nine-flat bound.

Finally if $y(e)=-15$ then precisely one $u_0\in U$ has $q(e+u_0)=1$. Taking a binary first moment gives
$$
 u_0=\sum_{u\in U}q(e+u)u=d+e
$$
by the vanishing first moments and second moment matrix $J$ of $U$. Thus $q(d)=1$, impossible in the last type. This proves the claim.

## The position of a 13

Two distinct values of 13 would give a disagreement set of size at most six. Thus $k_{13}\le1$. In the first two types this unique 13 cannot be in a size-three class. To see this, suppose it occurs there and repeat the enumeration with adjusted weights. In type $(1,3,3,7)$ put weight $-1$ on the 13 and one everywhere else. In type $(1,3,5,5)$ put weight $-1$ on the singleton, $-3$ on the 13 and one elsewhere. Permutations within classes and exchanges of classes of equal size preserve the model up to affine symplectic transformations. The sum of the 32 largest values is 200 for both choices by the same checker. But the required weighted sums of $-2y$ are 208 and 232 respectively.

Whenever $y(e)=13$, let $f$ be the unique point with $y(f)=-11$. Put $v=e+f$. In the formula $-2y(x)=\sum_U\chi(x+u)$ there are three positive terms at $e$ and five negative terms at $f$. Their index sets are disjoint, since the set where $\chi(e+u)=\chi(f+u)$ has at least eight sites by the nine-flat bound. Thus this affine halfspace meets $U$ in exactly eight sites. They span at least five dimensions by the nine-flat equality test, since $U=JT$. Moreover
$$
 q(d+v)=q(d).
$$
Indeed for each of the three positive terms at $e$, $q(e+u)=q(f+u)$ gives $(e+u)^tJv=q(v)$. The sum of these three vectors $e+u$ is $d$, by the same binary first moment computation as above applied to $1+q(e+u)$. Summing proves the identity.
