# Additional exclusions for the linear residue in twelve variables

Retain the notation of the first note. Suppose $f$ on 12 variables is balanced with Walsh peak at most 72, $8\mid W$, $Q=W/8\bmod 2$ linear, and both $r_0,r_1$ quadratic. Here they may have different polar forms. Denote their polar ranks by $2s,2r$ respectively. The following necessary conditions further narrow the cases in [iis:2612.00967, §5](https://isitsolved.com/journal/2612.00967/unrestricted-codimension-5-degree-barrier-deg-f-2n-5-kasami).

**Claim.** Necessarily $r=5$, and either $r_0=0$ or $r_0$ has weight 512 and rank two.

As before $Q$ cannot vanish. Write $d=D/4096$, $u=S/4096$, so
$$d+u\le16\cdot2^r-32,\qquad d\ge1+7\operatorname{wt}(r_0)/16.$$
Define parities $H_0=(W_0-16r_0)/32\bmod2$ and $H_1=G/32\bmod2$. Both have degree at most four, by summing over 5-flats as in the degree bound. For $H_0$, the weight of a quadratic on a 5-flat is divisible by four. Each one of $H_1$ costs $3/4$ in $u$. Each one of $H_0$ off the support of $r_0$ costs at least $3/4$ in $d$.

Set $P=H_0+H_1$ modulo two. On any 4-flat $A$,
$$\sum_A P\equiv [r_0|_A\text{ has rank four}]+[r_1|_A\text{ has rank four}]\pmod2.$$
Indeed the sum of $W_0+W_1$ on $A$ is divisible by 64 by applying the flat identity to $A\times\mathbb F_2$. The two terms $16r_0$ and $8(-1)^{r_1}$ each contribute 32 modulo 64 precisely at rank four, by the elementary quadratic weight formula.

## Two moment estimates

On a nondegenerate $2k$-flat for $r_1$ where $r_0$ has rank below four, $P$ has degree at most four, with top part in symplectic coordinates equal to
$$\sum_{1\le i<j\le k} x_i y_i x_j y_j.$$
Indeed a coordinate 4-flat is nondegenerate exactly when it uses two complete pairs. Thus on a nondegenerate 6-flat its weight is at least eight, and on a nondegenerate 8-flat its weight is at least 46.

Here are details of these bounds. For the support of any degree-$a$ polynomial in $b$ variables, binary moments below order $b-a$ vanish, and at order $b-a$ each moment is the complementary top coefficient. This follows by summing each monomial over the entire binary cube. In six variables the matrix of second moments is therefore symplectic of rank six. The coordinate evaluation rows have rank six and the all-ones row is orthogonal to them and itself. Thus the length is at least eight.

In eight variables all moments through order three vanish. The Gram matrix of the squarefree quadratic evaluation rows has entries one exactly for disjoint coordinate pairs whose union is two complete symplectic pairs. The four whole-pair rows give $I+J$ with $J$ the all-ones matrix. The other 24 rows form a permutation matrix since each pair from two distinct blocks has unique complementary mates. The rank is therefore 28. No affine relation can hold on the support. Otherwise multiplying it by a linear form with independent linear part would give a nonzero combination of quadratic rows lying in the radical, contradicting full rank. Thus the nine affine evaluation rows span a totally isotropic space in the orthogonal complement of the nonsingular quadratic span. The length is at least $28+2\cdot9=46$.

## Excluding $r\le4$

Any nonzero $r_0$ has weight at least 512, forcing $d\ge225$. Hence $r\le4$ requires $r_0=0$. Then $d+u\ge(3/4)\operatorname{wt}(P)$. For $r=4$ partition into eight nondegenerate 8-flats to get $d+u\ge276>224$. For $r=3$ use 32 nondegenerate 6-flats to get $d+u\ge192>96$. For $r=2$ use 128 nondegenerate 4-flats, each containing an odd number of ones, giving $d+u\ge96>32$. The other ranks violate $d\ge1$.

## Excluding higher ranks on the zero slice

Take $r=5$. If $\operatorname{wt}(r_0)\ge768$, then $d\ge337$ and $u\le143$. Thus $H_1$ has weight below 192. A nonzero word in $RM(4,11)$ below 192 is the indicator of a 7-flat. This is the minimum-weight case of the Kasami–Tokura gap, also proved in the cited preprint, §3.

On any flat avoiding $H_1$'s support, $G\in\{0,\pm64\}$. Each zero costs one unit in $u$. The six-flat argument forces at least one zero on each nondegenerate 6-flat and at least nine on each nondegenerate 8-flat. In fact there are at least ten on each such 8-flat, since $G$ sums to a multiple of 128 there by the flat identity and the quadratic sign formula.

If $H_1$ has weight 128, choose two independent affine equations defining part of its support. The opposite half of the first equation and the part satisfying the first and violating the second give disjoint flats of dimensions ten and nine avoiding the support. Their polar ranks are at least eight and six respectively, because restriction to a hyperplane costs at most two ranks. Partition the first into four nondegenerate 8-flats and the second into eight nondegenerate 6-flats. Thus $u\ge96+40+8=144$, impossible.

If $H_1=0$, on each of two complementary translates of a nondegenerate ten-space the zero indicator of $G$ has degree at most six. This follows by summing over 7-flats, where the sums of $W_1$ and $8\alpha$ are divisible by 128. Its top part consists of all products of three complete symplectic pairs by the 6-flat congruence. Thus the fourth moments again correspond to two whole pairs. The quadratic Gram matrix now has rank $40+4=44$, since $I+J$ of size five has rank four. The eleven affine evaluation rows are independent. Indeed the unique quadratic relation in the radical is represented by the full symplectic form of rank ten, whereas multiplying a nonconstant affine relation by an independent linear form would give a radical element of rank two. The affine rows lie in the orthogonal complement of any nonsingular 44-dimensional part of the quadratic span, so the weight is at least $44+22=66$ on each translate. Therefore $u\ge132$.

This leaves $d\le348$, hence the only possible quadratic weight above 512 is 768, of rank four. Such a quadratic vanishes on a 9-flat by its hyperbolic normal form. On that flat $r_1$ has rank at least six, so $P=H_0$ has weight at least $8\cdot8=64$ there by the 6-flat estimate. Hence $d\ge 7\cdot768/16+3\cdot64/4=384$, again impossible. This proves the claim.
