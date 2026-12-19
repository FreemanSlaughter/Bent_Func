# Many inequivalent words of nonlinearity 996

**Proposition.** At least $60\,730\,235\,245\,937\,295\,360\,000$ extended-affine classes of eleven-bit Boolean functions have nonlinearity 996 and exactly one nonzero direction with affine first difference. None is equivalent to a direct sum of an arbitrary nine-bit function and a two-bit bent function.

We use the elementary two-slice construction below. Our purpose is to count classes. Extended-affine equivalence allows invertible affine input substitution and addition of an affine Boolean function. It preserves the distance from the affine code, and the linear part permutes the directions with affine first difference.

Let $g_1,g_2,g_3$ be the three nine-bit tables reproduced from [Kavut and Yücel, §3.1](https://arxiv.org/abs/0808.0684) in the checker. Define
$$
 f_{ij,A}(x,y,z)=yz+
 \begin{cases}
 g_i(x), & y=0,\\
 g_j(Ax), & y=1
 \end{cases}
$$
over the binary field, where $i\le j$ and $A\in \mathrm{GL}(9,2)$. At frequency $(a,b,c)$ summation over $z$ selects $y=c$, leaving twice the corresponding slice transform up to sign. Both seeds have peak 28, hence the full peak is 56.

## A unique direction

For a nine-bit function $g$ write
$$
 C_g(v)=\left|\sum_x(-1)^{g(x)+g(x+v)}\right|
$$
and let $L_g$ be the subgroup of $\mathrm{GL}(9,2)$ preserving $C_g$. The linear part of any extended-affine self-equivalence of $g$ belongs to $L_g$, since an affine addition only changes the sign before the absolute value. The three histograms of $C_g$ are distinct. The checker also verifies that no seed has an affine first difference in a nonzero direction.

When $i=j$, omit the matrices $A\in L_{g_i}$. The derivative in direction $e_z$ is $y$. No direction with nonzero $x$ part and zero $y$ part works, by restriction to $y=0$. A derivative in a direction changing $y$, if affine, would on the slice $y=z=0$ give an affine difference between $g_i(x)$ and $g_j(Ax+t)$ for some $t$. This would equate the two autocorrelation histograms and then force $A\in L_{g_i}$. This proves uniqueness. In contrast, every nonzero direction on a two-bit bent summand has affine derivative.

## Counting linear changes

Any equivalence between two retained words must carry $e_z$ to itself. Comparing derivatives in this direction shows that $y$ is preserved or interchanged with $y+1$. Thus the new nine-bit coordinate has the form $Mx+t_y$ with a *common* invertible $M$ for both slices, since it is independent of $z$ and the full linear map is invertible. The two restrictions to fixed $y$, with $z=0$, then show that the unordered pair of seed types is invariant. The added terms involving the new $z$ are affine on either restriction.

For the same pair of seed types and slice order, equivalence between $A$ and $B$ implies $M\in L_{g_i}$ and $BMA^{-1}\in L_{g_j}$. Thus for a fixed $A$ there are at most $|L_{g_i}|\,|L_{g_j}|$ choices of $B$. Interchange can occur only when the two types agree. It gives at most the same number of extra choices, since swapping the slices and changing $x$ by $A^{-1}$ replaces $A$ by its inverse up to affine addition.

The checker finds $p_i=|L_{g_i}|$ equal to $6,6,12$. To verify these small numbers, start by colouring each vector $v$ with $C_g(v)$. Refine the colour three times by adjoining the multiset of unordered colour pairs of $x$ and $x+v$ as $x$ varies. Linear automorphisms preserving the original colours preserve every refinement. Extend an ordered basis one vector at a time, trying every image outside the current image span and keeping the partial maps that preserve colours on the whole enlarged span. At dimension nine this tests exactly the group in question.

Put $N=|\mathrm{GL}(9,2)|=\prod_{k=0}^8(512-2^k)$. Summing the lower bounds from the six disjoint types gives
$$
 \sum_{i<j}\frac{N}{p_i p_j}+
 \sum_{i=1}^3\left\lceil\frac{N-p_i}{2p_i^2}\right\rceil
 =\frac{25N}{288}=60\,730\,235\,245\,937\,295\,360\,000 .
$$
The bound counts only this family. Its common affine derivative already prevents improvement on 996 by the nine-bit radius theorem.
