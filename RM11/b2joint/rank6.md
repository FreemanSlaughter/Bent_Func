# The rank-six case of a hyperplane with 32 small coefficients

Retain the ten-dimensional notation from the hyperplane argument. Suppose $S=16r$, $m=32$, and $Q=r\bmod2$ has weight 448. Translate and change coordinates so $Q$ is the sum of three independent pair products on six bits, ignoring the remaining four. The induced transformations on the dual signs include multiplication by characters. Set $h=st$, $z=s+4h$, $P=3s-4h$ and $\theta=r-2\sigma$. Since $\sum\theta^2=448$ and $\theta\equiv Q\pmod2$, we have $|\theta|=Q$. Moreover $\widehat\theta=16z$, $\widehat\sigma=8P$.

Fix the four bits on the frequency side. Identify the six-bit space with its dual by the symplectic form $J$ polarizing $Q$, and let $H$ be that six-bit Walsh matrix. Write $t_0=(-1)^Q s$, $h_0=(-1)^Q h$ within this block and $A=\operatorname{supp}h_0$, $k=|A|$. Then
$$H(t_0+4h_0)=-8(t_0+4h_0).$$
Indeed the ordinary six-bit transform of $z$ vanishes where $Q=0$ because $\theta$ vanishes there. Conjugating multiplication by $(-1)^Q$ by the Walsh transform yields the kernel $(-1)^{Q(i+j)}/8$, and multiplying by the quadratic sign on both sides gives the claim. In particular $h_0=t_0 1_A$. We may translate a distinguished point to zero while preserving this equation. For the symplectic Walsh matrix, translation by $a$ accompanied by multiplication by the character $(-1)^{J(a,\cdot)}$ commutes with $H$.

## No block of size one, two, three or five

Normalize the origin to a point of $A$ with $t_0(0)=1$. On $A$ the eigenvalue equation gives $|Ht_0|\ge48-4k$, and everywhere $Ht_0\equiv4k\pmod8$. At $k=3,5$ this violates the squared energy 4096 by counting the $k$ large magnitudes and the other $64-k$ terms of magnitude at least four.

At $k=1$, the transform at zero is $-44$. The positive set of $t_0$ therefore has size ten. Let $D$ be its indicator after removing the origin. For $x\ne0$,
$$HD(x)=Ht_0(x)/2-1=-4t_0(x)-3\in\{1,-7\}.$$
Squaring and inverting gives $D*D=7\delta_0-6D+2\mathbf1$, since $HD(0)=9$. This is negative on the support of $D$.

At $k=2$ write $A=\{0,p\}$. If $h_0(p)=1$, the transform has two magnitudes 48, impossible. Otherwise $Ht_0(0)=-40$, $Ht_0(p)=40$. But $Ht_0(0)=-40$ means that just twelve sites are positive. At a nonzero frequency the transform equals twice the character sum over those sites, of magnitude at most 24.

## The common degree restriction

At $k=4$ the four magnitudes of at least 32 exhaust the energy. Thus the transform is supported on four points. They form a plane, since otherwise an affine sign could agree with its four signs, contradicting the inverse bound. Consequently $t_0$ is a character times a function of two coordinates, hence a quadratic sign.

At $k=0$ we have $Ht_0=-8t_0$. Its Boolean phase has degree at most three. Indeed sums of $t_0$ on affine four-flats are divisible by four, by averaging the Walsh values over complementary planes and using their magnitudes eight. Thus the phase has even weight on each four-flat. The sum of $t_0$ on any Lagrangian subspace is zero since the indicator of such a subspace is an eigenvector of $H$ with eigenvalue eight. Hence the cubic alternating form of the phase vanishes on all Lagrangians. It must be $J\wedge\ell$ for a linear form $\ell$. In a symplectic basis $(e_i,f_i)$ its entries on one vector from each pair vanish. The entries on $(e_i,f_i,u)$ for either other pair $i$ and a fixed basis vector $u$ agree, by evaluating on $(e_i+e_j,f_i+f_j,u)$.

As $m=32$, at least one block is empty. Hence the pure six-bit quartic part, common to all blocks, vanishes. The six-bit cubic coefficients are affine in the four remaining bits. On all blocks of size zero or four they belong to the linear subspace $J\wedge V^*$. At most five blocks have size at least six, so eleven or more points of the four-dimensional parameter space satisfy this linear condition. These span affinely, hence the condition holds everywhere. In particular $Ht_0$ consists of multiples of eight. To see this, if the phase is quadratic use the ordinary rank formula. Otherwise choose symplectic coordinates $(a,b,x)$ with $\ell=a$ and $x$ four-dimensional. At each fixed $a$ the phase is quadratic on five bits. Each of these two transforms is divisible by eight, by the quadratic rank formula. It follows that every $k$ is even.

## Size six is impossible

Such a block would have six magnitudes of $Ht_0$ at least 24. This is impossible for a quadratic by Parseval and the common nonzero magnitude. In the cubic case, use the two five-bit quadratic restrictions above. Their polar forms differ by the rank-four form on $x$, and each contributes magnitudes either 0 or $8,16,32$ according as its rank is $4,2,0$. A rank-zero term affects only two final positions. Two rank-four restrictions cannot reach 24. A rank-two restriction is supported on just four points, and at each overlap of such a term with another of size 8 or 16, only one of the sum and difference can have magnitude at least 24. Hence at most four such positions occur, impossible.

## A four-bit sign obstruction

Write $H_4$ for the Walsh transform on the four remaining coordinates and $H$ as above on the six. For a fixed six-bit index $b$ on the $\theta$ side, write $\theta_b$, $\sigma_b$ for the rows of length sixteen. Put $D=3\theta-2\sigma=\widehat h/4$. For each block $y$ on the other side,
$$
 (H_4\theta_b)(y)=\tfrac14(Hz_y)(b),\quad
 (H_4\sigma_b)(y)=\tfrac18(HP_y)(b),\quad
 (H_4D_b)(y)=4(Hh_y)(b).
$$
Here the symplectic identification is used in both directions. If $Q(b)=1$, then $\theta_b$ is a sign and $\theta_b=\operatorname{sign}(D_b)$ because $|\sigma_b|\le1$.

For any real function $D_b$ without zeros, the support of the transform of its sign lies in the affine span of the support of $H_4D_b$. Indeed, multiply $D_b$ by one character so that this affine span becomes a linear subspace. The resulting function is invariant by translation along its orthogonal complement. Taking the sign preserves the invariance, and the same character modulation restores the original function.

Every nonempty block has size four or at least eight. There are at most eight nonempty blocks, and they must span the whole affine four-space. In fact each of the sixteen $z_y$ is nonzero, so every column of $H_4\theta$ is nonzero somewhere. On the other hand, $H_4 D_b$ is supported in the nonempty blocks for every $b$, so their affine span contains all sixteen positions by the sign property. Consequently at least five blocks are nonempty. Since the total size is 32, at least one has size four and at most three have size greater than four.

In a size-four block, $Ht_0=-32h_0$ by equality in the energy bound. Conjugate by multiplication by $(-1)^Q$, or equivalently apply the transform to the convolution kernel $(-1)^{Q(i+j)}$, to obtain
$$
 (Hs_y)(b)=-4(-1)^{Q(b)}(Hh_y)(b).
$$
Further $Hh_y$ is divisible by four. Indeed $h_0$ has three signs of one kind and one of the other on its supporting plane, since its inverse transform is proportional to a sign. At any two distinct points $i,j$ of the plane, equality in the original magnitude bound gives $h_0(i)h_0(j)(-1)^{J(i,j)}=-1$. Translate one point to zero with the accompanying character and normalize its sign to one. Then the other three signs are negative and the two independent directions pair to one. Hence $Q$ has odd weight on the plane and $h_y=(-1)^Qh_0$ has an even number of negative signs there. All character sums on those four points are multiples of four.

For $Q(b)=1$ put $T=H_4\theta_b/4$. At each size-four block $T(y)=(Hh_y)(b)/2$ is even. All entries are therefore integers since a four-variable sign has transform constant modulo four. Their parity is affine by the character expansion, and $\sum_yT(y)^2=16$.

Suppose this parity is nonconstant. Its eight odd entries avoid the size-four blocks, so at most two size-four entries are nonzero, each costing four units of squared energy. At all other size-four positions $H_4D_b$ vanishes because $T(y)=(Hh_y)(b)/2$. Thus $H_4D_b$ is supported on at most five positions. Its affine span contains the odd hyperplane of $T$. If this span has dimension three, it equals that hyperplane, which excludes all size-four positions. This would leave at most three positions, too few to span a three-flat. The span must have dimension four. Hence exactly five positions occur, affinely independent, with three blocks of size greater than four and two of size four. These are all the nonempty blocks since their sizes already total at least 32.

Thus $D_b$ is a real linear combination of five characters with affinely independent frequencies. A character modulation, translation, linear coordinate change and overall sign make these the constant character and four coordinate characters with positive coefficients. All values of $D_b$ are odd integers, so changing one coordinate shows that twice the corresponding coefficient is an even integer. All four coordinate coefficients are therefore integers, and so is the constant. Their sum is at most five because $|D_b|\le5$. Thus all five are one. Its sign is negative on the five inputs of weight three or four. The sum of the sign is six, contradicting divisibility of $H_4\theta_b$ by four, which is preserved by these operations.

The parity of $T$ must therefore vanish on every row. On every empty block $y$, $H_4\sigma_b(y)=6T(y)$ since $D$ has zero coefficient there. Each nonzero entry there has magnitude at least twelve. By Parseval $\sum_y (H_4\sigma_b)(y)^2\le256$, so at most one empty column can contribute to each of the 28 rows with $Q(b)=1$, and its magnitude must be twelve. On the other rows both transforms vanish on empty columns. For any empty block $\sum_b T(y)^2=16$ since $z_y=s_y$ is a sign and $T(y)=(Hs_y)(b)/16$. Thus it needs exactly four rows. There are at least eight empty blocks, requiring at least 32 rows, a contradiction.
