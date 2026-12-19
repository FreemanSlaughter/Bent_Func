# Counting selector constructions up to extended-affine equivalence

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Start with the two 11-variable seeds $f,g$ specified in [count.py](count.py). Read bit $x$ of the hexadecimal integer from the right, starting at zero. Form a third seed $h$ from $f$ by replacing its value at each $x$ divisible by 64 with bit $\lfloor x/512\rfloor$ of the four-bit mask `0xd`. For the four successive values of $\lfloor x/512\rfloor$, the bits are $1,0,1,1$, each used at eight positions. The checker verifies by the sum-and-difference Walsh transform that each seed has absolute spectrum $16$ at 256 points and $48$ at 1792 points.

Let $K=\mathrm{GL}(11,2)$. For $P,Q\in\{f,g,h\}$ and $A\in K$, define
$$
 S_{P,Q,A}(x,u,v)=(1+u)P(x)+uQ(Ax)+uv.
$$
Summing over $v$ in the Walsh transform at $(a,b,c)$ selects $u=c$. This gives $2W_P(a)$ for $c=0$ and $2(-1)^b W_Q(A^{-T}a)$ for $c=1$. Every selector has peak 96 and nonlinearity 4048.

The family contains exactly **387052371941681947808045417065668** extended-affine classes. This counts only the displayed family. The three direct sums are included.

## A reduction for all words with an affine derivative

Every optimal word with a nonzero direction of affine derivative is equivalent to a selector of two optimal eleven-variable words, possibly outside our three seed classes. Indeed a constant derivative is impossible. After adding a linear function it would be zero, leaving a word on twelve variables repeated twice. By Parseval its peak would be at least $2\sqrt{4096}=128$. A nonconstant affine derivative in direction $d$ has linear part vanishing on $d$. Take coordinates with $d=e_v$ and this linear part equal to $u$, then remove the constant by adding a multiple of $v$. The word is now $R(x,u)+uv$. The transform calculation above forces both restrictions of $R$ at fixed $u$ to have peak at most 48. Both peaks are exactly 48, since a smaller one would give a thirteen-variable peak below 96 by taking a direct sum. This proves the reduction.

## Which matrices give equivalent selectors?

Extended-affine equivalence allows an invertible affine input change and an affine output correction. For a seed $P$ let
$$
 H_P=\{L\in K : P(Lx+t)+P(x)\text{ is affine for some }t\}.
$$
These are the linear projections of the extended-affine stabilizers. Their orders are 252, 252 and 42, respectively. No seed has an affine derivative in a nonzero direction. Their counts of nonzero directions with balanced derivative are 696, 738 and 591, respectively, so they are pairwise inequivalent. Indeed affine output corrections preserve balance of derivatives and affine input changes permute directions. These facts are checked below.

Directions with affine derivative form a linear subspace, carried to the corresponding subspace by equivalence. For a selector this subspace contains $e_v$ since $D_{e_v}S=u$. A direction $(d,0,b)$ in the subspace must have $d=0$ by restriction to $u=0$. A direction $(d,1,b)$ would imply $P(x)+Q(Ax+Ad)$ affine by the same restriction. This requires $P=Q$ and $A\in H_P$.

In that exceptional case the selector is equivalent to $P(x)+uv$. Indeed one may replace $x$ by $x+ud$ with suitable $d$ to make $Q(Ax+Ad)+P(x)$ affine, then add that affine function to $v$. For a direct sum the derivative subspace is exactly $\langle e_u,e_v\rangle$. Direct sums from distinct seeds are inequivalent. Any equivalence between them must carry the derivative subspace to itself, making the new $x$ coordinates independent of $u,v$. The linear parts of the affine derivatives span the two forms $u,v$, so their span also pulls back to itself. The new $u,v$ coordinates are therefore independent of $x$. Restricting to $u=v=0$ would give an equivalence of seeds.

In all other cases $e_v$ is the unique nonzero direction with affine derivative. An equivalence preserves $e_v$ and the linear part $u$ of its derivative. The input change therefore has the form
$$
 (x,u,v)\longmapsto(Lx+t_u,\ u+\epsilon,\ v+\ell(x,u)),
$$
where $L\in K$, $t_0,t_1$ are arbitrary vectors and $\ell$ is affine. Indeed $t_u=t_0+u(t_0+t_1)$. Thus the seed types on the two slices are intrinsic up to interchange.

When $\epsilon=0$, the selectors with matrices $A,B$ and the same ordered seeds are equivalent exactly when
$$
 L\in H_P,\qquad ALB^{-1}\in H_Q
$$
for some $L$. Necessity follows on restricting to each slice. Conversely the translations on the two slices can be chosen independently to realize these two conditions. If the required affine corrections there are $r_0(x),r_1(x)$, add $r_0$ to the output and $r_0+r_1$ to $v$. This realizes both corrections. Equivalently $B\in H_Q A H_P$. This argument also treats the exceptional double coset $H_P$ when $P=Q$.

The identity
$$
 S_{P,Q,A}(x,u,v)=S_{Q,P,A^{-1}}(Ax,u+1,v)+v
$$
handles interchange. For mixed seeds fix one order for each pair and count double cosets. For equal seeds identify each double coset with its inverse.

## Exact finite enumeration of the stabilizers

For a seed $P$, put $c(d)=|\sum_x(-1)^{P(x)+P(x+d)}|$. Each $L\in H_P$ preserves $c$, and hence the label
$$
 \left(c(d),\ \big(\#\{x:c(x)=i,\ c(x+d)=j\}\big)_{i,j}\right).
$$
Only zero has $c(d)=2048$. Enumerate images of basis vectors in bit order $9,10,6,0,3,1,4,2,5,7,8$, numbering from zero. On adjoining a basis vector require label agreement on the whole newly added coset. This exhausts label-preserving linear maps, all invertible because the zero label is unique. In dimensions 0 through 11 the counts for $f,g$ are each $1,3,6,42,84,168,504,504,252,252,252,252$. For $h$ they are $1,1,2,14,14,14,42,42,42,42,42,42$.

Remove from a table its unique affine function matching the values at zero and the eleven units. The resulting signatures agree exactly when two tables differ by an affine function. For each seed all 2048 translates have distinct signatures, excluding nonzero directions with affine derivative. For every label-preserving map $L$, the signature of $P(Lx)$ occurs among those of $P(x+b)$. Substituting $x+b$ for $x$ verifies membership in $H_P$.

## Burnside counts

For a conjugacy type $T$ of $K$, let $c_T$ be its centralizer order and let $m_P(T)$ count elements of $H_P$ of that type. The number of ordered double cosets is
$$
 D(P,Q)=\frac{\sum_T m_P(T)m_Q(T)c_T}{|H_P||H_Q|}.
$$
Indeed $A=bAa^{-1}$ has $c_T$ solutions if $a,b$ have common type $T$, and none otherwise.

For $P=Q$ put $H=H_P$. Inversion normalizes the left and right action, so one can average also over the maps $A\mapsto b A^{-1}c$ for $b,c\in H$. The fixed point equation is $(A c^{-1})^2=bc^{-1}$. Each element of $H$ occurs as $bc^{-1}$ exactly $|H|$ times. Writing $r_T$ for the number of square roots of one element of type $T$ in $K$, the unordered count is
$$
 U(P)=\frac{D(P,P)+I(P)}2,\qquad
 I(P)=\frac{\sum_T m_P(T)r_T}{|H_P|}.
$$
Equivalently $I(P)$ counts double cosets fixed by inversion.

## A lower bound without conjugacy calculations

Each ordered double coset contains at most $|H_P||H_Q|$ matrices. Summing over the nine ordered pairs of seeds and allowing for at most two ordered classes per unordered one gives at least
$$
 \frac{|K|}{2}\left(\frac{2}{252}+\frac{1}{42}\right)^2
 =387052371941680861947408207052800
$$
classes. This bound alone exceeds $3.87\cdot10^{32}$.

## Computing the conjugacy data

By rational canonical form a type is a tuple of partitions $\lambda_p$ giving the exponents of elementary divisors for each monic irreducible $p\ne X$ over $\mathbb F_2$. For a matrix $L$ and $d=\deg p$, the increment in nullity from $p(L)^{j-1}$ to $p(L)^j$, divided by $d$, equals $\lambda'_{p,j}$, the number of parts at least $j$. The program tries irreducibles through degree six and checks $\sum_p d|\lambda_p|=11$ separately for every matrix, certifying completeness.

For a single primary partition $\lambda$, put $q=2^d$, $m_j=\#\{i:\lambda_i=j\}$. Its centralizer factor is
$$
 C_p(\lambda)=q^{\sum_i(\lambda'_i)^2-\sum_jm_j^2}
 \prod_j |\mathrm{GL}(m_j,q)|.
$$
Indeed in the module $M=\bigoplus_i\mathbb F_2[X]/(p^{\lambda_i})$, a homomorphism from a summand of length $s$ to one of length $t$ has $q^{\min(s,t)}$ choices. Their product gives $q^{\sum_i(\lambda'_i)^2}$ endomorphisms. Reduction on $M/pM$ is block triangular by length, with independently uniform diagonal blocks of size $m_j$. These must all be invertible. This suffices since $M=LM+pM$ for an endomorphism $L$ then implies $M=LM+p^kM=LM$ for large $k$. Multiplying $C_p$ over primary components gives $c_T$.

Squaring leaves each irreducible label unchanged since it permutes the roots by Frobenius. Over a splitting field a block $\alpha I+N$ squares to $\alpha^2 I+N^2$, splitting a block of size $k$ into sizes $\lceil k/2\rceil,\lfloor k/2\rfloor$ with zero omitted. Thus every root partition has the same total size as its target. Enumerate all partitions of this size and keep exactly those $\mu$ splitting to $\lambda$. Each contributes $C_p(\lambda)/C_p(\mu)$ roots of a fixed target. Indeed squaring maps the source conjugacy class onto the target class with uniform fibers by conjugation, so the fiber size is the ratio of class sizes. Multiplying the sums over $p$ gives $r_T$.

## Results

Run `python3 -B count.py` with Python 3.10 or later and the standard library. The [output](count.txt) lists every type used, encoding $p$ by the integer with its coefficient bits in increasing order from the least significant bit. The first two projected stabilizers give the same multiplicity for every ambient conjugacy type.

| Count | Value |
|---|---:|
| $D(f,g)=D(f,f)=D(g,g)$ | 12095386623177657821839080947736 |
| $D(f,h)=D(g,h)$ | 72572319739065423386900979448320 |
| $D(h,h)$ | 435433918434391493234492510294016 |
| $I(f)=I(g)$ | 9693330423135668 |
| $I(h)$ | 58159977235981760 |
| $U(f)=U(g)$ | 6047693311588833757584752041702 |
| $U(h)$ | 217716959217195775697234873137888 |
| $D(f,g)+D(f,h)+D(g,h)+U(f)+U(g)+U(h)$ | 387052371941681947808045417065668 |
