# Seventeen classes from changes on a subspace

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Write the eleven-bit input as $x=(u,v,w,s)$ with block lengths $3,3,3,2$ and index $u+8v+64w+512s$. Let $t$ be two new bits with index contribution $2048t$. Use either seed $f=A,B$ in the order in `lower.py`. Write $T(t)=[t=3]$ and let $H$ denote the subspace $u=v=0$. All Boolean additions are modulo two.

The direct sum $f(x)+T(t)$ can be changed at just 32 positions to obtain an optimum with **no affine derivative in any nonzero direction**. For either seed use
$$
 g(x,t)=f(x)+T(t)+[u=v=0]\,[s=t].
$$
The two results have 5874 and 5790 balanced directions, respectively. A direction $h$ is balanced when $D_hg(z)=g(z+h)+g(z)$ takes both values equally often. The count is invariant under extended-affine (EA) equivalence, which allows invertible affine changes of input and affine additions to the output.

## All optimal replacements on H

Keep $f+T$ outside $H$ and replace its restriction on the 128 points of $H$ by any Boolean function $P(w,s,t)$. **The peak is at most 96 exactly when $P$ is independent of $w$ and bent on $(s,t)$.** Here bent means that all sixteen Walsh coefficients have magnitude four.

To see this, transform the signs of the direct sum after setting them to zero on $H$. Fix frequencies of $w,s,t$ and vary the frequencies of $u,v$ over their 64 choices. The following two facts are finite checks on the two original seeds.

* At each nonzero $w$ frequency all values have magnitude 32 or 96 and both $-96$ and $96$ occur.
* At zero $w$ frequency the values $-64,0,64$ have multiplicities $21,22,21$.

The transform of the added signs on $H$ is constant across these 64 choices. The first fact forces this contribution to vanish at every nonzero $w$ frequency. Inversion gives independence of $w$. The second fact then bounds the contribution $8W_P$ by 32 in magnitude, with $W_P$ now taken on the four bits $(s,t)$. Parseval forces equality in $|W_P|\le4$ everywhere, and the same facts give sufficiency. All resulting words have 7168 coefficients of magnitude 96 and 1024 of magnitude 32.

Read bit $s+4t$ of a hexadecimal mask from the right as $P(s,t)$. Both original restrictions are $P_0=\mathtt{1eee}$ and the explicit switch is $\mathtt{9acf}$. Checking all $2^{16}$ masks gives 896 bent replacements per seed. Their distances from the original direct sum are as follows.

| Distance | 0 | 32 | 48 | 64 | 80 | 96 | 128 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Count | 1 | 60 | 192 | 390 | 192 | 60 | 1 |

## Three eleven-bit classes

Denote by $A_d,B_d$ the seed with its restriction on $H$ replaced by bit $s$ of the hexadecimal digit $d$. The originals have $d=\mathtt e$. For $d$ of odd weight the chosen two-bit function is bent, so taking its sum with $T$ in the preceding construction proves that the eleven-bit word has peak 48. The balanced direction counts are

| Seed | $\mathtt e$ | $\mathtt 1$ | $\mathtt d, b, 7, 2, 4, 8$ |
|---|---:|---:|---:|
| A | 696 | 738 | 591 |
| B | 738 | 696 | 591 |

These are exactly three EA classes within the sixteen words. The following identities can be checked on all 2048 inputs. Let $L=(1\ 2\ 3)$ and $J_0=(2\ 3)$ act on the four labels of $s$, fixing the unlisted labels. Put
$$
\begin{aligned}
 R(x)&=(v,u+v,w,Ls),\\
 J(x)&=(u+v,v,w,J_0s),\\
 K(x)&=(u,v,w+v,s).
\end{aligned}
$$
The map $R$ preserves each original seed and cycles the three nonzero labels on $H$. The identity $A(x)=1+B(Jx)$ holds off $H$, so the corresponding map on digits permutes labels by $J_0$ and complements all four bits. Finally, for $e_s=(0,0,0,3)$ and $s=(s_0,s_1)$,
$$
 A_{\mathtt d}(x+e_s)=A_{\mathtt 2}(Kx)+1+s_0+s_1.
$$
These operations connect all words in each count group. In particular $A_{\mathtt d}$ represents the third class.

## Equivalence in thirteen bits

The same $J$ and complement identify the family from $B$ with that from $A$, since an affine permutation of $s$ and complementation preserve bentness. For seed $A$, write the difference table $D=P+P_0$ on the four by four array indexed by $s,t$.

First, every even permutation of the four $s$ labels and every permutation of the four $t$ labels can act independently on $D$ by EA equivalences. Indeed $R$ acts by $L$, and the additional identity
$$
 A(x+e_s)=A(Kx)+1+s_0+s_1
$$
gives the translation $s\mapsto s+3$. Together these generate the alternating group of degree four. Both transformations preserve $H$ and restore $A$ after the indicated affine correction. For $t$, each permutation of four points is affine on two bits, and the difference of $T$ and its permuted version is affine since it has weight zero or two. Thus the correction restores the direct sum. Enumerating these $12\cdot24$ permutations of each difference table partitions the 896 masks into 17 orbits.

To separate these orbits under arbitrary EA maps, consider the distance of each derivative from the nearest affine function. Direct enumeration gives minimum 840 for the nonzero derivatives of $A$. In the direct sum every derivative with a nonzero $x$ component therefore has distance at least $4\cdot840$ by restricting to each fixed $t$. Changing 128 positions changes a derivative in at most 256 positions. Thus its distance remains at least $3104$. For each pure $t$ direction $h$ the derivative agrees with the affine function $D_hT$ off $H$, giving distance at most 128. This nearest affine function is unique because distinct affine functions differ in at least 4096 positions.

Consequently the plane of pure $t$ directions is intrinsic. Any EA equivalence of two words in this family from $A$ has input map of the form
$$
 (x,t)\longmapsto (Ux+a,Mt+Nx+b)
$$
with $U,M$ invertible. For a pure $t$ direction $h$ the nearest affine function on the transformed side is $D_{Mh}T(Mt+Nx+b)$ plus a constant from the affine output correction. It must equal $D_hT(t)$. The $x$ coefficient therefore vanishes for every $h$. Since the polar form of $T(t)=t_0t_1$ is nondegenerate, $N=0$.

It follows that the four restrictions to fixed $t$ are permuted up to EA equivalence. Their multiset of balanced direction counts, together with the balanced direction count of the entire word, separates all 17 orbits. The number of nonzero affine derivative directions is the number of $h\ne0$ in the $t$ plane for which $D_hP=D_hT$ everywhere. The results are

| Nonzero directions with affine derivative | 0 | 1 | 3 |
|---|---:|---:|---:|
| EA classes | 9 | 5 | 3 |
| Words from seed A | 720 | 168 | 8 |

These counts refer to the family with support of the change contained in $H$. For verification place `switch.py` alongside `lower.py` and run `python3 -B switch.py`. The output in `switch.txt` gives a representative mask, orbit size and distinguishing counts for each class. To count balanced directions the checker counts zeros in the Walsh transform of the squared Walsh coefficients, since this transform at a direction equals the domain size times the autocorrelation there.
