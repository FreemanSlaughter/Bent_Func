# Affine sections for fifteen sixteen-point models

Use the undistinguished models in the order returned by `configs()`, with indices starting at zero. This argument covers indices $0,1,2,3,4,5,8,10,12,13,14,15,16,17,18$. The remaining four models have constant weight residue in the test below.

Put $T=E+d$, with $d=\sum_{e\in E} q(e)e$ over the binary field. We use the matching moments of $U$ and $T$ up to degree three. We also use the nine-flat bound and the value table
$$
 Z(x)=\sum_{u\in U}\chi(x+u),\qquad
 Z|_E=14,\qquad Z(x)\in\{6,-2,-10,-18\}\quad(x\notin E).
$$
There are eight occurrences of $-18$ by the exceptional-value budget. Define
$$
 w(u)=\#\{e\in E:q(e+u)=1\},\qquad H=\{u:w(u)\equiv3\pmod4\}.
$$
There are nine negatives per column $e$, giving $\sum_{u\in U}w(u)=144$. For each model the checker verifies that $w$ is odd everywhere and finds a nonzero $a$ with $1_H(u)+1_H(0)=q(u+a)+q(u)+q(a)$ modulo two. Hence $H$ is an affine hyperplane. Let $A=U\cap H$ and $k=|A|$. The nine-flat bound gives $8\le k\le24$.

## Numerical restrictions on the section

For each $x$ the sign $\epsilon_x=\chi(x+u)\chi(x+a+u)$ is constant on $H$ and changes sign on its complement. Thus
$$
 S(x)=\sum_{u\in A}\chi(x+u)=\tfrac12\left(Z(x)+\epsilon_x Z(x+a)\right).
$$
For $e\in E$ try each possible $Z(e+a)$. The count $n_e=(k-S(e))/2$ must be integral with $0\le n_e\le k$ and $0\le9-n_e\le32-k$. Its parity is $\sum_{v\in T\cap H} q(e+v)$ since the affine cut indicator times the quadratic has degree at most three. We retain the minimum and maximum possible counts for each column and check the exact condition again upon completing $A$.

Let $N_1$ be the total number of weight-one sites in the ambient space. The contribution from outside $H$ is at least $5(32-k)-4N_1$. Comparing with 144 gives
$$
 \sum_{u\in A}\frac{w(u)-3}{4} \le \frac{k-8}{2}+N_1.
$$
Enumerate a subset of the weight-three sites first, reserving at most the right side in further sites. Each reserved site has weight at least seven and costs $(w(u)-3)/4$ against this bound. For $t$ unchosen sites the partial column counts must still be able to reach each allowed interval by adding from zero to $t$ negatives.

## Gram constraints and symmetry

With $v(u)=(u,1)^t$ write $G(F)=\sum_{u\in F}v(u)v(u)^t$ over the binary field. Then $G(A)=G(T\cap H)$. If $F$ is the chosen partial section, the required Gram matrix of the $t$ missing sites of $A$ is $G(T\cap H)+G(F)$. Its rank $r$ is at most $t$. When $r\ge t-1$ every missing column belongs to its image. Indeed if $N$ stacks the $t$ missing columns and has rank $s$, then
$$
 2s-t\le\operatorname{rank}(NN^t)=r\le s,
$$
by the product rank inequality. Thus $s=r$ when $r\ge t-1$, and the two column spaces agree. The checker searches candidate sites in increasing order. For a forced image it can scan the candidate pool or enumerate binary sums of a basis of the image.

A further test applies to the entire remainder $U\setminus F$. For any nonzero $z$ and $i\in\{0,1\}$ put $P_i=\{u:z\cdot u=i\}$. The two required matrices
$$
 G(T\cap P_i)+G(F\cap P_i)
$$
have ranks summing to at most $32-|F|$, since each is the Gram matrix of the unchosen sites on its side. At equality both sides have full column rank, so the image restriction holds on both sides. For speed the checker skips this test when at least twenty sites remain. During the search it tries $1\le z\le32$ when $t\ge4$. Upon completing $A$ it tries every $1\le z\le1023$. At that point the remaining sites lie outside $H$. Their individual weights are at most
$$
 144-\sum_{u\in A}w(u)-5(31-k)+4N_1,
$$
by applying the same lower bound to the other $31-k$ sites. Filter this pool by every available image condition and require at least $32-k$ possibilities.

The Python generator reduces the weight-three subset enumeration by verified symmetries. It proposes permutations using repeated labels and stabilizers from the classification. It checks on all sites that the induced map $p$ is an affine bijection preserving $T$, and verifies a bijection $r(x)=p(x)+p(0)+b$ preserving $E$ with $q(p(u)+b)=q(u)$ for every $u$. Consequently $q(p(u)+r(x))=q(u+x)$, and the moments, weights, sections and spectral conditions are preserved. The checker discards a weight-three subset if a tested permutation decreases its integer mask. It includes compositions from up to 5000 queue entries. Any such list retains at least a least-mask representative of each orbit.

## Completed sections

The column counts determine $Z(e+a)$ exactly for every $e\in E$. For the remaining disjoint pairs $\{x,x+a\}$, both values lie outside the exceptional set. When $\epsilon_x=1$, their average $S(x)$ lies between $-18$ and $6$. Each occurrence of $-18$ can lower that average by four from the lower bound $-10$ valid in its absence. When $\epsilon_x=-1$, the half-difference has absolute value at most twelve, with equality forcing an occurrence of $-18$. Reject sections requiring more than eight occurrences in total.

After all tests the sole special section occurs in model 5, at $k=8$. The following argument excludes it. The checker verifies the numerical premises directly.

### Model 5

Here $a=640$, $H$ consists of points with different bits at masks 64 and 256, and $0,128\in E$. The eight sites of $A$ have weight three. Four have bit 64 set, and four signs on $A$ are negative at each of $0,128$. Partition $U\setminus A$ into $D$ with both bits set and $R$ with both clear. The two signs at $0,128$ are opposite on $D$ and equal on $R$. Each column still needs five negatives, so $|D|=2r$ with exactly $r$ negatives at zero in $D$ and $5-r$ in $R$. The cut by bit 64 implies $2r+4\ge8$.

Using that cut and subtracting the known sites gives $G(D)$ with only two nonzero entries, the symmetric off-diagonal pair at masks 128 and 512. In particular $\sum_{u\in D}q(u)=0$ modulo two, so $r$ is even. Thus $r=2$ or $4$. The augmented columns for $D$ have rank at most $r+1$ by the product inequality above. Their span contains the image of $G(D)$, namely the two directions at masks 128 and 512 with last coordinate zero. Hence projection to the low six bits has affine dimension at most $r-2\le2$. On this projection all binary moments through degree two vanish by $G(D)$. Each fiber has even size, since the indicator of any one projected value on this affine span is the restriction of a polynomial of degree at most two.

For each low six-bit value the four ambient sites with both fixed bits set have only one site of weight at most five. Therefore $D$ has at least $r$ sites of weight at least nine. Among all sites with both bits clear, only one with negative sign at zero has weight at most five. Thus $R$ has at least $4-r$ sites of weight at least nine. This gives at least four such sites outside $H$. But the 24 remaining sites must sum to weight 120, and only three sites in the entire space have weight one. At least four weights of nine or more would give total weight at least $5\cdot24+4\cdot4-4\cdot3=124$. This contradiction finishes the exclusion.

## Verification

Use Python 3.10 or later and a C++20 compiler, keeping assertions enabled.

```sh
g++ -O3 -std=c++20 cut_check.cpp -o cut_check
python3 cut_models.py | ./cut_check
```

The stages count canonical low-weight subsets, completed Gram-compatible sections passing the partial tests, sections passing the spectral test, special sections handled by the model 5 argument, and remaining sections. The last count must be zero on every line.
