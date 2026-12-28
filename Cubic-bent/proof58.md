# A cubic bent function with no affine restriction to a half-dimensional flat

**Theorem.** There is a cubic bent function on 58 variables whose restriction to every 29-flat has degree at least two. The proof uses finite checks on 14-variable functions.

## Construction

All vector spaces are binary. Put $V=\mathbb F_2^{14}$, write $a\cdot u$ for its standard dot product, and set
$$
q(a)=\sum_{j=0}^6 a_j a_{13-j}.
$$
Its polar form is $\omega(a,b)=a\cdot Jb$, where $J$ reverses coordinates. It is nonsingular. A Lagrangian is a seven-dimensional subspace on which $\omega$ vanishes. Write $P^0$ for the dot-product annihilator of $P$, and $P^\omega$ for its symplectic orthogonal. The dot-product annihilator of a Lagrangian $D$ is $JD$, itself Lagrangian.

Encode vectors by the integer $\sum_j 2^j u_j$. Let $L_i$ be the linear maps with the following columns in order from $j=0$ through $13$.

    L1   2283   588 9246  923 15707 14713 9585 15231 11244 3706 8362   976 16300 12730
    L2   6728 15910 4764 6617 10977 10110 9749 14500  2006 7447 3785 16367  5766  7626

Write $L_i u=(x,y)$ with high seven bits $x$ and low seven bits $y$. Identify seven-bit vectors with polynomials modulo $z^7+z+1$, using the least significant bit for the constant coefficient. Put
$$
\phi_i(u)= x\cdot y^3,\qquad
H_{i,0}(a,u)=a\cdot u+\phi_i(u),\qquad
H_{i,1}(a,u)=q(a)+\phi_i(u).
$$
The example on $58$ variables is
$$
F(a_1,u_1,a_2,u_2,t_1,t_2)=
 H_{1,t_1}(a_1,u_1)+H_{2,t_2}(a_2,u_2)+t_1t_2 .
$$
Here $a_i,u_i\in V$, and $t_1,t_2$ are single bits called selectors.

## Degree and bentness

Cubing is quadratic because squaring is linear. As $\gcd(3,127)=1$, it permutes $\mathbb F_{128}$. Thus each $\phi_i$ is Maiorana–McFarland bent after an invertible linear change. Summing first over $x$ in the Walsh transform fixes $y$ uniquely and gives magnitude $2^7$. The same calculation with $a$ gives magnitude $2^{14}$ for $H_{i,0}$. The function $H_{i,1}$ is a direct sum of two bent functions since the polar of $q$ is nonsingular. Each has degree at most three, and the difference of the two choices is $a\cdot u+q(a)$. Hence $F$ has degree exactly three.

For each frequency on the four large vector variables the Walsh sums in each block are $2^{14}$ times a sign depending on one selector bit. A sign on one bit has affine exponent. The remaining sum over the selectors is a Walsh coefficient of $t_1t_2$ up to sign. It has magnitude 2, so every Walsh coefficient of $F$ has magnitude $2^{29}$.

## The finite checks

Write $D_af(x)=f(x+a)+f(x)$. Let $T_i(a,b,c)=D_aD_bD_c\phi_i$ be the alternating trilinear form of $\phi_i$ and $X_i=L_i^{-1}\{(x,0)\}$. The third difference is constant because the degree is at most three. The following properties are used.

1. No Lagrangian of $V$ has $T_i$ identically zero on its triples.
2. For $v\ne0$, the form $T_i(v,-,-)$ on $V$ has rank 6 if $v\in X_i$ and rank 12 otherwise. The restriction of $\omega$ to $X_i$ has rank 6.
3. Among $v\ne0$, the number for which $T_i(v,-,-)+\omega$ has rank 8 is zero for the first block and one for the second.

The verifier `verify58.cpp` computes the tensor entries by third differences, checks invertibility of $L_i$, and obtains the ranks by binary elimination. For property 1 it enumerates reduced row echelon bases, with columns indexed from 0 to 13. Two pivot positions summing to 13 would force the corresponding rows to have symplectic pairing 1, since every other possible term in the pairing contains a coordinate before one of their pivots. Thus a seven-dimensional isotropic space has exactly one pivot in each of the seven antidiagonal pairs.

For each of the 128 pivot choices, construct rows in decreasing order of pivot position. Apart from its pivot, a row may use only nonpivot positions to the right of the pivot. It must have zero symplectic pairing with each earlier row and zero trilinear value with each pair of earlier rows. These are linear constraints on the new row, so their full solution space with pivot bit 1 can be enumerated by elimination. Exhausting the choices counts the following partial bases.

| Block | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 128 | 576 | 20160 | 310632 | 625128 | 85859 | 381 | 0 |
| 2 | 128 | 576 | 20160 | 310160 | 621636 | 76150 | 307 | 0 |

One additional fact follows directly from the definition. If $a\in X_i$ corresponds to $(x,0)$, and $b,c$ have low parts $y_b,y_c$ in the $L_i$ coordinates, then
$$
T_i(a,b,c)=x\cdot(y_b^2 y_c+y_b y_c^2).
$$
Thus $T_i(X_i,X_i,V)=0$, and any $D\subseteq V$ with $T_i(X_i,D,D)=0$ has image of dimension at most one modulo $X_i$, since $yz(y+z)\ne0$ for independent $y,z$.

## The simultaneous Lagrangian obstruction

We claim no Lagrangian $D$ of $(V\oplus V,\omega\oplus\omega)$ has $T_1\oplus T_2$ zero on all triples. Suppose otherwise. Let $D_i=D\cap V_i$, identifying $V_1,V_2$ with the two summands. The projection of $D$ onto $V_i$ equals $D_i^\omega$ by self-orthogonality $D=D^{\omega\oplus\omega}$. Hence
$$
T_i(D_i,D_i^\omega,D_i^\omega)=0.
$$
If $6\le\dim D_i\le7$, extend $D_i$ to a Lagrangian in $V_i$. At most one new vector is needed, so the displayed vanishing and alternation imply vanishing on this Lagrangian, contradicting property 1.

If $1\le d=\dim D_i\le5$, each nonzero $a\in D_i$ has contraction rank at most $2d$, since the contraction vanishes on the codimension-$d$ subspace $D_i^\omega$. By property 2 this forces $D_i\subseteq X_i$. The image of $D_i^\omega$ in $V_i/X_i$ has dimension at least six, because its codimension there equals $\dim(D_i\cap X_i^\omega)\le1$. But the contraction by $a$ descends to a rank-six form on this seven-dimensional quotient, where isotropic subspaces have dimension at most four. This is impossible.

Therefore both $D_i=0$, so $D$ is the graph of an invertible map identifying the two symplectic forms and trilinear forms. The shifted rank counts in property 3 preclude such an identification.

## Excluding a 29-flat

Suppose $F$ is affine on a 29-flat. Let $S$ be its projection onto the two selectors, $r=\dim S$, and $E$ the common direction space in the 56 large variables at each fixed selector in $S$. Write $P$ for the projection of $E$ onto $u_1,u_2$, $p=\dim P$, and $K$ for the kernel of that projection in $E$. Then
$$
\dim E=29-r,\qquad \dim K=29-r-p,\qquad (T_1\oplus T_2)|_{P^3}=0.
$$
The last equality follows by taking three differences on any fixed-selector slice. At each such slice the polar form on $K$ of $\sum_{t_i=1}q(a_i)$ vanishes.

We use the elementary fact that a bent function on $2d$ bits cannot be affine on a flat larger than dimension $d$. Indeed the signed sum matching an affine restriction is the average, up to signs, of Walsh coefficients at extensions of its slope, so its magnitude is at most $2^d$. Consequently $r\ne0$, since the fixed-selector functions are bent.

### When $00\in S$

By polarizing between $K$ and $E$ at $00$, we find $K\subseteq P^0$. If $r=1$, these spaces have the same dimension $28-p$. If the other selector has weight one, the projection of $K$ onto its selected $a_i$ is isotropic. Extending that projection to a Lagrangian and taking its dot-product annihilator shows that $P=K^0$ contains a Lagrangian supported on $u_i$ alone, contradicting property 1. If the other selector is $11$, then $K$ is isotropic for $\omega\oplus\omega$. Extending and taking its annihilator in the same way contradicts the simultaneous obstruction.

If $r=2$, $K$ has codimension one in $P^0$. Selectors $10$ and $01$ make each projection of $K$ isotropic. Extend the projections to Lagrangians and take their dot-product annihilators $B_i$. Then $B_1\oplus B_2\subseteq K^0$, in which $P$ has codimension one. Thus $P$ contains a subspace of codimension at most one in $B_1\oplus B_2$. The direct sum of two nonzero alternating three-forms cannot vanish on a hyperplane. Indeed if a defining functional vanishes on one summand then that summand lies in the hyperplane. Otherwise choose a triple with nonzero value in the first summand, and add multiples of one fixed vector of the second summand to put all three vectors in the hyperplane. This preserves the value. Applying this to $T_i|_{B_i^3}$, nonzero by property 1, gives a contradiction.

### When $00\notin S$

Here $r=1$ and, exchanging the two blocks if needed, the selectors are $01$ and either $10$ or $11$. Let $P_i$ be the projection of $P$ onto the $i$-th summand and $V_i'=P\cap V_i$. Set $p_i=\dim P_i$, $\ell_i=\dim V_i'$, and
$$
m=p_1-\ell_1=p_2-\ell_2.
$$
At $01$, the subspace $C=E\cap\{a_1\text{ only}\}$ lies in $P_1^0$ by polarizing between $C$ and $E$. Restrict the directions in $E$ to $u_1=0$ and project those directions onto $a_2,u_2$. On the projected flat $H_{2,1}$ is affine. Indeed, the first block is affine with $u_1$ fixed, and one can pull the remaining restriction back through any affine section of the projection. The dimension is at most 14 by bentness, so
$$
28-p_1-\dim C\le14.
$$
Thus $C=P_1^0$. The other selector has first bit one, making $C$ isotropic. Therefore $P_1$ contains a Lagrangian.

At $01$ the projection of $K$ onto $a_2$ is isotropic and its kernel is $C$. Hence
$$
28-p=\dim K\le 14-p_1+7,\qquad \ell_2=p-p_1\ge7.
$$
If $m\ge3$, then $p_2\ge10$. For every nonzero $v\in V_2'$, the contraction $T_2(v,-,-)$ vanishes on $P_2$, so its rank is at most $2(14-p_2)\le8$. Therefore $V_2'\subseteq X_2$ by property 2. As $\ell_2\ge7$, equality holds. But then $T_2(X_2,P_2,P_2)=0$, which implies $p_2\le8$ by the field formula above. Thus $m\le2$.

Finally $T_1(V_1',P_1,P_1)=0$ by the vanishing on $P$, so the restriction $T_1|_{P_1^3}$ factors through $P_1/V_1'$, of dimension at most two. It is therefore zero, contradicting the Lagrangian in $P_1$.

This exhausts the selector projections, so $F$ has no affine restriction to any 29-flat. $\square$

The example also has no affine derivative in a nonzero direction. If the third difference contracted by a direction vanishes, testing on two vectors of the $a_i$-space forces the direction's $t_i$ component to vanish, by nonsingularity of $\omega$. Testing next on the $t_i$ direction and an arbitrary block vector forces the $a_i,u_i$ components to vanish, since the polar of $a_i\cdot u_i+q(a_i)$ is nonsingular.

## Extension to every even dimension at least 58

This step is a special case of the extension of [Canteaut et al.](https://doi.org/10.1016/j.dam.2005.03.027). If $f$ on $2m$ variables is bent and admits no affine restriction to an $m$-flat, then $f(z)+xy$ on $2m+2$ variables has the same property in dimension $m+1$. Bentness follows by factoring the Walsh sum. Suppose it is affine on an $(m+1)$-flat. If the pure $y$-direction lies in its direction space, the derivative $x$ must be constant there, and projection to $z$ gives an $m$-flat where $f$ is affine. Otherwise fix $x$ to an occurring value. This leaves dimension at least $m$ and projection to $z$ is injective on the slice. The term $xy$ is affine there, giving the same contradiction. Iteration proves the claim. This extension concerns Problem 5.2 only.

## An independent way to check all the Lagrangians

Write $V=X\oplus X^*$ using the first seven coordinates and the reversed last seven. For each possible projection $W\le X$ of a Lagrangian, its intersection with $X^*$ is the annihilator of $W$. Modulo that annihilator the Lagrangian is the graph of a map $W\to W^*$ represented by a symmetric matrix, with arbitrary diagonal. Conversely every such choice works. The file `verify52.cpp` enumerates all 29,212 projection spaces, takes a basis of the annihilator, then lifts the rows of a reduced basis of $W$, one symmetric matrix row at a time. A nonzero triple prunes its entire set of completions. With $j$ rows left, that set has $2^{j(j+1)/2}$ elements. This accounts for all 635,037,975 Lagrangians in each block. The two masks read by this check are reproduced independently by `example58.py` from the complete truth tables of $\phi_i$ using the Boolean Möbius transform.
