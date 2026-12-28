# A proof of existence without computation

This second proof of Problem 5.2 uses 114 variables. We retain $V,q,\omega,J$ and the annihilator notation of [the 58-variable example](proof58.md). The following counting argument is independent of its coefficient checks.

## Choosing the two alternating forms

There are alternating trilinear forms $T_1,T_2$ on $V$ such that neither vanishes on any Lagrangian and $T_1\oplus T_2$ vanishes on no Lagrangian of $V\oplus V$. To see this, choose the two forms independently and uniformly.

The number of Lagrangians in a binary symplectic space of dimension $2h$ is $N_h=\prod_{j=1}^h(2^j+1)<4\cdot 2^{h(h+1)/2}$. Indeed, counting pairs of a Lagrangian and a nonzero vector in it gives
$(2^h-1)N_h=(2^{2h}-1)N_{h-1}$ by passing to the perpendicular of that vector modulo its span. The bound follows from $\prod(1+2^{-j})\le\exp(\sum2^{-j})<4$. Restriction to a fixed 7-space is onto the space of alternating three-forms there, of dimension $\binom73=35$, by extending a basis. Thus the probability of any failure on either single block is less than $2\cdot 2^{30-35}=1/16$.

For a Lagrangian $D$ in the sum put $D_i=D\cap V_i$. The projections of $D$ are $D_i^\omega$, so $\dim D_1=\dim D_2=7-r$ for some $0\le r\le7$. If $r=0$, vanishing would already be a single-block failure. Otherwise the restriction map
$(T_1,T_2)\mapsto (T_1\oplus T_2)|_{D^3}$ has rank
$$
 2\binom{7+r}{3}-\binom{2r}{3}\ \ge\ 112.
$$
Indeed the image from block 1 consists of all forms on $D$ factoring through $D/D_2$, and analogously for block 2. Their intersection consists of those factoring through $D/(D_1+D_2)$. The displayed bound follows by substituting $1\le r\le7$. A union bound over fewer than $2^{107}$ joint Lagrangians gives an additional failure probability below $1/32$. In particular a good pair exists.

## Realization with 114 variables

Let $\phi_i$ be the homogeneous cubic with coefficients $T_i(e_j,e_k,e_l)$ for $j<k<l$. For each $i$ introduce four vectors $a,b,v,u\in V$ and put
$$
 \begin{aligned}
 H_{i,0}(a,b,v,u)&=a\cdot u+b\cdot v+\phi_i(u),\\
 H_{i,1}(a,b,v,u)&=q(a)+q(b)+v\cdot u+\phi_i(u).
 \end{aligned}
$$
Use independent blocks, one bit $t_i$ per block, and add $t_1t_2$ to the sum of the two selected functions. Each slice is bent. For the first, summing over $a,b$ fixes $u,v$. For the second, summing over $v$ fixes $u$, leaving the nonsingular quadratics in $a,b$. The same two-bit Walsh calculation as before gives magnitude $2^{57}$. The common cubic part in each pair ensures degree three.

Suppose there is an affine restriction on a 57-flat. Its selector projection $S$ has dimension $r=1$ or $2$, by the bound for bent slices. For their common direction $E$ and its projection $P$ onto $(u_1,u_2)$, put $p=\dim P$ and $K=\ker(E\to P)$. Then
$$
 \dim K=57-r-p,\qquad (T_1\oplus T_2)|_{P^3}=0.
$$
For $t\in S$, on directions with $u_1=u_2=0$ the polar form is the sum of the polars of $b\cdot v$ in type 0 and $q(a)+q(b)$ in type 1. It has rank 56 and radical $R_t$ consisting of the $a$ coordinates of type 0 and $v$ coordinates of type 1. The space $K$ is isotropic for this form. Its image modulo the radical has dimension at most 28. Thus, identifying $R_t$ with the two copies of $V$, we have
$$
 C_t=K\cap R_t\ \subseteq\ P^0,\qquad
 \dim C_t\ge 29-r-p .
$$
The inclusion follows by taking a second difference between an element of $C_t$ and an arbitrary direction of $E$. Only the pairing with $u$ remains.

If $r=1$, then $C_t=P^0$. Order the two selectors $t,t'$ so the set $I$ of positions changing from 0 to 1 is nonempty. At $t'$ the polar on $C_t$ is exactly the sum of $\omega$ over $I$. Unchanged coordinates are radical, and a change from 1 to 0 leaves only a $v$-direction whose pairing with other $v$-directions is zero. The projection of $C_t$ onto $I$ is therefore isotropic. Extend it to a Lagrangian there and take the dot-product annihilator within those coordinates. This gives a Lagrangian in $P$ supported on $I$, contradicting the choice of the forms.

If $r=2$, use $C_{00}$. Its projections are isotropic by the settings $10,01$, and it has codimension at most one in $P^0$. As in the earlier hyperplane argument, $P$ then contains a subspace of codimension at most one in the sum of two single-block Lagrangians. The two restricted three-forms are nonzero, giving the same contradiction. This finishes the proof without computation. $\square$

## An optional explicit pair for the larger construction

One may also use the following coefficients. In each block enumerate the triples $0\le j<k<l<14$ in lexicographic order. Start with unsigned 64-bit word $w=i$ in block $i=1,2$. For each triple, successively replace $w$ by $w\oplus(w\ll13)$, then $w\oplus(w\gg7)$, then $w\oplus(w\ll17)$, truncating to 64 bits after each step. The resulting low bit is the next coefficient. Here $\ll,\gg$ denote left and right bit shifts.

The two enumerations in `verify52.cpp` and `rref52.cpp` verify no vanishing single-block Lagrangian. The counts of nonzero vectors giving contraction ranks $8,10,12$ respectively are $(23,2706,13654)$ and $(9,2440,13934)$. These facts also exclude a joint vanishing Lagrangian $D$. With $D_i$ as above, we would have $T_i(D_i,D_i^\omega,D_i^\omega)=0$. If $D_i\ne0$, the minimum contraction rank forces $\dim D_i\ge4$. The form on $D_i^\omega$ descends to the symplectic quotient $D_i^\omega/D_i$ of dimension at most six. Every alternating three-form there vanishes on some Lagrangian. In dimension six choose independent perpendicular vectors $a,b$, then choose a third vector outside their span perpendicular to both and in the kernel of $T(a,b,-)$. The three linear constraints leave dimension at least three. Smaller dimensions are immediate. Lifting gives a forbidden single-block Lagrangian. If both intersections are zero, $D$ is a graph identifying the forms, contrary to their different rank counts.
