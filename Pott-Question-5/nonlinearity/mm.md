# The eight-input bound for a Maiorana–McFarland projection

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

## 1. Statement and two necessary conditions

Let $K=\mathbb F_{16}$, let $\operatorname{Tr}:K\to\mathbb F_2$ be the absolute trace, and use the pairing $a\cdot b=\operatorname{Tr}(ab)$. For a Boolean function $p$ write $W_p(u)=\sum_x(-1)^{p(x)+u\cdot x}$. Use the direct sum pairing on $K^2$.

**Theorem.** Suppose $F=(B,H):K^2\to K^2$ satisfies
$$
 B(x,y)=x\pi(y)+g(y),\qquad
 b\cdot B+h\cdot H\text{ is bent for every }b\ne0,\ h\in K,
$$
where $\pi$ is any permutation of $K$ and $g$ is arbitrary. Then $\operatorname{NL}(F)\le64$.

This gives a case of [Pott et al., Question 5](https://doi.org/10.1109/TIT.2017.2749421) without a plateauedness assumption. The hypothesis allows any extended affine change of coordinates giving the indicated form. In particular $B=xy$ and the relative norm on $\mathbb F_{256}$ are covered, since in a suitable basis the norm is $x^2+xy+ay^2$ and $x^2$ is linear. The argument does not establish that every maximal map has such a bent projection.

Suppose to the contrary that all nonzero component Walsh magnitudes are below 128. Fix $f=h\cdot H$ with $h\ne0$. All its Walsh coefficients are divisible by 32. Indeed $B^{-1}(0)$ has odd size by Fourier inversion, which gives 16 plus fifteen signs. The identity
$$
 W_f(u)+\sum_{b\ne0}W_{f+b\cdot B}(u)
 =16\sum_{z:B(z)=0}(-1)^{f(z)+u\cdot z}
$$
proves divisibility since both the sum over $b\ne0$ and the right side are 16 modulo 32. Thus
$$
 |W_f(u)|\in\{0,32,64,96\}. \tag{1}
$$

For a Boolean function $p$ on 8 bits put $J(p)=\sum_uW_p(u)^4/256^3$. For $a\ne0$ let $N_a(z)=\#\{x:F(x+a)+F(x)=z\}$. Two applications of Parseval give
$$
 \sum_{c\ne0}J(c\cdot F)
 =\frac1{256}\sum_{a\ne0,z} N_a(z)^2\ge 2\cdot255,
$$
where the masks $c$ run over $K^2\setminus\{0\}$. Indeed transforming $N_a$ in $z$ gives the component autocorrelations, whose transforms in $a$ are the squared Walsh coefficients. The terms $a=0$ and $c=0$ cancel. The inequality uses evenness of each count, and is strict if any count exceeds 2. As 240 bent components contribute one each,
$$
 \sum_{h\ne0}J(h\cdot H)\ge270. \tag{2}
$$
By Parseval a component with Walsh magnitudes at most 64 contributes at most 16.

## 2. Common row magnitudes and the second Walsh test

Write $f_y(x)=f(x,y)$. The absolute values $r(v)=|W_{f_y}(v)|$ do not depend on $y$. For a fixed nonzero $s$, the autocorrelation of $f+b\cdot B$ at $(s,0)$ vanishes for every $b\ne0$. This says the Fourier transform in $\pi(y)$ of the row autocorrelations at $s$ vanishes away from zero. Hence those autocorrelations are constant across rows, and their Fourier transforms give the claim.

Where $r(v)>0$, write $W_{f_y}(v)=r(v)(-1)^{p_v(y)}$. Then
$$
 W_f(v,w)=r(v)W_{p_v}(w). \tag{3}
$$
In addition, for every $u\in K$, $b\ne0$, the following signed list indexed by $y$ is itself a four-bit Walsh spectrum:
$$
 (-1)^{b\cdot g(y)}W_{f_y}(u+b\pi(y)). \tag{4}
$$
Indeed its Walsh transform has entries $\pm16$ by bentness, and inversion gives (4).

We repeatedly use the congruence, valid for every four-bit Boolean function $q$,
$$
 W_q(v)\equiv -2\operatorname{wt}(q)+4v\cdot d_q\pmod8,
 \quad d_q=\sum_{x:q(x)=1}x\in K. \tag{5}
$$
This follows by expanding $16[v=0]-2\sum_{x:q(x)=1}(-1)^{v\cdot x}$.

## 3. Odd rows

First record a four-bit observation. If a vector space of Boolean functions on four bits has every nonzero member of Walsh magnitude strictly below 8, then its dimension is at most two. Its even-weight members are bent by Parseval and have $d_q=0$ by (5). All odd-weight members therefore have a common $d_q=d$. For each odd member there is a sign $\epsilon$ such that $W_q(v)+2\epsilon(-1)^{v\cdot d}$ has only values $\pm4$, by (5) and the strict bound. Inversion changes only the entry at $d$ of the sign sequence. Parseval forces that entry to remain a sign, so this flips the value of $q$ at $d$. Flipping all odd members there is a linear operation on the space and makes every nonzero member bent. Three independent such components would define a vectorial bent map to three bits, whose fibers would have size 2 plus half the sum of seven signs, impossible.

If some $f$ has odd rows, all $r(v)$ are $2\bmod4$. By (1) and (3), each must be 2 or 6 since each slice is nonzero. For either magnitude, the only possible nonzero absolute value of $W_{p_v}$ is 16, so $p_v$ is affine. Reducing $W_{f_y}(v)=(-1)^{p_v(y)+p_v(0)} W_{f_0}(v)$ modulo 8 and using (5) gives
$$
 p_v(y)+p_v(0)=p_0(y)+p_0(0)+v\cdot(d_{f_y}+d_{f_0}).
$$
Thus $A(y)=d_{f_y}+d_{f_0}$ is linear, and inversion gives $f(x,y)=f_0(x+A(y))+p_0(y)+p_0(0)$. For an even-row component, (5) and the row magnitudes determine the residues modulo 8 regardless of signs, so $d_{f_y}$ is constant. Consequently any two odd-row components have the same $A$ by adding them. Adding one odd-row component to any even-row component now shows that every component factors through $x+A(y)$ modulo linear terms. Lifting multiplies the nonzero Walsh magnitudes by 16, violating the four-bit observation for the four-dimensional component space. Hence all rows are even for every component.

## 4. The possible even row spectra

By (5), the set $M$ where $r(v)\equiv4\pmod8$ is empty, the entire space, or an affine hyperplane. Since $\sum_v r(v)^2=256$, the only patterns of nonzero magnitudes are as follows.

| Row type | Magnitudes |
| --- | --- |
| Bent | sixteen 4's |
| Affine | one 16 |
| Plane | four 8's |
| Hyperplane I | seven 4's and one 12 |
| Hyperplane II | eight 4's and two 8's |

Bent rows imply global Walsh magnitudes at most 64 by (3). We will show that plane and hyperplane rows also cannot yield 96. In these arguments we may translate row frequencies by adding a linear form in $x$ to $f$. The validity of (1), (3), (4) is preserved.

## 5. Hyperplane rows

Translate $M$ to a linear hyperplane. In (4) the set of indices of magnitude $4\bmod8$ must itself be an affine hyperplane, by (5). As $b$ and $u$ vary, all affine hyperplanes occur as $\{t:u+bt\in M\}$. Hence $\pi$ pulls every affine hyperplane back to an affine hyperplane, so $\pi$ is affine. Relabel the $y$ coordinate by this affine permutation and write $\pi(y)=y$.

Here are the sign rules for either type of hyperplane spectrum. All identities of signs below use their binary exponents.
* In type I, flip the sign at the unique heavy frequency. The resulting signs on $M$ are affine. Indeed translating the heavy frequency to zero and possibly negating gives the Walsh spectrum of a weight-two function. Its nonzero-frequency entries on the support are $-4$ times a character.
* In type II, write the two outside locations as $n,n+d$, with $0\ne d\in M$. For the signs $p_v$ of a single spectrum one has
$$
 p_v+p_{v+d}=1+p_n+p_{n+d}\qquad(v\in M). \tag{6}
$$
To see this, put $C(x)=\sum_{v\in M}(-1)^{p_v+v\cdot x}$ and let $D(x)$ be the analogous sum on the two outside points. Inversion gives $C+2D=\pm4$. Translating $x$ by the nonzero annihilator of $M$ gives $C-2D=\pm4$, so $C$ vanishes wherever $D$ is nonzero. Its support is therefore contained in the hyperplane $(-1)^{d\cdot x}=-(-1)^{p_n+p_{n+d}}$, giving (6) by inversion. Removing a linear sign on $M$ makes the signs constant on pairs $v,v+d$. Their induced signs on $M/\langle d\rangle$ are bent since the nonzero magnitudes of $C$ are 4. Two bent functions on two bits differ by an affine function, as each has odd weight.

Thus in either type there is a fixed correction $Q(v)$ on $M$ such that
$$
 p_v(y)=Q(v)+\gamma(y)+v\cdot\lambda(y)\qquad(v\in M). \tag{7}
$$
For type I use the heavy-point indicator. For type II use any lift of a bent function on the two-bit quotient. The functions $\lambda(y)$ can be taken in a fixed linear complement of the annihilator of $M$. Both corrections transport under affine reindexing, since in type II the difference $d$ and quotient are transported as well.

Applying this rule to (4) shows that for every $u$ and every $b\ne0$,
$$
 \gamma(y)+(u+by)\cdot\lambda(y)+b\cdot g(y)
$$
is affine on $\{y:u+by\in M\}$. Varying $u$ by members of $M$ proves each coordinate of $\lambda$ affine on every affine hyperplane, hence globally affine, as every two-flat lies in a hyperplane. Subtracting $u\cdot\lambda(y)$ leaves $\gamma(y)+b\cdot(g(y)+y\lambda(y))$. For any independent binary directions $s,t$, there are three nonzero $b$ with $bs,bt\in M$, since these are two independent linear constraints. Summing the vanishing second differences along $s,t$ over those three choices cancels the $b$ terms and proves that $\gamma$ is affine. Hence all $p_v$, $v\in M$, are affine. Type I would give magnitude $12\cdot16$, impossible.

For type II the same argument shows $b\cdot(g(y)+y\lambda(y))$ is affine on both cosets of $b^{-1}M$, hence has degree at most two on the whole space by joining two affine restrictions along one bit. Therefore $g$ has degree at most two. Apply (6) to (4), pairing $y,y+d/b$ on the two outside locations and $z,z+d/b$ on $v,v+d\in M$, with $z=y+(n+v)/b$ and $u=n+by$. We obtain
$$
 p_n(y)+p_{n+d}(y+d/b)
 =1+p_v(z)+p_{v+d}(z+d/b)
  + b\cdot\big(\Delta_{d/b}\Delta_{(n+v)/b}g\big)(y),
$$
where $\Delta_s g(y)=g(y+s)+g(y)$. The right side is affine in $y$. By (6) within rows $p_n+p_{n+d}$ is affine as well, so all first differences of each outside phase are affine. Both phases have degree at most two. A four-bit quadratic has Walsh magnitudes in $\{0,4,8,16\}$ by the even rank of its polar form. Consequently (3) excludes 96 also in type II.

## 6. Plane rows

For a four-bit spectrum supported at four points with magnitude 8, the four points form an affine plane and the four signs have odd parity. Indeed the inverse sum of the four characters with these signs is always $\pm2$, so their product is always $-1$, giving both assertions. Translate the support to a binary plane $P$. Fix any $v_0\in P$. The signs on $P$ have the form
$$
 p_{v_0+v}(y)=p_{v_0}(y)+Q(v)+v\cdot\lambda(y)\quad(v\in P),
$$
where $Q(0)=0$ has odd parity on $P$ and $\lambda$ takes values in a fixed complement of $P^\perp$. This holds because any two sign patterns of odd parity on two bits differ by an affine function.

For $b\ne0$, $z\in K$, put $U=\pi^{-1}(z+b^{-1}P)$. Taking $u=v_0+bz$ in (4) proves $U$ is an affine plane and its four signs have odd parity. Since the contribution of $Q$ already has odd parity, we get
$$
 \sum_{y\in U}\big[p_{v_0}(y)+b\cdot\big(g(y)+(\pi(y)+z)\lambda(y)\big)\big]=0. \tag{8}
$$

If $P$ is a scalar multiple of $\mathbb F_4$, multiply $b$ by the three nonzero elements of $\mathbb F_4$ and add (8). The plane $U$ is unchanged, and $p_{v_0}$ has even parity on every such $U$. Any two distinct points can be separated by one of these planes, by choosing a field line through one of their images and missing the other. A coefficient of magnitude 12 for $p_{v_0}$ would mean it differs from an affine function at exactly two points. A separating plane would give odd parity, impossible. This excludes 96 by (3).

For the other planes we use the following elementary fact. If a Boolean function has even parity on every translate of every $cP$, $c\ne0$, then it is affine. Otherwise repeated differences would give a quadratic function of degree exactly two with the same property. Write its alternating polar form as $s\cdot T(t)$, with $T$ self-adjoint for the trace pairing. Write $P=p\langle1,r\rangle$ where $r$ generates $K$ over $\mathbb F_2$, since $r\notin\mathbb F_4$. Then $s\cdot T(rs)=0$ for all $s$. Polarizing shows $T$ composed with multiplication by $r$ is self-adjoint, so $T$ commutes with that multiplication. It must be multiplication by a scalar $k$, and $\operatorname{Tr}(ks^2)=0$ for every $s$ forces $k=0$, a contradiction.

The fact applies first to each coordinate of $\pi^{-1}$ because $U$ is an affine plane and hence its four points sum to zero. Relabel $y$ by $\pi$ so that $\pi(y)=y$. Varying $u$ by members of $P$ in the parity condition for (4) now gives even parity of each coordinate of $\lambda$ on all translates of $b^{-1}P$. Thus $\lambda$ is affine. The term $bz\cdot\lambda(y)$ in (8) sums to zero. Put $g'(y)=g(y)+y\lambda(y)$, $d=\sum_y y p_{v_0}(y)$ and $L(b)=\sum_y y (b\cdot g'(y))$. The map $L$ is binary linear. Since $p_{v_0}+b\cdot g'$ has even parity on every coset of $b^{-1}P$, summing the points of its support gives
$$
 b(d+L(b))\in P\qquad(b\in K).
$$
For each $w\in P^\perp$ the function $\operatorname{Tr}(wbL(b))$ is therefore linear. Polarizing implies $M_w L$ is self-adjoint, where $M_w$ denotes multiplication by $w$. Taking two independent $w,w'$ in $P^\perp$ proves $L$ commutes with $M_{w'/w}$, since $M_w L=L^*M_w$ and likewise for $w'$. Their ratio generates $K$, as otherwise $P^\perp$ and hence $P$ would be stable under multiplication by $\mathbb F_4$. Thus $L(b)=kb$ for some $k$. Unless $d=k=0$, the map $b\mapsto db+kb^2$ has rank at least three, impossible since its image lies in $P$. In particular $d=0$. A function differing from an affine function at two distinct points has nonzero support sum, so $p_{v_0}$ cannot attain Walsh magnitude 12. This completes the exclusion of 96 for every plane row type.

## 7. The affine rows and conclusion

The masks whose rows are affine form a subspace $E$, including zero. Their common row magnitude pattern implies a fixed linear part in $x$ for each mask, so each such component equals a linear form in $x$ plus some $G_h(y)$. These $G_h$ depend linearly on $h$, and every nonzero mask yields Walsh magnitudes of $G_h$ strictly below 8 by (3). Hence $\dim E\le2$ by the four-bit observation. At most two masks in $E$ give odd $G_h$. All others with $h\ne0$ give bent $G_h$ and contribute $J=16$. Each odd $G_h$ has ten magnitudes 2 and six magnitudes 6 by Parseval and thus contributes
$$
 J(h\cdot H)=16^4(10\cdot2^4+6\cdot6^4)/256^3=31.
$$
Every mask outside $E$ contributes at most 16 by the preceding sections. Therefore the sum in (2) is at most $15\cdot16+2(31-16)=270$. Equality requires $\dim E=2$. But in any nonzero horizontal direction $(s,0)$ the two independent masks in $E$ give constant derivatives. The derivative of $F$ thus has image size at most $256/4=64$, forcing a count of at least four and strict inequality in (2). This final contradiction proves the theorem.

AI-assisted research draft. The result has not been peer reviewed. No priority claim is made.
