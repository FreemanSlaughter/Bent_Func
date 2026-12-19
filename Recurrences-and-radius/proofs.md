# The cyclic nonlinearity recurrence fails for every degree

[Castro, Medina and Stănică, Conjecture 2, p. 16](https://faculty.nps.edu/pstanica/research/2018AAECCLinRecWalsh.pdf), in the author manuscript of [their 2018 paper](https://doi.org/10.1007/s00200-018-0351-5), use affine distance on p. 7. For $k\ge2$ put
$$
 F_{k,n}(x)=\bigoplus_{i\bmod n}x_i x_{i+1}\cdots x_{i+k-1},
 \qquad u_n=\min_{g\text{ affine}}\operatorname{wt}(F_{k,n}+g).
$$
Indices are cyclic. The proposed characteristic polynomial is $X^k-2\sum_{j=0}^{k-2}X^j$.

**The cubic case.** Take $k=3$. At $n=3$ and $4$ the weights are 1 and 4. In the first case only 111 contributes. In the second precisely the four words of weight three contribute. Both weights are at most $2^{n-2}$, so the zero function is nearest by the triangle inequality, since every nonzero affine function has weight at least $2^{n-1}$. Thus $u_3=1$ and $u_4=4$.

At $n=6$ the all-ones word contributes six triples and hence gives zero. Every other word has at most one cyclic run of at least three ones. A run of length $r\ge3$ contributes $r-2$ triples, so the length must be three or five to give one. For length three choose its start in six ways, fix the two bounding zeros, and choose the remaining bit freely. For length five choose the single zero. This gives $6\cdot2+6=18$.

For any nonconstant affine $g$, choose a bit appearing in it and pair the 64 words by flipping this bit. Write $a,b,c,d$ for the neighbors at offsets $-2,-1,1,2$. The change in $F_{3,6}$ is $ab+bc+cd$. It vanishes when $b=c=0$ and is balanced in $a,d$ otherwise. Thus on $5/8$ of the 32 pairs, only $g$ changes. Each such pair contributes one to the weight of $F_{3,6}+g$, giving at least 20. The two constants give 18 and 46. Consequently
$$
 \boxed{u_6=18\ne 2(u_4+u_3)=10.}
$$
There is an earlier quadratic failure. At $k=2$, $F_{2,4}=(x_0+x_2)(x_1+x_3)$ has weight and nonlinearity four. The prediction $2u_2$ is zero counting both translates or two counting the coincident monomial once.

**The recurrence cannot even hold eventually.** For $n>k$, fix all variables outside $x_0,\ldots,x_{k-1}$ arbitrarily. The coefficient of $x_0\cdots x_{k-1}$ in $F_{k,n}+g$ remains one. Summing over the free bits modulo two gives one, since every lower-degree monomial has even weight there. Every restriction therefore has positive weight. With $a_n=u_n/2^n$, comparison with the two constants gives $2^{-k}\le a_n\le1/2$. The proposed recurrence would imply
$$
 a_n=\sum_{j=2}^k2^{1-j}a_{n-j}.
$$
Taking the limit superior gives $L\le(1-2^{1-k})L$, contradicting $L\ge2^{-k}$. Thus the recurrence fails infinitely often, independently of the convention at $n=k$.

**Why the Walsh identity can still hold.** The cubic example has $u_6=\operatorname{wt}(F_{3,6})$, exactly as predicted by the separate claim that the largest absolute Walsh coefficient occurs at zero. Write $E$ for the forward shift. The proposed polynomial has $p_k(2)=2$. If $p_k(E)$ annihilates the peak Walsh magnitude $M_n$, then $p_k(E)u_n=p_k(E)(2^{n-1}-M_n/2)=2^n$. In that setting $(X-2)p_k(X)$ gives a valid recurrence.

\clearpage

# The finite-field recurrence also fails by hand

[Yang, Hong and Xu, Conjecture 4.2, p. 4594](https://doi.org/10.3934/math.2020294) concerns exponential sums. Take $\ell=3$, write $\chi$ for the canonical nontrivial additive character of $\mathbb F_q$ and set $S_n=\sum_x\chi(f_n(x))$. At these parameters the proposed relation is
$$S_n=qS_{n-2}+q(q-1)S_{n-3}.$$
Both examples below use only the identity $\sum_x\chi(tx)=q[t=0]$, where brackets denote indicators. This identity follows by translating the sum when $t\ne0$.

## The original example, 144 versus 16

Use $q=4$, $i=2$, $j=1$. The polynomial is the sum of consecutive cubic products on a line, plus the product of the first two variables, the product of the last two, and the last variable. The field has characteristic two, $\chi(1)=1$, and $\chi$ is nontrivial.

- In three variables $a,b,c$, sum over $a$ to require $b(1+c)=0$. Therefore $S_3/4=\sum_{b(1+c)=0}\chi(c(b+1))$. The $b=0$ part vanishes. Otherwise $c=1$ and $\sum_{b\ne0}\chi(1+b)=-1$. Hence $S_3=-4$.
- In four variables sum over $a,d$. This requires $b(1+c)=0$ and $c(1+b)=1$. Only $(b,c)=(0,1)$ works, so $S_4=16$.
- In six variables $a,b,c,d,e,f$, summing over $a,f$ requires $b(1+c)=0$ and $e(1+d)=1$. Thus
$$
 S_6/16=\sum_{b(1+c)=0,\ d\ne1}\chi\big(cd(b+1/(1+d))\big).
$$
For $b=0$, summing over $c$ gives four in total. Otherwise $c=1$ and the sum is
$$
 \sum_{d\ne1}(4[d=0]-1)\chi(d/(1+d))=4+1=5,
$$
since $d\mapsto d/(1+d)$ permutes $\mathbb F_4\setminus\{1\}$. Thus $S_6=16(4+5)=144$ whereas $4S_4+12S_3=16$.

\clearpage

## A symmetric example valid over every field of order greater than two

Choose $i=j=1$, so now
$$
 f_n=x_1x_2+\sum_{t=1}^{n-2}x_tx_{t+1}x_{t+2}+x_{n-1}x_n.
$$
At $n=4$ summation over $a,d$ leaves $b(1+c)=c(1+b)=0$, giving two solutions and $S_4=2q^2$. At $n=5$ summation over $a,e$ leaves $b(1+c)=d(1+c)=0$ and phase $bcd$. For $c\ne-1$ this contributes $q-1$. For $c=-1$ the sum over $b,d$ contributes $q$. Thus $S_5=q^2(2q-1)$.

At $n=7$ sum over $a,d,g$. The remaining number of solutions, multiplied by $q^3$, is $S_7$. The equations are
$$
 b(1+c)=0,\qquad f(1+e)=0,\qquad bc+ce+ef=0.
$$

| Condition | Free choices and constraint | Count |
|---|---|---:|
| $c,e\ne-1$ | $b=f=0$, $ce=0$ | $2q-3$ |
| $c=-1$, $e\ne-1$ | $f=0$, $b=-e$ | $q-1$ |
| $c\ne-1$, $e=-1$ | $b=0$, $f=-c$ | $q-1$ |
| $c=e=-1$ | $b+f=1$ | $q$ |

Hence $S_7=q^3(5q-5)$ and
$$
 \boxed{S_7-qS_5-q(q-1)S_4=q^3(q-2)>0.}
$$
This includes every extension field in the conjecture. For $q=4$ it gives 960 instead of 832.

## Eventual validity is impossible as well

View a vector $v$ as a function of two field variables. Define $u(a,b)=\chi(ab)$ and $(Mv)(a,b)=\sum_c\chi(abc)v(b,c)$. Expanding gives $S_n=u^tM^{n-2}u$ for the symmetric example, with ordinary transpose. By Fourier inversion for each $b\ne0$, a vector in $\ker M$ vanishes outside $a=0$, and its remaining row sums to zero.

Every $v$ in the image of $M$ has $v(a,0)$ constant in $a$. If $v=Mw$ with $w$ in that image, then for $b\ne0$ the sum $\sum_a v(a,b)=q w(b,0)$ is constant over $b\ne0$. If $v$ is also in the kernel, its column at zero must be zero and its entries $v(0,b)$ for $b\ne0$ must all agree. Since their sum is zero over the complex numbers, all are zero. Thus $M$ acts invertibly on $\operatorname{im} M^2$.

For $n\ge7$ the discrepancy is $u^t M^{n-7}w$ with
$$ w=M^2\big(M^3-qM-q(q-1)I\big)u.$$
The characteristic polynomial on the invertible image gives a recurrence with nonzero constant term. If all sufficiently late discrepancies vanished, backward substitution would imply the discrepancy at seven was zero.

\clearpage

# The relative covering radius in nine variables

**Proposed computer-assisted theorem.** For binary Reed–Muller codes,
$$
 \boxed{\displaystyle
 \max_{f\in RM(6,9)}\ \min_{g\in RM(5,9)}\operatorname{wt}(f+g)=32.}
$$

[Dougherty, Mauldin and Tiefenbruck, §9, pp. 14–15](https://arxiv.org/abs/2106.13910) report bounds 28 and 32 and conjecture equality at 32. Here $RM(r,n)$ consists of truth tables of Boolean polynomials of degree at most $r$ on $n$ variables. The maximum is restricted to $RM(6,9)$. The full covering radius of $RM(5,9)$ is a separate question.

The main step is the lower bound. We specify one coset, reduce all possible smaller supports to **724 cases**, and prove a parity obstruction in each by exact binary arithmetic. The check uses the Python standard library. The upper bound uses the published classification of cubic forms. The lower bound is independent of that classification.

## Binary moments describe a coset

For an indicator with support $A\subseteq\mathbb F_2^9$ set
$$
 m_I(A)=\sum_{p\in A}\prod_{i\in I}p_i\quad\text{in }\mathbb F_2,
$$
including $m_\varnothing=|A|\bmod 2$. This is the sum of the algebraic normal form coefficients indexed by supersets of $I^c$, since summation over the cube kills every monomial missing a variable. Starting with $I=\varnothing$ and increasing $|I|$, we see that vanishing moments through order two are equivalent to degree at most six. In that case the moments on triples are exactly the coefficients of the complementary degree-six monomials. Their values specify one coset modulo $RM(5,9)$.

Regard each point $p$ as a binary linear functional on a nine-dimensional space $V$. The prescribed third moments comprise the alternating trilinear form
$$
 T(u,v,w)=\sum_{p\in A}p(u)p(v)p(w).
$$
Alternation follows from the vanishing lower moments. The moments through order three are unchanged by a translation of all points, by expansion. Inserting two copies of one point also preserves all these moments. Since the weight is even, we may therefore test all weights below 32 by testing multisets of exactly 30 points, allowing coincidences.

## The example

Let $F=\mathbb F_2[a]/(a^3+a+1)$ and use the ordered binary basis $1,a,a^2$. Denote extraction of the constant coefficient by $\lambda$. This is also the field trace, since the traces of the three basis elements are $1,0,0$. For $V=F^3$ with coordinates $x,y,z$, take
$$
 T(u,v,w)=\lambda(\det_F(u,v,w))+\det_{\mathbb F_2}(u_z,v_z,w_z).
$$
The second determinant takes the three binary coordinate columns of the last field components. In the $x,y,z$ basis order, this tensor has ones precisely at

**147, 159, 168, 249, 258, 267, 269, 348, 357, 359, 368, 369, 789.**

For example, 147 denotes the triple $\{1,4,7\}$. Summing the monomials on the six complementary variables for each listed triple gives an explicit polynomial. The last triple matters. Our obstruction is that after imposing every other moment, this last moment cannot equal one on 30 points.

\clearpage

## A witness of weight 32

A 32-point realization, with $p$ encoded by $\sum_{j=1}^9 p_j2^{j-1}$, is

    10 19 50 75 76 80 83 111 171 204 208 216 223 240 299 330
    341 344 351 356 357 370 384 389 395 405 432 448 453 484 485 495

The verification of the lower bound starts with the tensor alone. This realization checks attainability and identifies the form with class 301 of the published list.

## Projecting the putative 30 points

Write $V=H\oplus F$ where $H=F^2$ comprises the first two field coordinates. A point has a site $p\in H^*$ and a three-bit label on the last copy of $F$. Project the 30 points to their sites and let $S$ be the sites occurring an odd number of times. Keep one singleton at each site in $S$ and group the rest into pairs at a list of sites $P$, with repetition permitted.

The indicator of $S$ is orthogonal to every polynomial of degree at most three, since $T$ vanishes on $H^3$. By the same monomial argument in six variables it has degree at most two. A quadratic $Q$ of polar rank $2r$ is balanced if $Q+Q(0)$ is nonzero on the radical. Otherwise it has weight $32\pm 2^{5-r}$, by writing its quadratic part as a sum of $r$ independent products in a symplectic basis and multiplying their absolute biases $1/2$. Thus the only possibilities below 32 are
$$
 w=|S|\in\{0,16,24,28\},\qquad |P|=(30-w)/2.
$$

For $t\in F$ define the alternating form on $H$
$$B_t(u,v)=\lambda\big(t\det_F(u,v)\big).$$
It is nonsingular for $t\ne0$, since for $u\ne0$ the determinant ranges over $F$ as $v$ varies. Write $e(p)$ for the 22-bit vector of evaluations $1,p_i,p_i p_j$ for $1\le i<j\le6$, in order of degree. Let $\tau_t$ have its first seven bits zero and its last 15 equal to the upper-triangle entries of $B_t$. For a row $b_t$ of 30 label bits evaluated on $t$, the moments involving one label bit are exactly
$$
 \sum_{j=1}^{30}b_t(j)e(p_j)=\tau_t. \tag{1}
$$
It suffices to impose (1) for $t=1,a,a^2$.

The following symmetries will reduce the enumeration. Every $G\in GL(2,F)$ acting on $H$ extends to $(h,z)\mapsto(Gh,(\det G)^{-1}z)$ preserving $T$. Indeed the field determinant is unchanged, and any invertible binary transformation on the last three bits has binary determinant one. Simultaneous squaring of all three field entries also preserves $T$ by trace invariance. Points transform by pullback. These symmetries preserve the target tensor, including the required last triple.

\clearpage

# Enumerating the projected configurations

## Nonzero projected weight

**Quadratic supports.** In six variables there are $2^{15}$ quadratic parts, one bit per distinct pair of variables. All functions of weight below 32 with the same quadratic part are translates. To prove this, the linear difference of two such functions must vanish on the radical of their common polar form. Every such linear form is a contraction of that polar form, and hence can be removed by a translation. A remaining constant one would complement the weight, which is impossible. A representative below weight 32 always exists by choosing the linear part to cancel the restriction to the radical, and then choosing the constant.

The file `orbit.py` traverses these $2^{15}$ parts under the pullbacks of four operations on $H$, namely swapping $x,y$, replacing $x$ by $x+y$, replacing $x$ by $ax$, and squaring both coordinates. The corresponding actions on $z$ are understood. Only preservation of $T$ is needed. It is immaterial whether the operations generate its full stabilizer. The action on quadratic parts is linear and the code computes it on the 15 basis monomials by binary second differences. The orbit sizes sum to $651+18{,}228+13{,}888+1=32{,}768$, including the zero part.

**Necessary span condition.** For a representative $S$, work modulo $U=\langle e(p):p\in S\rangle$. Write $v(p)=e(p)+U$ and $D=\langle\tau_1+U,\tau_a+U,\tau_{a^2}+U\rangle$. In (1) a pair at $p$ contributes the difference of its two label bits times $e(p)$. We therefore require
$$
                D\subseteq\langle v(p):p\in P\rangle. \tag{2}
$$
At weights 28 and 24 the list $P$ has one or three entries. The checker tries every multiset of that size from the 64 sites.

At weight 16 there are seven entries. In both support orbits, $D$ has dimension three, which the checker verifies. Pass to the further quotient modulo $D$. If (2) holds, the images of the seven vectors there span a space $L$ of dimension $d\le4$, and their span before the second quotient has dimension $d+3$. Thus it suffices to enumerate $L$ by taking every independent subset of at most four distinct nonzero further images. Include the empty subset.

For each $L$, collect **all** sites with nonzero $v(p)$ whose further image lies in $L$, including those mapping to zero in the second quotient. If fewer than $d+3$ sites occur or their $v(p)$ do not span $D$, discard the case. The code verifies that every surviving pool has $d=4$. Hence any valid list has rank seven and must consist of seven distinct sites with nonzero $v(p)$. Trying all seven-element subsets of each surviving pool and rechecking (2) is exhaustive. No assumption about distinct sites was made to obtain this rank conclusion.

Finally identify lists related by translations preserving $S$. The code uses the smallest sorted list in each translation orbit. The checks in `sieve.py` and `parity.py` give the following counts.

| $w$ | Quadratic parts | Support orbits | Lists after (2) | After translations |
|---:|---:|---:|---:|---:|
|16|651|2|1,920|120|
|24|18,228|7|704|176|
|28|13,888|8|344|344|

\clearpage

## Zero projected weight

There are now 15 pairs. For each nonzero $t\in F$ mark a pair if its two labels differ on $t$. Call this list of marked sites the cut for $t$. The number $k_t$ of marked pairs is even and the six-row matrix $M$ of their sites satisfies
$$ M\mathbf1=0,\qquad MM^t=B_t $$
by (1). The even subspace of length $k_t$ has dot product of rank $k_t-2$ for positive even $k_t$. Since $B_t$ has rank six, $k_t\ge8$. Each pair is marked in at most four directions, so $\sum_{t\ne0} k_t\le60$. At most two cuts exceed eight and none exceeds twelve.

We can assume the cuts for $1,a,a^2$ all have size eight. For each exceptional direction at most three nonzero scalars $s$ make it one of $s,sa,sa^2$. At most six of seven scalars are forbidden. The permitted rescaling on $z$ extends to a symmetry of $T$ as above.

**Eight-site cuts.** Translate one of the marked sites to zero and call the other seven columns $N$. Then $NN^t=B_t$ and $N\mathbf1=0$, so the only relation among the seven columns is their total sum. The eight sites are distinct. Moreover,
$$
 N^t B_t^{-1} N=I+J
$$
with $J$ all ones, because the left side fixes the row space of $N$, the even subspace of length seven, and kills the all-ones vector. Thus the seven nonzero sites have pairwise inverse-form pairing one.

The file `zero.py` identifies $H$ with its dual using $B_t$ and lists all seven-element sets with pairwise pairing one, extending a partial set by candidates paired to one with every earlier point. It finds 288 cuts containing zero, in 36 translation classes for each direction. It explicitly checks that the determinant-one matrices on $H$ act transitively on the first cut's 36 classes. Since they fix $z$, we may fix the first cut $A$ and let $B,C$ run through all translates of all classes for the two remaining directions.

The first two marked index sets have symmetric difference of size $k_{1+a}\le12$. Their common indices therefore give $|A\cap B|\ge2$. Also $|A\cup B\cup C|\le15$, even if different pairs share a site. Exactly 84 triples survive these two filters. The checker verifies that every union has size 15. Hence each site carries precisely one pair, and the three membership bits are exactly its label difference. This also rules out padding by coincident points in this case.

The 84 triples complete the list of $120+176+344+84=724$ cases passed to the last step.

\clearpage

# The obstruction in the last coordinate

The final test in `parity.py` is the same for all four weights. It uses binary elimination and a quadratic identity. No randomized sampling enters this proof.

## Fix the possible pair differences

Order the 30 columns as the singletons, the first members of all pairs, then their second members. Write $E$ for the matrix with columns $e(p_j)$, and $K=\ker E$. For a 30-bit row $b$ let $\Delta b$ be the vector of pair differences, one bit per pair. All additions in this section are binary. The solution set of (1) for each basis direction $t$ is a particular solution plus $K$.

When $w>0$, the checker computes a basis of $\Delta K$ from the images of a basis of $K$. It finds dimension at most one in every case. For each of the three label rows independently, take one solution for each possible pair-difference vector by adding the corresponding combination of lifted basis vectors. There are at most eight joint choices. When $w=0$, the cuts have already fixed the differences. Placing their indicators in the first half and zeros in the second half supplies the particular solutions, and (1) is checked directly.

With the differences fixed, all variations of an individual row form $K_0=K\cap\ker\Delta$. A basis consists of the two-bit indicator of each pair, together with a basis of the kernel on the singleton columns alone, extended by zeros. This is exact because equal bits on a pair cancel from (1).

## Solve the remaining mixed equations

Let $U'$ be the span of the all-ones row and the six coordinate rows of the 30 projected sites. For 30-bit rows write
$$
 [b,c,d]=\sum_{j=1}^{30} b_jc_jd_j.
$$
The program checks by trilinearity, using all ordered basis or generating triples **including repetitions**, that
$$
 [U',U',U']=0,\qquad [K_0,K_0,U']=0,\qquad [K_0,K_0,K_0]=0. \tag{3}
$$
The first identity checks the moments without labels. For the other two, the code tests the displayed pair indicators and singleton kernel basis. This step is a finite identity check on each projection. It does not assume that an arbitrary binary kernel has these properties.

Write $b_1,b_2,b_3$ for the three label rows. We still need all 21 equations
$$
 [b_i,b_j,u]=0\qquad(i<j,\quad u\text{ one of the seven generators of }U').
$$
The equation with $u=\mathbf1$ enforces the second moment of a label pair. The other six enforce the third moments with two label bits and one site bit. By the second identity of (3), these equations are affine linear in the three independent variations from $K_0$. The program evaluates their constant term and the change along each basis direction, then solves the resulting binary linear system. A contradictory system gives no completion.

\clearpage

## Why finitely many parity tests suffice

On the remaining affine solution space, the required last moment is
$$
                         Q=[b_1,b_2,b_3]=1.
$$
As a function of the free coefficients, $Q$ has degree at most two. The degree-three part vanishes by the third identity of (3). If a polynomial of degree at most two over the binary field is zero at the origin, every basis vector and every sum of two distinct basis vectors, it vanishes identically. These evaluations recover its constant, linear and quadratic coefficients in turn.

For every consistent affine system, these tests all give **zero**. This excludes the required last moment. As a positive control the same calculation counts the cases that would be possible if the last target bit were zero.

| Projected weight | Configurations tested | Allow last bit 0 | Allow last bit 1 |
|---:|---:|---:|---:|
| 0 | 84 | 84 | 0 |
| 16 | 120 | 54 | 0 |
| 24 | 176 | 21 | 0 |
| 28 | 344 | 1 | 0 |
| **Total** | **724** | **160** | **0** |

The counts are configurations, not numbers of functions. The parity obstruction excludes every 30-point multiset, including those obtained by padding a smaller support. Thus the exhibited degree-six polynomial has fifth-order nonlinearity at least 32. The explicit realization gives equality for that polynomial.

## Upper bound and verification scope

The upper bound 32 is already stated in [Dougherty, Mauldin and Tiefenbruck, §9](https://arxiv.org/abs/2106.13910). We also verified its numerical part against the [Brier–Langevin list of 349 cubic representatives](https://langevin.univ-tln.fr/project/cubics/classification.txt). The homogeneous cubic coefficients modulo lower degrees transform under binary linear substitution as an alternating third moment tensor. Indeed repeated indices lower the squarefree degree, and the coefficients on distinct indices are the corresponding minors. Thus these representatives cover the third moments under change of basis.

For each numbered representative, `upper.py` verifies the vanishing lower moments of a supplied witness of size at most 32 and compares every triple. For class 301 the invertible map with row masks
$$ (8,461,237,323,270,92,1,178,226) $$
produces the displayed example. The program verifies both invertibility and all the transformed moments. Taking the published orbit classification as input gives the upper bound, completing the proposed computer-assisted proof.

**How to repeat the check.** From the directory containing this note run `python3 -B certificate/run.py` with Python 3.10 or newer. Assertions must be enabled. No third-party packages or network access are needed. The file `certificate/checked.txt` records the expected output. This proof has also been compared with the earlier, larger enumeration. The two checks share the mathematical choice of tensor and projection. They use different enumerations and different treatments of the remaining label equations. Neither is a formal proof-assistant verification. No claim of publication priority is made.
