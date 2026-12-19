# Full polar rank is impossible after division by eight

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Suppose a thirteen-variable Walsh spectrum has peak 96 and is divisible by eight. Write $T=W/8$ and $T\equiv q+2p\pmod4$ with $q,p$ binary. Then $\mathbb ET^2=128$ and $q$ is quadratic. We claim $q$ cannot have polar rank twelve.

Assume otherwise, and take twelve core variables $x$ and one radical variable $y$. As in the mixed-residue proof write $D_d$ for the elementary symmetric polynomial of order $d$ in the six core pairs, and $Q=D_1$. Take coordinates so that
$$
 q=Q+\ell(x)+\delta y,
$$
with $\ell$ affine. By the integer lift argument, $p$ has degree-four part $D_2$, and $S=(1+q)p$ has leading part $D_3$. Put $\alpha=\Pr(q=1)\ge63/128$, $e=\Pr(S=1)$. The caps $12,11,10$ according to the residue of $T$ give
$$
 23\alpha+44e\le16.
$$
The support lemma yields $8192e\ge2\cdot364=728$.

## The radical variable

Write $yB(x)$ for the part of the cubic component of $p$ involving $y$. Then in degree five the part of $S$ involving $y$ is $y(QB+\delta D_2)$, with products taken in the exterior algebra. Use the refined support lemma of the rank-ten proof with the twelve core variables. For
$$
 K=\ker(D_3\colon\Lambda^4\to\Lambda^{10}),
$$
the pairing on $K\times K$ taking $(u,v)$ to the top coefficient of $u(QB+\delta D_2)v$ contributes its rank in addition to 728. Indeed we select the block from core inputs of degree four to outputs containing $y$ and core degree eight, then use the complementary degree-four kernel to pair against the quotient by the leading image.

If $B\notin\{0,Q\}$, the same symplectic basis and weight argument as in the rank-ten proof gives rank at least that for $Qx_1x_3$, namely 148. If $B\in\{0,Q\}$ but $\delta=1$, then $QB=0$ in the exterior algebra and the rank for $D_2$ is 364. Either estimate is impossible since $23\cdot63/128+44(728+148)/8192>16$.

Thus $q$ is independent of $y$ and $D_yp=p(x,0)+p(x,1)$ equals $\lambda q+a(x)$ with $a$ affine. If $a\ne0$, then $\Pr(q=0,a=1)\ge62/256$ by the quadratic bias formula (a nonconstant affine bit has zero bias). This probability is at most $2e$ by comparing the two slices, yet $2e\le2(16-23\cdot63/128)/44<62/256$. Therefore $a=0$. Multiplying $W$ by $(-1)^{\lambda y}$ adds $\lambda yq$ to $p$, so we may take $p$ independent of $y$ too. The operation preserves $S$.

## The two restrictions

Set $t=T(x,0)$ and $u=T(x,1)$. Then $t\equiv u\pmod4$ and
$$
 A=(t+u)/2,\qquad B_0=(t-u)/2
$$
are the Walsh spectra of two Boolean restrictions on twelve variables, divided by eight. In particular $\mathbb EA^2=\mathbb EB_0^2=64$. Write
$$
 I=[t\equiv2\pmod4],\quad J=[A\equiv2\pmod4],\quad K_0=[B_0\equiv2\pmod4],
$$
$$
 d=144-23q-44I-A^2-B_0^2.
$$
We have $I=S$, $d\ge0$ and $\mathbb Ed=16-23\alpha-44e$. Since $A\bmod2=q$, the same leading-part argument gives $\mathbb EJ\ge364/4096$. Also $B_0$ is even, so $K_0=B_0/2\bmod2$ has degree at most three by the Walsh coefficient divisibility.

For $-12\le t,u\le12$ congruent modulo four, the following two elementary inequalities hold.
$$
 A^2+7d\ge121q+120J-20I+20K_0,\qquad
 K_0=0\ \Longrightarrow\ A^2+4d\ge121q+100J.
$$
The companion checker verifies them on all 157 ordered pairs, along with the ranks above. The first gives
$$
 20\mathbb E K_0\le176-282\alpha-288e-120\mathbb EJ
 \le176-282\cdot63/128-408\cdot364/4096=121/128.
$$
Thus $\mathbb E K_0<1/8$, so the cubic $K_0$ vanishes identically. The second inequality now gives
$$
 64\ge121\alpha+100\mathbb EJ-4(16-23\alpha-44e)\ge16733/256>64,
$$
a contradiction.
