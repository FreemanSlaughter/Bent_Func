# Coupling the eight-dimensional slices in B2

Assume $W=16P$ has peak 48 and the even quotients are precisely the eight-flat $t=0$, where $t$ runs over three bits. Write $P_t$ for a slice, $k_t$ for the number of small entries in a nonzero slice, $K=\sum k_t$ and $Z=192-2K$ for the number of zeros. On every nonzero slice write $P_t=3s_t-4h_t$, where $s_t$ is the quartic residue sign and $h_t=s_t[|P_t|=1]$.

## Two quartics on eight bits

The zero set on $t=0$ has indicator $D=1+P_0/2\bmod 2$ of degree at most four by the integer character expansion of $W$. Thus
$$
 K\le80 \quad\text{or}\quad K\in\{81,82,84,88,96\}.
$$
Indeed the possible weights below 32 in $RM(4,8)$ are $0,16,24,28,30$ by Kasami–Tokura.

Let $F$ be the input sign, with input coordinates $(b,x)$ dual to $(t,z)$. Put
$$
 X_t(x)=\tfrac12\sum_b F(b,x)(-1)^{b\cdot t}.
$$
Then $\widehat X_t=8P_t$ in eight bits, and the common parity $Y(x)=X_t(x)\bmod2$ is independent of $t$. Indeed the magnitude pattern of each row, up to order, is one 4 and seven zeros, four 2s and four zeros, or one 3 and seven 1s. This follows from Parseval and common parity.

The bit $Y$ is also quartic, with degree-four coefficients complementary to those of $D$. To see this put $V=P_0/2$, so $X_0=\widehat V/16$. A monomial on $j$ frequency bits in $\widehat V$ has coefficient $(-2)^j$ times the sum of $V$ on the corresponding input slice. After division by 16, orders higher than four vanish modulo two. At order four the parity is the sum of $1+D$ on a four-flat, giving the coefficient on the four remaining indices.

## A simultaneous counting identity

Set $A=\operatorname{wt}(Y)$ and let $n_t$ count rows with $|X_t|\ge3$. Each row contributes at most once among all $n_t$. From the zero slice we get
$$
 A\le\sum X_0^2=256-Z=64+2K,\qquad A\equiv64+2K\pmod4.
$$
For $t\ne0$ put $d_t=\widehat h_t$ and $q_t=\#\{x:3\nmid d_t(x)\}$. Walsh inversion gives $32X_t=3\widehat{s_t}-4d_t$, hence $X_t\equiv d_t\pmod3$. The pointwise identity
$$
 4[3\nmid X_t]=X_t^2+3Y-12[|X_t|\ge3]
$$
and Parseval imply
$$
 4q_t=576-2k_t+3A-12n_t.
$$
In particular $\sum_{t\ne0}q_t\ge(960-2K+21A)/4$.

A slice with $k_t=0$ forces $A=64$ because all its values of $X_t$ are then 0 or $\pm3$. A slice with $k_t=1$ forces $A=162$. Indeed translate and modulate to normalize $h_t$ to a positive mass at zero. Then $X_t$ has values $1,-2,4$, with sum $-8$ and squared norm 574. Their counts are $162,91,3$. For $k_t=2$, normalize both masses to one, at zero and a nonzero point $a$. On $a^\perp$ the values are $-1,2,-4$ with sum $-8$. If $C$ have value $-4$ then $88-2C$ have value $-1$. On the complementary half all values are $0,\pm3$ and the total energy 572 forces $36-2C$ nonzero values. Thus $A=124-4C$.

## The endpoint with 59 small coefficients

Use the rank-four exclusion above together with the earlier rank-two and rank-six exclusions. For clarity, extend $s$ to the full frequency space by $s=(-1)^{(W+16[t\ne0])/32}$. Its phase is quartic, so $\widehat s$ is a constant plus 16 times an affine bit modulo 32 by the quartic coefficient bound. On $c\cdot t=1$ the restricted transform is a signed half-difference of two such values at arguments differing by $(c,0)$. Hence at most four hyperplanes have odd residue, namely those with $c\cdot v=1$ for a fixed $v$. The others have $m_c\ge36$. Hence $4K\ge4\cdot32+3\cdot36=236$, since each nonzero slice occurs four times. Thus **$K\ge59$ and $Z\le74$**. At $K=59$ equality forces $v\ne0$, $k_v=5$ and $k_t=9$ for $t\ne0,v$, using $\sum_{c\cdot t=1}m_c=2K+2k_t$.

Each of the four odd hyperplanes gives a bent sign $\beta$ on the common eight-flat $t=v$ satisfying $h_v=-\beta$ on its five marked sites. Indeed the odd hyperplane result gives a bent quadratic sign $\chi$ in ten dimensions with $s=-\chi^*$ at all marked sites. The polar matrix of $\chi$ is the matrix of second binary moments of the 32 sites. Its two-by-two principal block for the two free slice indices is nonsingular, since all four counts are odd. The inverse polar matrix, which belongs to $\chi^*$, thus has nonsingular complementary principal block by the Schur complement formula. Restricting $\chi^*$ gives the asserted $\beta$.

Put $\beta'=\widehat\beta/16$. Then the histogram of $\beta'd_v$ on the values $-5,-3,-1,1,3,5$ must be one of the ten rows in the accompanying transcript. This test uses only the marked sites and the quadratic signs. To justify the enumeration, put the five sites in their affine span of dimension $r$, translate one to zero and choose a basis from the others. The sites become zero, the units, and in dimension three the additional point $e_1+e_2$ after a suitable choice of origin and basis. Indeed the unique affine dependence then has size four. Multiplying $\beta,h_v$ by a common affine sign preserves the histogram up to permutation of the dual inputs, so write $\beta|_{\rm span}=(-1)^q$ with $q$ a homogeneous quadratic. For a fixed dual index $a$ of this span, the value of $d_v$ is minus the sum of $(-1)^{q(z)+a\cdot z}$ on the five points. The sum of $\beta'$ over that fibre is $16\widehat{(-1)^q}(a)/2^r$ by orthogonality. This fixes both sign counts on the fibre. Enumerating all $8+64$ forms yields the ten histograms. Counting entries of magnitude three shows $q_v\in\{128,176,224\}$, hence
$$
 n_v\in\{A/4+9/2,\ A/4-23/2,\ A/4-55/2\}.
$$
The restrictions do not establish existence at this endpoint.

## Correlations of the four bent signs

At $K=59$ we obtain a simultaneous condition in addition to the four individual histogram tests. The four dual signs $\beta'_c$ on $t=v$ have pairwise inner products **64 or 128**. They agree all together at $112,128,144$ or $160$ of the 256 sites.

To prove this, work on the input side of the slice transforms $d_t$. Every $d_t$ for $t\ne0$ is odd. Write $\eta_t(x)$ for the sign congruent to it modulo four. It is an affine sign in $x$ by character expansion. For $c\ne0$ put $I_c=\{t:c\cdot t=1\}$. The sum of $d_t$ over $I_c$ is two modulo four if $c\cdot v=1$ and zero otherwise. Indeed it is a value of the ten-bit transform of $h$ on that flat. In the earlier notation $\widehat h=3\widehat s/4-32\sigma$. Thus
$$
 \prod_{t\in I_c}\eta_t=(-1)^{c\cdot v}.
$$

We may assume $\eta_v=-1$ and $\eta_t=1$ at the six other nonzero indices. To see this, remove the factor $(-1)^{[t=v]}$ from $\eta_t$. For each $x$ the remaining seven sign bits as a vector in the $t$ index are orthogonal to the three independent rows $(t_i)_{t\ne0}$. Their four-dimensional orthogonal complement consists exactly of the restrictions of affine functions on three bits. Hence the correcting sign is $(-1)^{a(x)+t\cdot b(x)}$ with $a,b$ affine in $x$ by linear interpolation. Multiplying $d_t$ by it is a translation and modulation on each frequency slice. On the entire space it is induced by an affine input shear and an affine output addition. On $t=v$ every restricted dual sign changes by the same modulation and permutation, preserving the inner products. Equivalently, on the input side of any ten-flat the operation permutes the four Walsh rows over each $x$ and changes their common sign, which gives the same correction to the signs on the four slices upon inversion.

Now set $d_t=\eta_t(1+4a_t)$ and $\lambda_c=(-1)^{\sum_{t\in I_c}a_t}$. These signs obey $\lambda_c\lambda_{c'}=\lambda_{c+c'}$ for distinct $c,c'$, by symmetric difference. Use two-bit affine coordinates for $I_c$ and write $H_2$ for the Walsh transform in those coordinates.

If $c\cdot v=1$, the quadratic sign $\chi$ from the odd case represents $H_2d/2$ modulo four. Thus
$$
 \chi(j,x)=(H_2\eta)(j)\lambda_c(x)/2,
$$
since $H_2\eta$ has entries $\pm2$ and the correction modulo four is independent of $j$. Transforming in $j$ and then $x$ gives $\beta'_c=-\lambda_c$ on the common slice $v$.

For $e\ne0$ with $e\cdot v=0$, we have $m_e=36$. Here $r=\widehat s/16$ on the corresponding ten-flat. Its parity $Q$ equals the parity of $\widehat h/4=3r-8\sigma$. In the same coordinates,
$$
 Q(j,x)=[j=0]+\sum_{t\in I_e}a_t(x)\pmod2,
 \qquad \operatorname{wt}(Q)=512-\sum_x\lambda_e(x).
$$
The earlier parity bounds give $224\le\operatorname{wt}(Q)\le472$. The projection inequality excludes 256, leaving only 384 and 448. Hence the sum of $\lambda_e$ is 128 or 64. The six products of pairs of the four signs in question give each of these three $\lambda_e$ twice. At each $x$ all four agree exactly when the three $\lambda_e(x)$ equal one. The indicator is $(1+\sum_e\lambda_e)/4$ since the three multiply to one. Summing gives the stated possibilities.
