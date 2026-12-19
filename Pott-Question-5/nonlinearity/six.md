# A six-input quotient of the bent complement

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

This is the structural part of the proof for six inputs in the quotient. Continue with [the cubic case](cubic.md) and [the remaining cases](outside.md).

Suppose $F=(B,H)$ has 240 bent components as in the [five-input proof](proof.md) and that $H$ factors through six inputs up to an affine map. Write $H=P(x)$ with $x\in\mathbb F_2^6$. Every derivative count for $P$ is a multiple of eight by the same argument as in that proof. For each scalar component $f=hP$, $k_h(v)=W_f(v)/8$ is integral. Indeed the eight-variable Walsh coefficients are divisible by 32, as can be seen by summing $W_{bB+hH}$ over $b$. At each frequency this gives 16 times a signed sum over $B^{-1}(0)$, which has odd size by taking $h=0$ and zero frequency. The fifteen nonzero $b$ contribute $16\bmod 32$, proving divisibility for $b=0$. The lift from six variables multiplies the nonzero Walsh values by four.

Let $S_h(v)=k_h(v)\bmod 2$ be a bit, and put $c_h(a)=\sum_v S_h(v)(-1)^{a\cdot v}$. Then $S_h$ is quadratic or lower. To see this, write $W_f(v)=64[v=0]-2\sum_{x:f(x)=1}\prod_{i:x_i=1}(1-2v_i)$. All degree-three and higher coefficients vanish modulo 16. After division by eight and reduction modulo two, the quadratic coefficient in positions $i,j$ is $\sum_x x_ix_j f(x)$ modulo two. Each $f$ has degree at most four because it lifts to the sum of two bent functions on eight variables. Thus this same coefficient is the degree-four coefficient of $f$ on the complementary four positions.

## The rank of the quadratic part

The autocorrelation satisfies $A_h(a)=\sum_v k_h(v)^2(-1)^{a\cdot v}$. Moreover $16\mid A_h(a)$ since $\operatorname{wt}(D_af)$ is divisible by eight. Now $k_h(v)^2\equiv S_h(v)\pmod4$. Subtracting the congruence at $a=0$ gives

$$
c_h(a)\equiv c_h(0)+8 a\cdot z_h\pmod{16}
$$

for some $z_h\in\mathbb F_2^6$ (take $z_h=\sum_v ((k_h(v)^2-S_h(v))/4)v$ modulo two).

A quadratic Boolean function on six variables of polar rank $r$ has Walsh spectrum supported on an affine $r$-flat with nonzero magnitudes $2^{6-r/2}$. This follows by a linear change reducing its quadratic part to $r/2$ disjoint products. Since $c_h=32[a=0]-W_{S_h}/2$, rank six would give values $\pm4$ modulo 16 with affine sign by the displayed congruence. This is impossible, since the dual of a nonsingular quadratic is again nonsingular quadratic by the same product normal form. Rank four would make $c_h\equiv8$ on precisely an affine four-flat and zero elsewhere, contradicting the congruence because an affine binary function cannot have weight 16 on six variables. Hence $r\le2$.

## A linear family of affine planes

Define $L_h=\{a:c_h(a)/16\text{ is odd}\}$. For rank zero it is empty. For rank two it is an affine two-flat with direction the image of the alternating matrix of the quadratic part of $S_h$.

The indicators $1_{L_h}$ vary linearly with $h$. Indeed $A_h(a)/16=4-\operatorname{wt}(D_a(hP))/8$ modulo two varies linearly in $h$ at each $a$, using divisibility by eight of every $D_aP$ fiber. Also $A_h(a)/16-c_h(a)/16$ modulo two has degree at most two in $a$. Expanding the signs as above proves this since every $k_h^2-S_h$ is a multiple of four. Consequently $1_{L_h}+1_{L_j}+1_{L_{h+j}}$ has degree at most two and support size at most 12, so vanishes by the minimum weight 16 of a nonzero quadratic or lower function in six variables.

All nonempty $L_h$ are therefore contained in a common affine three-flat. If there are two distinct ones, their symmetric difference is another two-flat, so their intersection is a line and their affine span $C$ has dimension three. Any further plane outside $C$ could meet $C$ in at most one line, which would have to be contained in each of these three planes, an impossibility. Inside $C$ the indicators are affine functions. Their linear space contains no constant one, so has dimension at most three.

In particular, **after a single choice of coordinates all quartic parts of the components of $P$ have the form $x_1x_2x_3\ell(y_1,y_2,y_3)$**, where $\ell$ is linear. Indeed the alternating matrices above have images in the common direction of $C$, so in an adapted basis their only possible nonzero entries are on pairs of the three $y$ positions. Taking complementary monomials gives the claim. The correspondence is invariant under these coordinate choices since it was defined by the intrinsic Walsh pairing. The quartic parts span a space of dimension at most three.

AI-assisted research draft. No priority claim is made.
