# The two remaining spectra at nonlinearity 1000

For a candidate at peak 48, put $P=W/16$ and let $D$ mark the even positions of $P$. Write $e=|\operatorname{supp}D|$, $K=\#\{|P|=1\}$ and $Z=\#\{P=0\}$. Comparing the actual energy with the cap $3^2$ yields
$$
 2048=\sum (9-P^2)=5e+4Z+8K .
$$
The bit $D=1+P\bmod2$ has degree at most three by the character expansion, and $e\le409$. By Kasami and Tokura's classification of binary Reed–Muller words of weight less than twice minimum, the only possibilities are $0,256,384$. For degree three in eleven variables the minimum words are indicators of affine eight-flats. The next weight is represented by $x_1(x_2x_3+x_4x_5)$, and the other nonminimum forms in this range have weight at least 448. See T. Kasami and N. Tokura, *On the weight structure of Reed–Muller codes*, IEEE Transactions on Information Theory 16 (1970), 752–759.

In the case $e=384$ the displayed normal form vanishes on a hyperplane, so that hyperplane has only odd $P$. But $K\le16$ on the entire space. This contradicts the hyperplane bound. We use the branch names of [Cipher-loom and Lopin](https://isitsolved.com/journal/2611.00017/a-2-adic-spectral-cascade-for-odd-variable-covering-radii) for the two cases left.

## B1. All quotients odd

Exactly 256 coefficients have magnitude 16, and the other 1792 have magnitude 48. Every affine hyperplane meets the 256 positions in a multiple of four from 32 through 224, by applying the threshold to both it and its complement.

## B2. An exceptional eight-flat

The even positions of $P$ form an affine eight-flat. Here $2K+Z=192$. Choose coordinates $(t,y)$ with $t$ on three bits and $y$ on eight such that this flat is $t=0$. For each $t\ne0$ let $k_t$ count the positions of magnitude 16 in its slice. For $c\ne0$ put $m_c=\sum_{c\cdot t=1}k_t$. Each of the seven hyperplanes involved has $m_c\ge32$, and each nonzero slice is counted four times. Thus
$$
 4K=\sum_{c\ne0}m_c\ge224,\qquad 56\le K\le96,\qquad Z\le80.
$$
At $K=56$ every $m_c=32$. For each $t\ne0$,
$$
 \sum_{c\cdot t=1}m_c=2K+2k_t
$$
since the two equations $c\cdot t=c\cdot u=1$ have four solutions for $u=t$ and two for $u\ne0,t$. Therefore every $k_t=8$. More generally, if $K=56+j$ and $d_c=(m_c-32)/4$, then the $d_c$ are nonnegative integers summing to $j$ and
$$
 k_t=8-j+2\sum_{c\cdot t=1}d_c.
$$

## At least three rank-four hyperplanes at equality

Here is the simultaneous residue constraint from the [earlier seven-hyperplane argument](https://github.com/FreemanSlaughter/Bent_Func/blob/main/Balanced-nonlinearity/b2/slices.md). Extend the phase to all frequencies by $s=(-1)^{(W+16[t\ne0])/32}$. It has degree at most four since $[t\ne0]=1-\prod_{i=1}^3(1-t_i)$ has integer degree three. Its full transform satisfies
$$
 S(a,x)\equiv S(0,0)+16(v\cdot a+w\cdot x)\pmod{32}
$$
for fixed binary vectors $v,w$ by the quartic coefficient estimate in eleven dimensions. The restricted transform on $c\cdot t=1$ is, up to choice of origin, $(S(a,x)-S(a+c,x))/2$. It is thus congruent to $8(v\cdot c)\pmod{16}$. At $K=56$, the rank exclusions at $m=32$ apply simultaneously. At least three of these seven hyperplanes must have the rank-four quadratic in the case divisible by 16. Either all seven do, or the other four must each have a full-rank auxiliary quadratic in the odd case.
