# A restriction on the leading form in the all-odd branch

Suppose a Boolean function $f$ on eleven bits has $|W_f|\le48$ and all $W_f/16$ are odd. This is branch B1. Write $F=(-1)^f$ and
$$
 W_f=16s(3-4t),\qquad t=[|W_f|=16],\qquad s=(-1)^q .
$$
Parseval gives $\operatorname{wt}(t)=256$, so $\mathbb E(s W_f)=40$. We use unnormalized Walsh transforms throughout.

**Claim.** If $f$ has degree at most six, $q$ must be a cubic with no nonzero affine derivative. Equivalently, its leading alternating trilinear form has zero radical.

**Degree reduction.** The bit $q=(W_f+16)/32\bmod2$ has degree at most four. Indeed the coefficient of a nonempty frequency monomial indexed by $J$ in $W_f$ is
$$
 (-2)^{|J|}\sum_{x:x_J=\mathbf 1}F(x).
$$
Every coefficient of degree at least five is divisible by 64. At degree four the coefficient after division by 32 is odd precisely when $f$ has odd weight on the indicated seven-flat. This cannot happen at degree at most six.

**Splitting off a derivative.** For this argument assume only that $\deg q\le3$. If $q$ has a constant derivative in a nonzero direction then $\widehat s$ is supported on at most half the space. Cauchy–Schwarz gives $\mathbb E |\widehat s|\le32$, contrary to $\mathbb E F\widehat s=40$. If the derivative is affine nonconstant, choose coordinates $(a,z,u)$ with $a$ on nine bits and $z,u$ single bits so the direction is $u$ and the derivative is $z$. An affine frequency change just permutes the input and modulates its sign. Then
$$
 s(a,z,u)=(-1)^{zu}s_z(a),\qquad
 \widehat s(x,w,v)=2(-1)^{wv}\widehat{s_v}(x)
$$
with $s_0,s_1$ cubic signs. For fixed $v$ put
$$
 A_v(x)=\tfrac12\sum_{w=0,1}(-1)^{wv}F(x,w,v).
$$
Its entries are $0,\pm1$. Averaging and applying Walsh symmetry gives
$$
 40=\mathbb E_x A_0\widehat{s_0}+\mathbb E_x A_1\widehat{s_1}.
$$

[Yi Li, Theorem 3.3](https://arxiv.org/abs/2611.00890) bounds each mean absolute cubic Walsh coefficient on nine bits by 20. Both signs attain equality and $A_v$ agrees with the sign of $\widehat{s_v}$ everywhere that transform is nonzero. Additionally
$$
 \widehat{A_v}(a)=\tfrac14(W_f(a,v,0)+(-1)^v W_f(a,v,1))
     =8s_v(a)(3-2n_a),\qquad n_a=t(a,v,0)+t(a,v,1).
$$
For either fixed $v$, $\mathbb E s_v\widehat{A_v}=20$ gives $\sum_a n_a=128$. In particular $|\widehat{A_v}|\le24$. If $\widehat{s_v}$ has no zero, $A_v$ is a Boolean sign. Its peak bound contradicts the nine-variable covering radius 242 established by [Li](https://arxiv.org/abs/2611.00890) and [Wang, Lou and Wang](https://doi.org/10.66977/xsci.2610.001i).

**Excluding zeros.** The remaining equality case of Li’s Theorem 3.3 has $|\widehat{s_v}|$ equal to 16 on an affine hyperplane, and otherwise equal to 32 at 192 points and zero at 64 points. The hyperplane description follows from Li’s Lemma 3.2, since $\widehat{s_v}/16\bmod2$ is affine. Write the hyperplane as $H=\{x:(-1)^{e\cdot x}=-\epsilon\}$ with $\epsilon=\pm1$ and $e\ne0$. Its total squared spectral mass is $65536$ compared with $196608$ on the complement. Thus
$$
 \sum_a s_v(a)s_v(a+e)=\tfrac1{512}\sum_x(-1)^{e\cdot x}\widehat{s_v}(x)^2=256\epsilon.
$$
Among the 256 pairs $\{a,a+e\}$, exactly 64 have $s_v(a)\ne\epsilon s_v(a+e)$.

On $H$, $|A_v|=1$. Parseval for that restriction gives
$$
 1024=\sum_{\text{pairs}}\left(\frac{\widehat A_v(a)-\epsilon\widehat A_v(a+e)}{16}\right)^2.
$$
Indeed the numerator divided by two is the transform on $H$, up to a phase. The 64 exceptional pairs contribute at most $64\cdot9$ by the peak bound. Every other pair contributes $(n_a-n_{a+e})^2\le 2(n_a+n_{a+e})$. Thus the sum is at most $576+2\cdot128=832$, a contradiction.

This proves the affine-derivative exclusion whenever $q$ has degree at most three. For a cubic, having an affine derivative is precisely the vanishing of contraction of its leading alternating trilinear form with the derivative direction.
