# Excluding weight 768 in degree eleven

Use the notation of linear11.md and ranktwo11.md. In particular \(X=(C-D)/2\), \(Z=(C+D)/2\), \(U=(C-1)/4\bmod 2\), \(V=(D-1)/4\bmod 2\), and \(T=U+V\) is quadratic with \(T(0)=0\). Put \(r=(-1)^T\). We prove that \(T\) cannot have polar rank four and weight 768. All averages and Fourier coefficients below are normalized.

Assume otherwise. In suitable linear coordinates \(a=(x,w)\), with four index bits and seven radical bits, \(T=x_1x_2+x_3x_4\). Write \(2i,2j\) for the polar ranks of \(U,V\), respectively, interchanging their names for the rank comparison if needed so \(i\le j\). Write \(s_U=(-1)^U,s_V=(-1)^V\). Then
\[
  i+j\ge2,\qquad j-i\le2,\qquad i,j\le5.
\]

## A global rank test

The pointwise inequalities of linear11.md, combined as in equation (2) of ranktwo11.md, imply
\[
  224\Pr[T=0,U=1]\le 4\mathbb E[rZ]-2+
  \min\left(136\Pr[T=1],\,
  24\Pr[T=1]+\tfrac{28}{9}\mathbb E[T s_U(C-D)]\right).
\]
Each Fourier coefficient of \(Z\) has magnitude at most \(1/2\), so \(\mathbb E[rZ]\le 2\) by the Fourier absolute sum 4 of \(r\). Also \(Ts_U=(s_U-s_V)/2\), and the Fourier coefficients of \(C-D\) have magnitude at most one. The absolute sums of the two quadratic signs are \(2^i,2^j\). Since \(\Pr[T=1]=3/8\) and
\[
  224\Pr[T=0,U=1]=56(1+\mathbb E r-\mathbb E s_U-\mathbb E s_V),
\]
the quadratic bias bounds give
\[
  70-56(2^{-i}+2^{-j})\le
  \min\left(57,\,15+\tfrac{14}{9}(2^i+2^j)\right).
\]
For \(i\ge3,\ j\ge4\) the left side is at least \(59.5\). The second bound excludes the remaining pairs
\((1,2),(1,3),(2,2),(2,3),(2,4),(3,3)\)
by substitution. Only \((0,2),(1,1)\) survive.

Thus the rank of the sum of the two polar maps equals the sum of their ranks. The image of each lies in the image of the polar map of \(T\), so neither \(U\) nor \(V\) has any quadratic term involving \(w\). Their linear terms in \(w\) coincide. If these were nonzero then both biases would vanish, giving \(70\le57\). Consequently \(U,V\) depend only on \(x\).

## Translating the odd half

Put
\[
 F=(X-2T)/4\bmod 2,\qquad J=(Z-r)/4\bmod 2.
\]
We have \(F+J=U\). For every eleven-bit \(t\), translate \(Z(a)\) to \(Z(a+t)\), leaving \(X\) fixed, and multiply both halves by
\[
 \gamma_t(a)=r(a)r(a+t)=(-1)^{\ell_t(a)}.
\]
The translation is a linear shear of the full frequency space, and the common signed character corresponds to a physical translation and possible complementation. These operations preserve balance, the peak bound and \(T\). They restore \(Z\equiv r\pmod4\), so the preceding rank test applies. The new \(U\) equals
\[
 F(a)+T(a)\ell_t(a)+J(a+t)
\]
over the binary field. Since \(\ell_t\) depends only on \(x\), every difference \(J(a+t)+J(a)\) depends only on \(x\). Hence for every radical direction \(v\), the difference \(J(a+v)+J(a)\) is invariant under all translations and is constant. We conclude
\[
 J(x,w)=L(w)+j_0(x),\qquad F(x,w)=L(w)+f_0(x)
\]
for a single linear form \(L\).

## The final budget

Let \(\phi=T(-1)^F\). It is a character in \(w\) times an index function supported on six of the sixteen \(x\)-values. Its normalized Fourier absolute sum is at most \(\sqrt6\), by Cauchy and Parseval on four bits. As in ranktwo11.md the defects \(d_X=256-(X-2\phi)^2\) and \(d_Z=256-(Z-r)^2\) are nonnegative, and \(d_Z\ge112J\). Hence
\[
 112\mathbb E J\le \mathbb E(d_X+d_Z)
 =4\mathbb E(\phi X)+2\mathbb E(rZ)-4\mathbb E T-1
 \le 2\sqrt6+\tfrac32 <7.
\]
But \(J\) has degree exactly four. The terms of degree at least four in the integer multilinear expansion of \(Z=W(a,1)/4\) are divisible by eight, by expanding the characters and using the even number of summands in degree four. The term of degree four in \(r=(1-2x_1x_2)(1-2x_3x_4)\) has coefficient four. Thus the quartic part of \(J\) is \(x_1x_2x_3x_4\), giving \(\mathbb E J\ge1/16\) by minimum distance. This contradiction excludes weight 768.
