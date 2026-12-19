# Complementary ten-flats at cubic residue rank six

Consider the all-odd branch with cubic residue sign $s$ and $Hs\equiv16\pmod{32}$. Here $H$ is the unnormalized Walsh transform, and
$$
 HF=16P,\qquad P=3s-4h,\qquad h=st,\qquad t=[|P|=1],
 \qquad r=Hs/16,\qquad A=(-1)^{(r-1)/2}.
$$
Parseval gives 256 marked sites, meaning those where $t=1$. We use the equality conclusions and four-bit block argument from [A cubic residue and a gap at 64 small coefficients](https://github.com/FreemanSlaughter/Bent_Func/blob/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next/allodd/cubic.md).

**Theorem.** Suppose $A$ has polar rank six. Put $D=\operatorname{supp} HA$. For every ten-flat containing $D$, the number $m$ of marked positions on its complementary ten-flat belongs to
$$
 \{96,112,120,128,136,144,160\}.
$$
This holds simultaneously for all 31 choices.

Translate frequencies to make $D$ linear. This multiplies $F,r,A$ by a common character. Take dual coordinates $(x,y)$ and $(u,v)$ of sizes six and five, with $D$ given by $y=0$. Thus $A$ depends only on $u$ and $\alpha=H_6A/8$ is a nonsingular quadratic sign. On $D$ we have $s_0=-\alpha$, where $s_y(x)=s(x,y)$. The equality case gives 48 marks in $D$ and $Ar\in\{-3,1,5\}$ and $F=\operatorname{sgn}(r)$.

## Exact pair counts

Fix any of the ten-flats, and choose the last coordinate of $y$ so it is the slice at zero. Pair the corresponding inputs with last bit zero and one, writing $v=(w,j)$ with $w$ on four bits and $j$ the last bit. Set
$$
 b=(r_0-r_1)/4,\qquad \sigma=(F_0-F_1)/2.
$$
By inversion the ten-bit transform of the sign on the complementary frequency slice is $32b$, and $H_{10}\sigma=8P$ restricted to that slice. Hence $b$ is integral and $Q=b\bmod2$ has degree at most two by the cubic sum divisibility bound of the cited argument. Parseval and the inner product give
$$
 \sum\sigma^2=576-m/2,\qquad \sum b^2=1024,\qquad
 \sum b\sigma=768-m .
$$

Let $p,q,c$ count pairs whose unordered $Ar$ values are respectively $\{-3,1\}$, $\{-3,5\}$, $\{1,5\}$. The three sums are $p+q,p+4q+c,p+2q$. Solving gives
$$
 p=384,\qquad q=192-m/2,\qquad c=2m-128,
 \qquad \operatorname{wt}(Q)=p+c=256+2m .
$$
In particular $64\le m\le256$. Quadratic weights on ten bits are 512 or $512\pm 2^{9-i}$ with $0\le i\le5$. Also $m\le208$ because 48 marked sites lie in $D$. This leaves the stated list together with 64 and 192.

## Excluding 192

In the ten-flat containing $D$ there would be just 16 marks outside $D$. In each coset of $D$ other than $D$ itself the marks have even cardinality and binary sum zero by the correlation argument of the cited note. Thus a nonempty such coset has at least four marks. Project the ten-flat onto its four-dimensional quotient by $D$. At most four nonzero quotient points carry marks. They must span the quotient, since otherwise a nine-flat avoiding them and $D$ has no marks, violating the [eight-mark bound on every all-odd nine-flat](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/nine.md). Thus they form a basis and each has four marks. The nine-flat where the first basis coordinate is one now has just four marks, again impossible.

## The equality obstruction

Suppose $m=64$. Then $Q$ has weight 384 and rank four. The four-bit block argument in the cited note implies that $A$ restricts to an affine sign on some coset of the six-dimensional polar radical $R$ of $Q$ on the paired inputs. We specify the dependency since the final contradiction in that note used rank ten. Through the four-bit projections only the identities for $b,\sigma$, equality at 64, the cubic degree of $s$ and $r_j\equiv A\pmod4$ are used. The common block rank four is excluded directly. At common block ranks two and zero the argument produces a fixed four-bit coordinate for which $A$ is affine on the other six bits. These six bits parametrize $R$. Thus the affine restriction still follows at rank six.

The projection of $R$ onto $u$ is totally isotropic for the nonsingular six-dimensional polar form of $A$. Its dimension is at most three. Consequently at least three independent directions in $w$ alone belong to $R$. The restriction of $Q$ to any row at fixed $u$ is affine in $w$, and the linear part of this restriction varies in an affine space of dimension at most one. Indeed its differences annihilate the common three-space just found. The number $B$ of rows with nonconstant restriction therefore belongs to $\{0,32,64\}$, by affineness of the map from $u$ to that linear part.

For every fixed $u$, summing $r$ over the 32 values of $v$ gives $2H_6 s_0(u)=-16A(u)$. Thus
$$
 \sum_v (Ar-1)/4=-12.
$$
At $m=64$ we have $c=0$, so $p=384$ counts exactly the sites where $Q=1$. If $Q$ were identically one on a row, all sixteen pairs would have $Ar$ values $-3,1$, giving sum $-16$ on this row. Therefore there are no such rows. The weight of $Q$ is now $8B=384$, forcing $B=48$, a contradiction.

## The quadratic sections

Each $s_y$ is quadratic since $s_0$ is quadratic and the phase of $s$ is cubic. The indicator of nonsingularity of these 32 sections is a quadratic bit. Indeed for fixed $u$ set
$$
 z(v)=(Ar-1)/4,\qquad L_y=A(u)H_6s_y(u)/8 .
$$
The quadratic Walsh formula gives integral $L_y$ with parity equal to the stated indicator. Since $H_5z=4L-8[\cdot=0]$, character expansion gives degree at most two for this parity. The indicator cannot be constant. Otherwise all sections would be nonsingular and the autocorrelation of $s$ in every nonzero direction of $D$ would vanish. By the correlation identity in the cited note the 16 unmarked points in $D$ would have all nonconstant character sums zero. This contradicts Walsh inversion.

There are no rank-zero sections either. If $n$ counts the values $z=1$ in a row, then $12+n$ count the values $z=-1$, so $n\le10$. Parseval gives
$$
 \sum_y L_y^2=16+4n\le56,
$$
using $L_0=-1$. A rank-zero section would have $|L_y|=8$ at its character, which is impossible. Thus the sections have ranks two, four and six only.

## When a whole hyperplane is nonsingular

If the sections indexed by the chosen four-space in $y$ are all nonsingular, the complementary count narrows further to $96,112,128$. Indeed for $Z(w)=z(w,0)+z(w,1)$ its four-bit transform consists of $-12$ at zero and values $\pm4$ elsewhere. Thus $Z\bmod2$ is affine. To see this, $H_4 Z/4$ has constant parity, so its quadratic coefficients vanish modulo two. By character expansion these say the second binary moments of $Z$ vanish. The first moments and total parity also vanish by $4\mid H_4Z$. Orthogonality to all quadratic bits on four variables is equivalent to affineness.

Now $Q=Z\bmod2$. No row can be identically one since $\sum_w Z(w)^2=24$ by Parseval, whereas 16 odd entries in $[-2,2]$ have squared sum 16. The number of constant rows is the size of the zero fibre of an affine map from six to four bits, so it is zero or a power of two at least four. Combining $\operatorname{wt}(Q)=256+2m$ with the theorem gives the three listed possibilities.

These necessary conditions leave the rank-six case open.
