# Rank eight, the single cubic on three radical coordinates

Use [the degree-eleven notation](allranks.md). There are eight paired bits x and three radical bits v. Assume that the common degree-three part in v is nonzero. Write C for the quartic divided square of the nonsingular alternating form q on x. By shifting v by affine forms of x separately in F and J, their polynomials become

    F=δ(v)+M(x)·v+A(x),     J=δ(v)+L(x)·v+B(x),

where δ denotes the indicator of zero. Indeed the three shifts remove the three quadratic terms in v relative to δ. They differ between the polynomials by constants only, so corresponding components of M,L differ by affine functions and A,B have leading part C. Make the F change on X,Z in the spectral estimates, reserving the J change for weight counts only.

Define ν=[M≠0], μ=[L≠0], j=wt(J)/8, h=wt((1+T)F)/8 and ρ=E[(−1)^T Z]. Then

    4(j−32)=J* = l+d+2b,   l=wt(μ), d=wt(B+μ), b=wt_{μ=0}(B).

This follows by counting δ+L·v+B in each cell. At L=0 the weights for B=0,1 are 1,7 respectively, and at L≠0 they are 5,3. For every scalar combination R of L,

    J* ≥ wt(R)+46.                                               (1)

Indeed wt(B+R)≤d+l−wt(R) and the [eight-bit quartic lemma](../spectral/rank2.md) gives at least 46. If L vanishes identically then J*≥138.

In a cell x let D be the mean over v of 324−X² on the active positions T=1, counting zero on T=0. Then the [Parseval estimate](allranks.md) with the origin included gives

    7(j+h)/16 + E D + 2(8−ρ) ≤ 68 wt(T)/2048 + 15 − 1/8.         (2)

On an active point set g=(−1)^F and P=(X−2g)/8 mod 2. Thus gX takes values 18,10,2,−6,−14. This applies also with affine coordinates on the indices, carrying the retained charge of 1/8 to the transformed origin.

## Nonbalanced T

Take T on x alone and t=wt(T on x), either 120 or 136. Denote by n and u the numbers of nonzero M on T=0 and 1 respectively. Write e=wt_{T=0}(A+ν)+2wt_{T=0,M=0}(A). We have

    4h=(256−t)/2+n+e.

Write U=mean_v X. The normalized Fourier coefficients of X on the 256 x frequencies are zero or ±1/2. Each nonzero one precludes a Z coefficient there, lowering 2ρ by at least 1/16 from its maximum, since the T sign is bent on x. Thus

    2(8−ρ) ≥ E U²/4.

On active cells the parity of P over v is A(x)+K(x) for some affine function K. In fact the v₁v₂v₃ coefficient of X is 4 modulo eight and dividing its variation by eight gives an affine bit by integer coefficient divisibility. The same coefficient of twice the sign of δ+M·v+A is 4(−1)^A modulo sixteen, by δ times the linear sign being δ. Consequently the parity is nonzero on at least ten active indices. The product T(A+K) has degree-six part qC, the sum of the four products of three full pairs, which gives this lower bound by the [eight-bit Gram argument](../spectral/zero.md).

The [cell check](check_cubic8.py) gives the minimum of D+U²/4 on each active cell.

| Label | Even parity | Odd parity |
|---|---:|---:|
| M=0 | 38.5625 | 62.0625 |
| M≠0 | 5.0625 | 31.0625 |

For the check choose v coordinates so the nonzero label is the first coordinate, and assign each gX its five possible values independently. A common sign is immaterial for U². The parity of P equals the number of values in {10,−6} modulo two. Thus

    J*+n+e−67u/56 + 235/28 ≤ 4((68t/256+15−1/8)16/7−32) − (256−t)/2 − 38.5625t/28.    (3)

We have dropped the inactive contributions of U².

## Excluding weight 960

Here t=120 and the right side of (3) is less than 66.17. For a scalar component R of M with half-rank i write n_R,u_R for its analogous counts. Let k be the half-rank of T+R. By the quadratic Walsh formula,

    n_R+u_R=128−s(128/2^i),       u_R−n_R=−8+v(128/2^k),

where s,v are zero or ±1, and i+k≥4. If i+k=4 and both signs are nonzero then their product is positive because the two polar images split the dual and T has positive bias. Indeed each function then uses only the coordinates of its polar image, up to a constant. The [scalar check](check_cubic8.py) gives n_R≥28 for every nonzero R other than T. At n_R=28 we have u_R=36 or 84. Always n_R is a multiple of four.

Write m for the dimension of the span of the components of M, as functions. For m positive, sum n_R and u_R over all 2^m−1 nonzero combinations of independent components and divide by 2^(m−1) to obtain n,u.

First suppose all M polars have rank at most four. If every polar vanishes, J*≥138 by (1) or the zero case, and u−n≤0. If the maximum rank is two then J*≥110 and u−n≤8·7/4=14. At maximum rank four we have J*≥142 and u−n≤24·7/4=42. In each case (3) fails since 11u/56≤11·120/56.

Otherwise J*≥158 by (1). If T is absent as a component of M and m=1 then u−n≤56, already impossible. For m=3 we have n≥49, also impossible. For m=2 we have n≥42, and n≥44 suffices. At n=42 the three counts n_R must all be 28. Then u cannot be 120, since 240 is not the sum of three numbers from {36,84}. In fact u≤102, giving a contradiction again.

If T occurs, J*≥166. At m=3, n≥6·28/4=42 and (3) fails. At m=2 we have n≥28 and e≥10 since on T=0 the indicator ν equals another scalar component R, and (1+T)(A+R) has top qC. This gives at least 166+28+10−67·120/56+235/28>66.17 on the left of (3).

Finally, at m=1 we have n=0 and e≥30 by the same Gram argument. The L component matching T has weight at least 120. If L has a nonzero affine component, then l≥(120+128+120)/2=184 by summing three weights and halving. Otherwise L has a single independent component, T plus an affine form. In this case b≥10 since (1+T+affine)B has top qC, giving J*≥186 by (1) with the additional 2b. Thus the left side is at least 184+30−67·120/56+235/28>66.17. This proves the weight-960 exclusion.
