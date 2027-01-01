# Switched u=448 at 544, constant nonzero restricted polar

Use the [switched notation](switch544.md) with v≠0, α=0, s=v·y, b the other five bits and M=s+m where m=L+β. Suppose H has no pure y cubic. **The b polar T of D on s=m cannot be constant and nonzero**, for either n=496 or 528.

By [the transform bound](pure512.md) and [the paired costs](pure448.md),

    6d + 7(k+B) − 6i + 6W ≤ 780 or 932,

respectively. Each label has kₑ≥1−m and Bₑ≥m, since the restrictions of F₀ and K on either s level are A plus quadratics, and on Q=0 the only point of A is the origin. Thus k+7B≥52, using wt m equal to six or ten. Since i≤k and d≥16·8=128, this already excludes n=496.

At n=528 we have d≤146, so T has rank two. Also W≤18. On L=0, W counts at least the H ones outside A. A varying y polar of H would be nonzero on at least four of those ten labels since it is affine in e. Each such label would cost at least 16−8, impossible. A constant nonzero polar would cost still more. Thus H is affine on y and vanishes outside L, since even one nonzero affine section there costs at least 32−8. Its slope has the form hL by the [four-bit quadratic test](switch544.md).

We have D=δ+H plus a quadratic. On s=m its b slope is affine in (e,m), since L=m+β. The constant term is δ plus a polynomial of degree at most three in e. In particular the contribution Lm from H reduces to L+Lβ. Choose two linear b forms whose product represents T. A slope outside their span somewhere would occur on at least six labels by the weights of affine bits and L plus affine bits. Each costs 16 instead of eight, contradicting d≤146. Thus the two defining forms can be shifted by affine bits in (e,m) to absorb the slope. Their product changes the constant term by a polynomial of degree at most three since m²=m. Hence the remaining constants sum to one. At least one label complements its weight-eight word, costing 24 there. Thus d≥144 and **k+7B≤68**.

Let g be the common homogeneous quadratic of F₀+A on b after using Q=0. On each s=m section the count k uses A+g plus an affine word. On s=1+m the count B uses A+g+T plus an affine word, since the b polar of D is unchanged when toggling s. For each of the [three v representatives](pure512.md) the [checker](check_constant448.py) minimizes these weights independently on the sections, taking all 1024 choices of g and all 155 rank-two T. The minima of k+7B are 76, 76 and 108 for v meeting A in 6, 2 and 4 points respectively. Translation in e normalizes m to L or its complement as fixed by n. Every minimum exceeds 68.

Run `python3 check_constant448.py` with NumPy.
