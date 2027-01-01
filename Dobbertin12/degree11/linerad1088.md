# Radical differences when J misses zero at weight 1088

We exclude the cases with W of type 03 and 30 when J misses zero on a matrix line. Use the [previous comparison](detline1088.md), with masks 1,2,4 in w,v,u order and corresponding residual polars W,P,R. Keep its 3264 ceiling. Denote its pre-parity cost of F by f and lower bound on the cell cost of J by j. Both include their matrix baselines. The terms in f include the gain from active signed frequencies. Thus an additional parity point still costs six. The [checker](check_linerad1088.py) reads the same product table as the old line comparison. It reruns the old comparison through all passing extensions before minimizing over extensions.

At W of type 03 the sole passing extension has the w label of F identically zero on the first class, identically one on the second, and full half-rank one. But this label equals the class bit, of half-rank zero. This excludes the extension.

## Forced coefficients when W=Q

Here the 19 passing extensions have M_w=T on all eight index bits and 3264−f−j<288. The parity function K of [the matrix calculation](mv8.md) is therefore one everywhere. Indeed the parity over an active cell is 1+K on both halves. A nonzero affine word has at least 64 ones on the active set by the spectrum of T. In particular the triple coefficient of X divided by eight equals t modulo two, using t for the F class bit.

Let Yᵤ,Yᵥ be the uw,vw coefficients of X divided by eight modulo two at the remaining bit zero. These are quadratic or lower on the full index space. On active cells the same mixed coefficients in the parity word are

    Yᵤ + Mᵤ,     Yᵥ + Mᵥ,

since M_w=T. Each nonzero value forces two parity errors by the even parity of the whole cell. A quadratic or lower word on eight bits either vanishes on the active set or has at least 24 ones there, by the [quadratic counts](const960.md). In the former case it is zero or 1+T. The latter possibility is also impossible. There are at least 24 inactive indices on t=0 where all labels vanish, checked by inversion in the program. At each such index a wrong constant costs 28, and otherwise a nonzero mixed coefficient forces an error in both slices since the triple coefficient vanishes. Thus Yᵤ=Mᵤ and Yᵥ=Mᵥ.

Consequently the analogous binary corrections for Z have residual polars R,P on uw,vw respectively, after subtracting the appropriate 4 times the matrix entries and dividing by eight. The correction on uv has the same residual polar S as the corresponding correction of X. This uses divisibility for X+Z in order four. The triple coefficient of Z divided by eight equals the class bit plus a constant since the corresponding slopes agree by the same divisibility.

## Two triangle slopes

Now use t for the class bit of J in its own coordinates, writing its label functions as U,V,L on u,v,w respectively. Let the triple correction of Z be H=t+h with h constant. Write r for the sign of T. At each index the internal expansion has the form

    Z−r = constant + 4(Uu+Vv+Lw+uw+tuv)
                    + 8(linear + Auv + Buw + C′vw + Huvw)   mod 16,

with residual polars S,R,P for A,B,C′. The displayed 4 terms use ordinary integer addition. Put y=w+t v in binary. In these coordinates the pair is uy and the radical bit is λ=V+tL. Let D be the completed constant. At λ=D=0 the three zeros in u,y form a triangle with center u=L, y=U, and both values of v are zeros of J there.

Take the parity difference along v of (Z−r)/8 and then the differences on the two incident triangle edges. The resulting words are

    Ψᵤ = A+t(B+H+1)+(H+t)U,
    Ψ_y = C′+H L.

Indeed on t=1 substitute w=y+v−2yv in the integer lift. This adds the carry terms uv+uyv+Lyv after division by eight. The binary terms in the second line of the expansion use w=y+v. Taking the mixed v,u difference at y=U and the mixed v,y difference at u=L yields the formulas. Thus the two polars are S+HR and P+HQ respectively. At least one parity point is required if either edge word is one at a triangle of this kind.

For a two-form D′ write m(D′) for the seven-variable quadratic minimum of its half-rank. A quadratic of polar D′ has at least

    (m(D′)+m(D′+pol λ)−wt λ)/2

ones on λ=0, by adding its weight to that of its sum with λ. Use Ψᵤ if h=0 and Ψ_y otherwise. With both radical weights at their formal minima the resulting total is at least the smaller of 56 and q₀+q₁ where

    q₀ = (m(S)+m(S+P)−m(P))/2,
    q₁ = (m(S+R)+m(S+P+R+Q)−m(P+Q))/2.

The value 56 follows by adding the two bounds for Ψ_y. Let j₀=1792+7(m(P)+m(P+Q)). Each increase of 14 above j₀ in actual cell cost can remove at most one of those parity charges, from a wrong constant at λ=0 or two additional radical ones. Consequently above j charge at least

    6 max(0, min(56,q₀+q₁)−(j−j₀)/14).

The expression including j is increasing, which permits using its lower bound.

## Finite comparison

On the F affine class reuse the four scalar words of [the previous mixed test](detline1088.md) for the v,u plane. Their polars in order are S+P+R,S+R,S+P,S. On the inactive part, M_w=T vanishes, so the plane-zero labels are exactly the full-zero labels. Thus use 12(p+d) with the old active toggles p and inactive count d. On the paired half repeat both transfer bounds, omitting the earlier cap of 144 since K=1 is established. Add the new triangle bound for J. Only the following six tests remain, each with S=0 and p=d=0.

| Active on first half | P | R | f | j | 3264−f−j |
| ---: | --- | --- | ---: | ---: | ---: |
| 64 | 03 | 12 | 768 | 2380 | 116 |
| 64 | 03 | 13 | 670 | 2436 | 158 |
| 64 | 03 | 22 | 616 | 2380 | 268 |
| 64 | 22 | 03 | 616 | 2464 | 184 |
| 72 | 03 | 22 | 628 | 2380 | 256 |
| 72 | 22 | 03 | 628 | 2464 | 172 |

## The last six tests

Write C=Γ(Q). Since P or R is zero, the paired F word E has fourth part C+Q(P+R), and at least two ones are inactive by multiplying by 1+T. Hence above f add at least 12g+4 where g is the seven-variable support bound for this top. The [product table](check_detproducts.cpp) gives g≥8,16,12 for nonzero type 12,13,22 respectively. This immediately excludes type 13.

When R=0, on both classes the J discrepancy has fourth part C. Multiplying by the two zero indicators gives sixth parts CP and C(P+Q). Their sum is the nonzero six-volume, so at least two discrepancy points are forced. At active count 64 the P and P+Q label weights on the first F class are both 48. Thus P involves the radical coordinate z, since otherwise both biased words ignore z, although their sum T is balanced and depends on z. Consequently both sixth parts are nonzero, as the product of C with a nonzero core linear form is nonzero. This forces four discrepancies. The J cost j in the table is exactly j₀, so adding respectively 56 and 28 to 12·12+4 exceeds both allowances.

Suppose P=0. The first radical in J must vanish. Otherwise the two radical costs above baseline are at least 448+392, which together with the paired F bound exceeds the ceiling. Let d₀,d₁ be the discrepancy counts at radical zeros in J. Then d₀≥g. With b the excess above 56 of the second radical weight, the combined J price including parity is at least

    2184 + 7b + 14(d₀+d₁) + 6 max(0, q₁−b/2−d₁).

Indeed for h=0 use only the second Ψᵤ bound. For h=1 the first Ψ_y bound alone is 56−d₀. If d₀≤32 this is at least q₁, and d₀>32 suffices outright. Here q₁ is 12 or 20 for type 12 or 22 respectively.

If b>0 then b≥8 and d₁≥2 by replacing L with the affine V on the second radical zeros and multiplying by the zero indicator. At b=0 we distinguish two cases. If R involves z, the z difference of the first discrepancy has a nonzero cubic term Qℓ. For type 22 the bound improves to g≥14 in this case. To see this directly, the z component of C+QR is zQℓ. A linear form in the core killing this top must be proportional to ℓ, since Q times the exterior product of two independent covectors is nonzero by rank six. A kernel vector involving z would make the four-form divisible by that vector and would force its restriction at z=0 to be a multiple of Q, which C is not. Thus the kernel has dimension at most one. Type 12 cannot involve z by rank additivity.

When R ignores z, either d₀≥16 or the first discrepancy has zero z difference, since that difference is quadratic or lower on six bits. In the latter case the second discrepancy has z difference of polar R or R+Q by the [class difference identity](detline1088.md), since L has global polar Q+tz. The second radical ignores z and has weight 28 on the six core bits, so d₁≥q₁/2 by summing the two quadratic weights there. In all cases d₁≥2 by the same zero-indicator argument.

For type 12 these alternatives give a J price of at least 2416, exceeding 3264−768−100. For type 22 the smallest allowed paired F charge is 148. If b>0 then J costs at least 2520. At b=0, if R involves z the bound is 2516, and if R ignores z the bound is at least 2544. Each exceeds 3264−616−148. This completes the exclusions.

## When J reaches zero, W=Q and the residual polar span has dimension three

The same checker also handles this case. All seven passing extensions have M_w=T and allowance below 288, so K=1 again. Run the affine-plane and paired transfer comparisons on the v,u plane as above. Here we do not apply the triangle slopes for J. The only surviving combinations have S=0 and d=0. They are listed below, with the gain already included in f.

| Active on first half | P+R | Count | p | f | j | Gain | 3264−f−j |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 21 | 3 | 4 | 815 | 2380 | 31 | 69 |
| 72 | 21 | 3 | 6 | 787 | 2380 | 31 | 97 |
| 72 | 22 | 1 | 2 | 700 | 2436 | 0 | 128 |

In the first two rows drop the gain of 31. On the paired active indices, at internal frequency w the sign of F has coefficient one half times the sign of the completed constant A+MᵤMᵥ. By the [paired transfer identity](detline1088.md) its exponent differs from a quadratic word of polar S+P+R by the paired word E. Let e count the active ones of E. Testing against the sign of this quadratic on t=1,T=1 loses at most 18e in the projection. The normalized absolute Fourier sum of the test is at most (2²+2¹)/2=3. Indeed the active indicator gives half the difference of two quadratic signs on the class, and extension by zero from an affine class leaves the normalized absolute sum unchanged. The projected X term therefore costs at most 128·3. Each active E one requires two parity errors since K=1. Take two thirds of the frequency estimate, allowing 12e to absorb the loss. The resulting extra charge including the affine half is at least

    12p + (2/3)(9n₁−128·3),

where n₁ is 72 or 64. This gives 224 and 200 against respective allowances of 100 and 128 after returning the gain.

In the last row the paired word E has weight at least eight by its fourth part. No active frequency charge is used, since the w label is T and the gain is zero. Thus parity points cost seven by the direct inequality 324−X²≥224π. Each active toggle requires two such points and each inactive E one costs fourteen as well. This gives 14(2+8)=140, exceeding 128.
