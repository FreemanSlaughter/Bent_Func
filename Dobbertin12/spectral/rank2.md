# Elimination of the rank-two even half

Notation is as in coupled.md and degree9.md. Assume the quadratic phase q has polar rank ten, and T is a quadratic of polar rank two of weight 512. Its support is an affine 9-flat. Write b=wt(H0 on T=0), c=wt(H1) and p=c/2048. The defect bound gives

    225 + 3(b+c)/4 ≤ d0+d1 = 480−e/2,

where e is the sum of 1−s v on the physical ten-flat supporting the transform of r, and s is the sign of that transform. In particular b+c ≤ 340−2e/3.

For each translation t on the eleven bits, H0(a)+H1(a+t) has degree four with top part C(B). Indeed translation does not change the quartic part, and the divided square of the polar form of T is zero. The three parallel 9-flats making up T=0 have three pairwise unions, each an affine ten-flat. On each union B has rank at least eight, giving four disjoint affine eight-flats on which this quartic restricts to C₄ plus terms of degree at most three. The weight on each eight-flat is at least 46. To sharpen the bound 44 in the quartic lemma of lift/reduction.md note that in the zero-cubic case the Pfaffian of the four-variable quadratic fiber matrix is nonzero somewhere. Its order-four coefficient is 1 (three pairings), so at least one fiber contributes 6 instead of 4. The nonzero-cubic case already gives 46.

Thus the weight on T=0 is at least 3·4·46/2=276. Averaging over t yields

    b(1−2p) + 1536p ≥ 276.

If c=0 then b≥276 and d1≥88 by degree9.md, impossible. Otherwise the degree-four minimum distance gives c≥128. For c≤340 let m=b+c. The inequality reads

    m(1−c/1024) − c/4 + c²/1024 ≥276.

The left side is convex as a function of c on [128,m], so the maximum is at an endpoint. At c=m it is 3m/4≤255. Thus its value at c=128 must be ≥276, giving m≥2336/7. It follows that e≤68/7.

To finish, choose coordinates on the odd half making q a sum of five paired products, removing affine terms by translation and complementation on the physical side. This multiplies Y0 and Y1 by the same character and sign, preserving T, b, c, the absolute defects, and e. Split the last frequency coordinate along the radical of B. Denote the corresponding physical zero slice of v by v₀ and put δ=1−s v₀, so δ takes values 0,1,2, and its sum is e. For the two odd-half slices put G±=(9−rY₁,±)/4, and write L=G₊+G₋. These are nonnegative integers. For the ten-bit Walsh matrix A and quadratic dual sign s,

    L = (4 + diag(r) A diag(s) δ)/8.

This follows by adding the two spectra, using Y₁=hat(v)/4 and A s=32r. The matrix K=diag(r) A diag(s) has column sum 32 and KᵀK=1024 I. With averages on the ten-bit space we obtain

    E L = 1/2 + e/256,       E L² = 1/4 + e/256 + sum δ²/64.

But L² ≥ 2L−1_{L odd} and L is odd at at most c positions because G± mod 2 equals the corresponding H1. Using sum δ²≤2e gives 28e≥768−c. This contradicts c≤340 and e≤68/7. The claimed elimination follows.
