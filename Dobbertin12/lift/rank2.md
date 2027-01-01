# Reduction in the nonisotropic low-flat case

Use the notation of reduction.md. Thus the auxiliary ten-variable Walsh transform W has |W|≤36 everywhere, |W|=4 on an affine 5-flat L, and W≡4r mod 16 with r the sign of a full-rank quadratic. Suppose its polar form has rank 2 on L. We prove that for some Lagrangian 5-space M, H has degree at most two on every coset of M.

Translate the frequency origin into L. By symplectic basis extension and removal of affine terms in the phase we can use frequency coordinates (p,q,z,t) of dimensions (3,3,2,2) with
  L={q=t=0},   r=(-1)^(p·q+e(z)+e(t)),   e(z)=z1 z2.
Indeed split off a nondegenerate 2-plane in L and complete its 3-dimensional radical in the orthogonal complement to three hyperbolic pairs. The remaining plane is nondegenerate. Removing the affine terms multiplies the entire spectrum by a character and overall sign. In physical coordinates (x,y,m,n) paired in that order with (p,q,z,t), the dual sign is s=(-1)^(x·y+e(m)+e(n)). The input sign is s(1−2δ), with δ the indicator of the changes, of size d. Put
  A=r hat(sδ),   G=(36−rW)/16=(2+A)/8.
Then G is integral between 0 and 4, G mod 2 equals H, and G=2 on L.

The congruence hat(sδ)≡−2r mod 8 gives the matrix identity sum_{δ=1} X Xᵀ=B over F₂ for X=(x,y,m,n), B the polar matrix of r in our coordinates. Indeed the linear coefficients imply each coordinate sum vanishes mod 2. Mixed integer multilinear coefficients are 4 times the corresponding weighted incidence sums on the left, and 4 times the polar coefficients mod 8 on the right. In particular sum x·y=1 mod 2. Also the sum of the exponents x·y+e(m)+e(n) on δ is 3+1+1=1 mod 2. Thus hat(sδ)(0)=d−2(odd)≡−2 mod 8, proving d≡0 mod 4.

From W(p,0,z,0)=4r(p,0,z,0), by inversion on (p,z), one gets for every x,m
  sum_{y,n} (−1)^(x·y+e(n)) δ(x,y,m,n) = 7 [x=0].
Indeed the Walsh transform of (−1)^e on two bits is 2(−1)^e, so on the special x=0 rows the original signed sums of 16 become 2 after the changes. It follows that the row x=0 has at least 28 changes and each other x has an even number. Call nonzero x empty if it has no changes.

Fix the totally isotropic 4-space U={q=t=z2=0} inside L. Set a=(p,z1), b=(q,z2). On varying a with b,t fixed, H is quadratic or lower. The quartic part is the divided square of the symplectic form (the sum of pairwise products among the five terms of p·q+e(z)+e(t)), and all pure a terms vanish at b=t=0. The six quadratic coefficients are therefore
  F(b,t)=(b_i b_j)_{i>j}+C(b)+D(t)
with C,D linear maps to F₂⁶. Since H=0 on L, C(e4)=0. If D has a nonzero kernel vector v, adjoining the t-direction v to U gives the desired Lagrangian. Its cubic coefficients vanish by the formula, and no quartic term has three directions in U. Thus suppose D has rank 2.

For a four-bit quadratic with coefficient matrix F the minimum possible weight is 0,4,6 according as its alternating rank is 0,2,4. Let h_* be the sum of these minima over all 64 fibers. Consequently h_*≤wt(H)≤(208−d/2)·4/3≤258 2/3 by the distance estimate in reduction.md and d≥28. The small enumeration in check_axes.cpp gives h_*≥252. Therefore d≤38 and d≡0 mod4 gives d≤36. At least three nonzero rows are empty.

We give the second filter in this enumeration. Denote K(z,m)=(−1)^(e(z)+z·m+e(m)), an invertible sign matrix. The three-bit Fourier coefficients of G, in the p-variable at fixed (q,z,t), are
  Ghat_p(u)=2[u=0]+sum_{δ=1, x=q+u} (−1)^(u·y) K(z,m)K(t,n).
In particular Ghat_p(q), when q≠0, cannot vanish for all z at any fixed t. Indeed at each m the signed sum from x=0 has an odd number of summands, and K is invertible.

Suppose q is empty. The G-mass on every such p-fiber is 2, so |Ghat_p(q)|≤2. For fixed t the four signed sums just described are all odd. Orthogonality of K gives sum_z |Ghat_p(q)|²≥16, hence |Ghat_p(q)|=2 everywhere. A single entry equal to 2 would make every harmonic nonzero, impossible by choosing u=q+x with a different empty x. Thus each p-fiber is the indicator of a pair whose nonzero difference is orthogonal to q. The quadratic coefficient vector of H in p has components (F_23,F_13,F_12) after the usual identification of alternating three-by-three matrices with their kernel vectors. This is precisely the difference of that pair, as follows by summing its indicator on each coordinate plane. Thus for every t this vector must be nonzero and orthogonal to q. It is independent of z.

The enumeration gives at most three eligible q, and any three have sum zero. Hence the empty rows are exactly the three nonzero points of a plane, and the other four nonzero rows are its affine complement. The inequality d≤36 is now tight, and each of those four rows has exactly two changes at the same m, by the signed row-sum equation.

Fix such a row q. If its two n values differ, choose t making the signs K(t,n) opposite. Then for every z the p-mass of G again equals 2. Every Fourier coefficient with u in the affine complement except u=q vanishes, since x=q+u is then empty. It follows that Ghat_p(q)=0. In fact a single double entry would have every harmonic nonzero, while for a pair the nonvanishing harmonics form a two-dimensional subspace. Such a subspace containing q must contain another point of the affine complement. This contradicts nonvanishing for some z at this t. Thus both n values coincide. The signed row-sum equation now forces q·(y_1+y_2)=1 in each of the four rows. Summing gives sum x·y=0 mod 2, contradicting the matrix identity.

## Exhaustion details

The six coefficient bits have order 12,13,23,14,24,34. Choose the image of D by listing its three nonzero vectors as a<b<a xor b; only the image matters since every t is tested. The three free columns of C can each be taken modulo that image, by shifting the t variable independently in each b-fiber. This also preserves the eligibility condition, which tests all t separately for each q. There are 651·16³=2,666,496 cases. The only cases with h_*≤258 have h_*=252. Of these, 1008 have zero eligible q and 168 have exactly three with sum zero.
