# Necessary conditions for an auxiliary ten-variable construction

Write W for the Walsh transform of a ten-variable sign function. Assume |W| ≤ 36 everywhere, |W| ≤ 4 on an affine 5-flat L. These are the sufficient lifting conditions of iis:2611.00524, Theorem 6. They imply the following very restrictive conditions.

* W never vanishes, |W|=4 on L, and W≡4 mod 8 everywhere.
* r, the unique ±1 sign with W≡4r mod 16, is the sign of a quadratic with nonsingular polar form B. The restriction B|L has rank 0 or 2.
* Write s=hat(r)/32. Then the input sign is within 68 changes of s.

## Quartic lemma

Write C_k(x,y)=sum_{i<j} x_i y_i x_j y_j with x,y k-bit vectors. The following are lower bounds on wt(C_k + degree≤3), valid for arbitrary lower terms.

* k=3 gives >4 (degree-four minimum weight is 4 attained only on affine 2-flats whose quartic top part is a decomposable four-form, whereas C_3 corresponds under duality to a nonsingular two-form).
* k=4 gives ≥44.
* k=5 gives ≥232.

To prove the last two, fix x and examine the cubic part in y, independent of x. With 4 or 5 coordinates, a nonzero alternating cubic can be reduced using duality with a one- or two-form to y1 y2 y3, or in 5 variables y1(y2 y3+y4 y5). Apply the inverse-transpose basis transformation to x, preserving the quartic part because its coefficients are the divided square of the symplectic two-form (four-coordinate Pfaffians). The alternating matrix of quadratic coefficients on each y-fiber has entries A_ij(x)=x_i x_j+affine(x).

For zero cubic, at most k+1 fibers have A=0. Otherwise a shortest affine dependence among them, after translation, has points 0,u1,...,ut,u1+...+ut with the u_i independent and t≥2. Summing A over those points gives the nonzero alternating form sum_{i<j} u_i wedge u_j. For k=4 this gives at least 11·4=44 ones. For k=5 denote by n_j the numbers of fibers of rank j. A rank-2 fiber has weight ≥8 and rank-4 ≥12. Thus it suffices to prove 2n0−n4≤6. When n0≤3 this is automatic. Otherwise put the n0 zero fibers at 0,e1,...,e_t by a simultaneous affine change, where t=n0−1. On their span, A_ij=x_i x_j. When t=5 there are exactly six rank-4 fibers (weights 4 and 5 in x). When t=3 or 4, take a nonzero coset v of that span and use basis e1,...,e_t,v,... . On this coset each Pfaffian with three indices from 1,...,t and one index v has cubic part x_i x_j x_l (since A_iv=x_i+constant). These binomial(t,3) functions are independent, so their union of supports has size at least binomial(t,3). Each such position has rank 4. Thus t=3 gives n4≥3 and t=4 gives n4≥4+1, counting the point of weight four on the span.

For cubic y1 y2 y3 every fiber has weight at least 2^{k-3}. If a quadratic coefficient involving an outside index is nonzero, differentiating in that direction gives a nonconstant affine function and weight ≥2^{k-2}. For k=4 the three cross terms involving y4 are x4 p + linear(p) + affine(x4), with p=(x1,x2,x3). For each x4 their common zero locus is empty or affine and the two direction spaces have trivial intersection, yielding at most 9 exceptional points in total. Hence the weight is at least 9·2+7·4=46. For k=5 write x=(p,z) with lengths 3 and 2. For each z the cross matrix of quadratic terms is p z^T +linear(p)+affine(z). For fixed z its zero set is empty or an affine space with direction K_z. Distinct K_z intersect trivially, so the total number of zeros over z is ≤11 (the extreme dimension lists are 3,0,0,0 and 2,1,1,1). In addition A45 is nonzero on at least 8 fibers, since its quadratic part is x4 x5. These fibers have weight ≥10, by summing over y4,y5 first, giving sign sum twice that of a three-variable polynomial still having cubic term y1 y2 y3. The number of fibers on which all cross terms and A45 vanish is ≤10. Indeed, equality in the 11 bound would force a whole 8-point fiber for some z, so A45 would depend on z alone and exclude at least one of the four z values. Total weight is therefore at least 32·8−10·4+8·2=232.

For cubic y1(y2 y3+y4 y5), split by y1. The two four-variable quadratics have alternating matrices A' and A'+J where J is nonsingular. Combined weight is ≥8 unless A' is 0 or J, in which case it is ≥6. For fixed x1 the exceptional points in the other four x-coordinates have distinct pairwise sums. A parallelogram would force the matrix sum u wedge v of rank two to belong to {0,J}. Hence at most six points per x1 are exceptional, which gives ≥256−2·12=232.

## Reduction to a full-rank quadratic phase

A zero W would imply a balanced ten-variable function of peak ≤36 by adding a linear form, contradicting the established ten-variable bound of Xu and Wang (IACR ePrint 2026/2797). If W≡2 mod4, multiply by a character and an overall sign so W≡2 mod8 (the mod-8 variation is linear). Then W²≤4W+1020, with equality only at −30 and 34. By inversion and Parseval the average of W² is 1024 and average of W is at most 1, forcing equality, impossible on L.

Otherwise Y=W/4 is integral. In its integer multilinear representation all coefficients of orders 1≤j<10 are divisible by 2^{j−1}, by expanding Walsh characters and using even sums on coordinate subcubes. The order-ten coefficient is divisible by 256. Its odd locus E is an affine hyperplane or the full space, because L is contained in E. On E, write Y≡r mod4 where r=(−1)^q and q has degree ≤2. Put H=(Y−r)/4 mod2 on E. In symplectic coordinates for q of rank 2k, H=C_k+degree≤3. Indeed Y modulo 8 has degree ≤3 and r is a product of the factors (1−2x_i y_i) and affine sign factors, with fourth-degree coefficients mod 8 given by 4C_k. These divisibilities persist under affine coordinates by interpreting them as Walsh coordinates.

On E the possibilities for rY are −7,−3,1,5,9. Hence D=1−(Y−r)²/64 is 0,3/4 or 1, and D=1 on all 32 low positions. Outside E, Y²≤64. Put D0=1−Y²/64 outside E. Parseval yields
  32 + (3/4) wt(H) + sum_{outside E} D0 ≤ sum_E D + sum_{outside E} D0 = (2 sum_E rY − |E|)/64 ≤ (512·2^k−|E|)/64.
Indeed the unnormalized Fourier transform of the quadratic sign r extended by zero outside E has absolute sum 1024·2^k (each intrinsic Fourier coefficient repeats 1024/|E| times). Inserting the Walsh sum of the input sign gives the inequality.

If |E|=512, write the two parallel hyperplanes as c=0,1 with E the latter. On c=0, T=(Y/2) mod 2 is quadratic with the same polar form as q on c=1. In fact the order-two coefficients of Y modulo 4 coincide on the two slices because their differences are order-three coefficients involving c. For k≤2 the upper bound is ≤24. For k=3 or 4 we have wt(T)≥224, and D0≥7/16 wherever T=1, since then |Y|≤6. Thus 32+sum D0≥130, contradicting the upper bound of at most 120.

If |E|=1024 and k≤2 the upper bound is ≤16. For k=3 it is 48, contradicted by wt(H)>64. For k=4 it is 112, contradicted by wt(H)≥176. Here each weight bound repeats the quartic lemma over radical cosets.

Thus E is full and k=5. With s=hat(r)/32 and d the Hamming distance of the input sign from s, the preceding bound becomes
  32 + (3/4)wt(H) ≤ 240 − d/2.
The quartic lemma gives d≤68. Since H=0 on L, the divided square of the restriction B|L vanishes, so B|L has rank 0 or 2.

