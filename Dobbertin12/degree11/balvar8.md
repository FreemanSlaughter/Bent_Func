# Balanced rank eight with varying matrices

Continue [the paired-F analysis](pairvar8.md), with T=q+z and internal bits u,v,z. We give a [finite comparison](check_balvar8.cpp) for the remaining cases. This excludes a paired J on u,v when F is affine on these bits, and several matrix lines. There are still open cases.

## Parameter choices

The general form of F, and analogously J, is

    αuv + z(bu+cv) + Lᵤu + Lᵥv + L_z z + A.

The matrix vector is (c,b,α) if the coordinates of the label are in order u,v,z. In the program number the **label masks in order v,u,z**, so the matrix mask is b+2c+4α. This convention makes λ=bLᵥ+cLᵤ+αL_z+αbc the radical discrepancy. The matrix vectors have a common linear part of rank d>0. Their classes are parallel subspaces of size n=256/2^d. The polar Q of q on the common residual direction has rank 2r. Use the [residual half-rank pairs](mv8.md) Iₐ,Kₐ of the label combinations with mask a before and after adding Q. These pairs are the same for both functions and all classes. At zero take 0,r. The check enforces all rank triangles for triples of distinct nonzero masks summing to zero, using I,I,I or I,K,K in any order. Let h denote the polar span dimension.

Write 0,1,2 for α constant zero, constant one, varying respectively. Only type pairs (J,F)=(0,0),(1,0),(2,2) remain. In the first two the direction can be made the low d bits of the mask. In the second we can center J's matrix image by shifting u,v by multiples of z, without changing F's matrix. In the last the direction can be made the α bit together with the low d−1 bits by the same shifts. Each image is determined by its offset modulo the direction. For d=1 with α varying, the two offsets modulo α are either zero or nonzero vectors in two dimensions. Normalize by a common change on u,v, distinguishing whether two nonzero offsets agree. The check therefore needs only the displayed cases. The shifts change label polars by common linear combinations, already allowed in the list of pairs. The offsets refer to image cosets only. For example, with α varying the two images can be translated by different elements of the common direction without affecting the comparison.

## J prices

Use j=wt(J)/8. Put m(i)=n/2−n/2^(i+1) and w=0,n/16,n/8 at r=1,2,3 respectively. For the zero matrix use the same price as [before](pairvar8.md), taking at least 30 if d=1,h=1,I₁=3,K₁=0. Indeed either a nonzero affine label increases the union with the Q component to at least 88, or the one Q component has a complement where A is nonzero at least twice by the degree-six term of their product.

On a nonzero matrix a use n/4+m(Iₐ)/4. For Iₐ=0 give at least n/4+w/2 if h<2. At r=3 and Iₐ=0 give at least n/4+n/32 if some label has polar Q or half-rank one. In these cases the paired constant discrepancy D retains a nonzero quartic. If the product of the paired polars is nonzero we can choose a basis containing the specified polar, so the [Q-product or linear-factor test](mv8line.md) applies. A nonzero affine λ would cost at least n/8.

For d=1,h≤2 and Iₐ odd with Iₐ+Kₐ=3, add one on this nonzero matrix. Indeed the product (1+λ)D has nonzero top of degree six. The term involving three label polars vanishes by dependence. The product of the divided square with the polar of λ is the sum of Iₐ copies of the volume element on the six paired coordinates by rank additivity. Thus at least two constant errors are forced. For J with α=1 and d=1, when the u,v polars are dependent, each half costs at least 32+8 by its fixed-z quartic discrepancies. The check uses the larger of this and the preceding price for each half. With α=1 we also always have j≥72 as in [the paired proof](pairvar8.md).

If the J matrix image contains zero and h=0 we use the following additional bounds.

* For d=1 use 63. The zero-half label and the other half's radical label must vanish for a smaller price, as otherwise one has at least 64 affine departures. Completing the pair by shifting its coordinates by affine forms then gives a global constant with top C. If the two half weights are x,y on the zero and paired halves, we obtain j=32+x+y/2 with x≥16 and x+y≥46.
* For d=2 use 64. At r=3 the ordinary prices suffice. Otherwise a nonzero radical label on any nonzero class gives at least eight in place of two. A nonzero zero-class label gives at least sixteen in place of four. In their absence the [two-bit shear](mv8.md) gives at least 48+46/2.
* For d=3 use 64. A nonzero label on the zero class gives eight above the baseline 56. A nonzero λ overall costs at least eight by degree three. In their absence the [alternating-slope argument](mv8.md) gives at least 56+46/2.

## F prices on the affine classes

Use f as in [the paired analysis](pairvar8.md), including the active defect and the correlation loss. We have j+f≤3128/28. On classes with α=0 put

    a=(b,c),   M=(Lᵤ,Lᵥ)+qa,   E=A+qL_z.

Here a is the inactive-to-active change of the label, in u,v order. The active label is M+a and the active constant is E+L_z. On this class let S count M=0, let e count M=0 with E=1 and let T₀ count M+a=0. The inactive cost is (n−S)/4+e/2. Summing the three scalar weights of M gives the upper bounds s on S:

    a=0:   s=n−Σm(Iᵢ)/2                  over i=1,2,3,
    a≠0:   s=n−[m(Iₐ)+m(K_b')+m(K_c')]/2,

where b',c' are the other two nonzero masks on u,v and Iₐ uses mask b+2c, the one perpendicular to a. For a=0, T₀=S. Otherwise

    T₀ ≥ S−n/2^(K_b'+1)−n/2^(K_c'+1)

by changing the two projected signs. Use H(t)=max(0,16t−128√t) for t≥0.

At any one w=(u,v) frequency, the active charge comes from 18−gX as in [the balanced frequency bound](manybal8.md), with denominator 56. We can charge an additional 3/14 for each P point. For w frequency zero a test on t active indices with the true signs of g when the label is zero gives H(t)/56. For z-frequency one we may subtract the contribution 2t for the correlation adjustment, already reflected in H. This adjustment holds simultaneously on disjoint index sets. More precisely a weighted signed test of squared norm t has z-frequency-one contribution bounded after the loss by 2t. This follows by maximizing 8√(lt)−8l over the l frequencies occupied by X. Disjoint tests have additive squared norms and weights in [0,1] only decrease this norm compared with linear scaling. For z-frequency zero, or either z frequency when w frequency is nonzero, use at most 128 times the normalized absolute Fourier sum in x of the test function. At z frequency one the test acquires the extra sign of q, up to sign.

For a=0 use the following price, writing B₀=Σ2^(Iᵢ)/4 over i=4,...,7:

    (n−s)/4 + max(0,H(s)/56,(16s−128B₀)/72,
                                (18s−128·2^(I₄)−2n)/72).

Indeed besides the true signs, test frequency zero with the sign of L_z either restricted to M=0 or on the full class. The former Fourier sum at z frequency zero is at most B₀ by expanding the two zero-label indicators. The latter is at most 2^(I₄). The signed projection of 18g in both cases is 18S−36e, since the mean vanishes at nonzero labels. Use 7/9 of the resulting bound to absorb e/2. Each total price decreases weakly with S up to s, since H has upper slope at most 12 for t≤256.

For a≠0 use w frequency a and the sign of L_z. Projecting on the whole class now costs at most 128B with B=2^(I₄)+2^(K₄) for both z frequencies together. Restricting to M=0 changes the bound to 128B' with

    B' = Σ (2^(Iᵢ)+2^(Kᵢ))/4     over i=4,...,7.

This uses the same indicator expansion with the additional q signs merely interchanging two ranks. Thus use

    (n−s)/4 + max(0,l/2,(18s−128B)/72,(18s−128B')/72).

Here l is zero unless s=n and r=3, when it is n/16. Indeed at s=n the label M is affine, so if nonzero it gives at least n/8 outright. Otherwise E has top C₃+Q∧R on the class for some R and hence at least n/16 ones. This proves the l/2 floor independently.

Alternatively use the B' bounds only and the l/2 floors on nonzero a, dropping the extra price on a=0. This permits the H test on all active zero labels at once. To avoid overestimating T₀ when S<s, put

    s' = min(s, floor(128B'/18)) for l=0, or 0 for l>0

on nonzero a, and s'=s on a=0. Form t by summing the above lower bounds for T₀ with S=s', clipped at zero per class. Add H(t)/56. To verify the substitution, for nonzero a and l=0 the individual bound as a function of S is the maximum of the constant (18n−128B')/72 and (n−S)/4. Thus an S below s' increases the price by at least (s'−S)/4 relative to the price at s, enough to pay for the change in H. On a=0 the price here is simply (n−S)/4. On a class with l>0 we take the trivial lower bound zero on T₀. When S≥s' the chosen lower bound on T₀ holds directly.

On the α=1 classes, if present, put N equal to their total size and B₁=Σ2^(Iₐ) over their masks. Add

    N/8 + max(c/2, 3c/14 + (7N−128B₁)/72).

This is the [paired frequency argument](pairvar8.md) restricted to these classes, where each of the two discrepancy words has weight at least c. Take c=0 except for d=1 and dependent residual u,v polars, when c=8. Indeed in that case the z couplings on the paired half are constant and the two tops have form C₃+Q∧R.

## Global affine and parity tests

For F of type 0 use a second estimate on the entire space. Each scalar projection of the w labels has form R(x,z)=L(x)+zD(x), where D is affine. Denote by p,q' its inactive and active counts. If D is nonconstant let i,k denote the half-ranks of R,R+T on x,z. These are one plus the half-ranks restricted to the kernel of the linear part of D in x, by eliminating the pair containing z. Thus for the corresponding residual pair I,K we have I+1≤i≤I+d and K+1≤k≤K+d. Also i+k≥5 as the restricted T polar has rank six. When d=2 enforce all four rank triangles on the three projections. By quadratic weights on nine bits,

    p+q' = 256 ± 256/2^i,       p−q' = ± 256/2^k,

allowing either signed term to be zero. The contribution to f is at least

    Σp/8 + H(max(0,256−Σq'/2))/56,

summing the three projections. This increases weakly with either p+q' or p−q', by the slope bound. Thus take the two minus signs. When d=1, mask 1 instead has D constant. For D=0 take p=q'=2m(I), for D=1 take p=2m(K), q'=256−p. These use the residual ranks on the two halves. Compare this estimate with the earlier f bound and retain the larger.

On the affine classes the uv coefficient of P is

    (Mᵤ+b)(Mᵥ+c) + U(x,q+1)

for a quadratic or lower U by [the parity calculation](const960.md). When α varies, restrict first to the α=0 half. On each matrix class its quartic top is the exterior product of the two projections of M. A nonzero top forces at least n/16 points, each paying 3/14 additionally. The script marks the class if the three associated half-ranks are all positive and either one is at least three, or the largest equals the sum of the others. Rank additivity makes the two factors independent on disjoint subspaces in the second case. In the first case multiplication by a rank-at-least-six two-form on two-forms has kernel just its own span, by comparison on whole and partial pairs. Further, the tops on two classes differ by Q times the residual polar with mask their xor. This is nonzero at r=3 unless one of the two ranks I,K at that mask is zero. At r=2 it is nonzero if I,K are positive and the larger is three, since a form killed by Q must be supported on the four paired coordinates. It is also nonzero when I=K=1, by rank additivity. Enumerate subsets of the affine classes satisfying these conditions and charge the smallest possible size.

## Reading the check

Compile with `g++ -O3 -std=c++17 check_balvar8.cpp`. All comparisons use units of 1/504. Square roots in H are rounded against the bound by integer arithmetic. The main rows start with d,r, the two types, the two offsets and a count of groups. They give the surviving rank assignments by polar dimension, each with the least combined price rounded for display. The indented lines give a minimizer per group determined by polar dimension, number of positive I among masks 1,2,3 and the pair I₄,K₄. Lines beginning with `row` give the individual surviving assignments needed below. They list d,r joined together, J type, F offset, the j and f prices, the further J and parity charges combined, then all seven rank pairs, each printed as two digits.

At d=1 whenever J misses zero and F attains zero the list is empty. At d=1 with type pair (2,2) and both attaining zero there are five rows, handled below. The 13, 43 and 12 rows for type pair (1,0) at (d,r)=(1,3),(2,2),(2,3) respectively are handled in [the paired-J proof](balpairj8.md). The output contains other surviving assignments. None of these assignments is claimed realizable.

## A six-space observation

Let Q₃=p₁+p₂+p₃ on six bits and C₃ its divided square. For an alternating polar R denote by c the sum of its coefficients on the three pairs. Under exterior duality, using the symplectic identification of the dual, C₃+Q₃∧R is dual to

    R+(1+c)Q₃.

This follows on individual monomials by taking complementary coordinates and interchanging partners. A nonzero dual of rank k forces weight at least k+2 by the [coordinate Gram bound](../spectral/zero.md).

On seven bits with a one-dimensional radical, if R has rank six, the top C₃+Q₃∧R therefore forces at least twelve ones. If Q₃+R has rank at least four choose a six-dimensional complement to the Q₃ radical where Q₃+R has rank at least four as well. When its rank is four choose the hyperplane to omit also some radical vector of Q₃+R, so that its rank is preserved. Rank six drops by at most two. The same restriction of R has rank at least four, proving the claim on both halves. If Q₃+R has rank zero the result follows directly. If Q₃+R has rank two and involves the radical of Q₃, take the complement on which the two-form Q₃+R vanishes by setting its radical-dependent factor to zero. Otherwise the two factors of Q₃+R are orthogonal for the inverse symplectic form since adding their product to Q₃ does not drop its rank. Thus c=1 for R, so the dual has rank six. This argument also shows that if R has rank two and Q₃+R has rank six, the bound is sixteen, by replacing R with Q₃+R.

## The common varying line on u,v

Here both matrix terms are t uv, with possible complementation of t between J and F. The five printed rows have zero residual u,v polars. If the z projection has pair 13, the nonzero J half has radical label of rank two. Its weight must be 32 or it adds eight over the price 60. At weight 32 it misses a hyperplane. The constant discrepancy with top C₃ retains at least four ones on that hyperplane since Q₃ still has rank at least four. This adds two, enough as f≥51.49.

Otherwise the z projection has rank six, j≥74. On the paired F half both discrepancy words have top C₃+Q₃∧R with R the z polar. The observation above gives at least twelve ones in each, so the cost is at least 22. On the affine F half the label is affine. If nonzero it costs at least sixteen. If zero, e≥12 by the same observation and the earlier zero-frequency test before averaging out e gives at least

    e/2 + max(0,16·128−128·8−36e)/56 > 16.

In either case j+f≥112. This excludes the common line.
