# Excluding the elliptic phase ranks 8,4,4

In the twelve-variable problem with Walsh peak at most 72, assume elliptic parity Q=a+b+ab and three odd phases quadratic or lower. **At least two odd phases have rank at least six.** We complete the [earlier one-large-rank reduction](elliptic_one.md) by excluding the last triple (8,4,4). All computations beyond the earlier results are the [small multiplication tables](check_elliptic844.py) reproduced below.

## The remaining data

Use the notation of the earlier reduction. We have T=0. The ten-dimensional slice coordinates are u,v,z in dimensions 4,4,2. The odd phase polars are A=B+C, B on u and C on v, with B,C nonsingular there. Write V,W for the four-spaces spanned by the u and v covectors. Write U=vol(V), Z=vol(W) for their volume forms, so Γ(A)=U+Z+B∧C. On the even slice X and the three odd slices Yᵢ of the original Walsh transform divided by eight, put

    K=X/4 mod 2,      Hᵢ=(Yᵢ−rᵢ)/4 mod 2,      rᵢ=(−1)^qᵢ.

The words K,H_A,H_B,H_C on ten bits have weights k,h_A,h_B,h_C and fourth parts D,D+Γ(A),D+U,D+Z. The common fourth part D is nonzero. It is either indecomposable, or up to interchange D=U with k=64 and H_B=0. The latter assertion includes the single-cell result of the earlier reduction.

Write Sᵢ for the support of the transform of rᵢ, σᵢ for its sign there, and ζᵢ for the slope of qᵢ in z. Use unnormalized transforms and put

    δᵢ=2−σᵢ hat(Yᵢ)/256    on Sᵢ,      Δᵢ=Σδᵢ,      L=Δ_A/2+2Δ_B+2Δ_C.

Write n₀ for the number of X zeros (including the origin), nᵢ for the number of positions where Yᵢ=rᵢ. From [the defect identity](elliptic.md) we have the exact equation

    3(k+h_A+h_B+h_C)/4 + n₀+n_A+n_B+n_C + L = 336.                (1)

In particular the four correction weights sum to at most 446. Each δᵢ is a nonnegative integer. On the intersection of two supports their deficits have even sum at least two, by the four-sign rule. At a triple intersection the sum is at least three. Whenever ζ_A=ζ_B=ζ_C we have

    L ≥ 63/2 + 3(Δ_B+Δ_C)/2,                                    (2)

since both small supports lie in S_A and meet in a single point.

## Restriction tools

When D uses only V+W, each correction has four z sections with the same fourth and third parts. For a fixed nonzero direction d in z the two section differences are quadratic or lower with the same polar P for both pairs. For K,H_A,H_B,H_C together, the sum of these four polars is

    ((ζ_A+ζ_B)·d) B + ((ζ_A+ζ_C)·d) C.                           (3)

This is the [cubic carry relation](elliptic_one.md) with the extra K included because X=4K modulo eight. If all corrections ignore z, the ζᵢ coincide.

An eight-bit nonzero affine difference has weight at least 128. A polar of rank at least four costs at least 96 disagreements in each pair. A rank-two difference of minimum weight 64 vanishes on three parallel six-flats. Their three pairwise unions are hyperplanes with distinct normals. If a section fourth part restricts nontrivially to one of those hyperplanes, each of the agreeing sections contributes at least eight there in addition to the disagreements. This gives a pair cost of at least 80. Thus a correction of weight below 160 whose section fourth part has at most one independent linear factor and is nonzero ignores z. Indeed if one difference is nonzero affine, the other pair contributes at least 32 by the quartic minimum. For weight below 128, independence holds without the fourth-part condition by the degree-two derivative bound.

For a fourth part G on eight variables use the ranks r₀,r₁,r₂ of multiplication by G in exterior degrees 0,1,2. The [evaluation Gram bound](../degree11/r10pairs.md) on the four parallel sections is 4(2r₀+2r₁+r₂). We can also use this estimate on any chosen eight-dimensional direction and its translates. The linear factor space is the kernel in degree one. Recall that Γ(A) on V+W has ranks 1,8,28, a volume contributes rank six in degree two, and a perturbation of Γ(A) by at most two volumes has r₀=1,r₁=8 and weight bound 136, as proved in observation 2 of the earlier reduction.

## Indecomposable D with both smaller weights at least 96

Here k≥96 by the Reed–Muller minimum and its weight gap. If H_A=0 then k≥184 and h_B,h_C≥160. If h_A=64 then k≥160 and h_B,h_C≥136 by the bounds just recalled. If h_A=96 its fourth part is the sum of two volumes whose spaces intersect in dimension two by Kasami–Tokura. Then k≥140. Each of H_B,H_C has fourth part Γ(A) plus those two volumes and one more. On a fixed nonsingular eight-space the degree-two multiplication rank is at least 28−11−6=11, since the images of the first two volumes intersect in dimension at least one when both survive. The linear rank is at least six, because three independent linear factors would give a volume and degree-two rank six. The Gram bound is therefore at least 100 on ten bits, hence at least 112 by the weight gap. This excludes h_A=96.

Suppose h_B,h_C are not both 96. They total at least 208. If h_A=112 or 120 then k≥128 by the two-volume bound or the [two-factor bound for the other low-weight family](elliptic862.md). This gives total weight at least 112+128+208=448, exceeding (1). If h_A≥128 then k≤446−128−208=110. Thus k=96, and K has fourth part a sum of two volumes, so h_A≥136. This leaves only k=96 and smaller weights 96 and 112. Now n₀≥8. Indeed a word of weight 96 is a product of two affine factors and a hyperbolic rank-four quadratic on independent coordinates. There is a flat of codimension at most two through the origin on which K vanishes. Either one factor vanishes there or the quadratic vanishes on a maximal totally singular plane through the given inactive value in its four variables. On this flat 1+X/8 mod 2 is a degree-at-most-five indicator of zeros containing the origin, by the integer Walsh coefficient divisibility. This proves the claim. But 3(96+136+208)/4+8>336.

It remains to exclude h_B=h_C=96. Denote the fourth parts of these two corrections by G_B,G_C. Each uses six essential covectors and has a two-dimensional space of linear factors. Write P for the factor space of G_B. For any nonzero p in P pass to the quotient of the covectors modulo p. There G_C equals U+Z. If p lies outside V+W the latter still needs eight covectors. If p lies inside V+W but in neither V nor W the two projected four-spaces meet in a line, so their sum of volumes needs seven covectors by observation 3 of the earlier reduction. Both are impossible. Hence P is contained in V or W, since a linear space is not a union of two proper subspaces.

Suppose P lies in V. Modulo any nonzero p in P, G_C becomes Z. Thus p belongs to the support space of G_C, as otherwise projection would preserve its support dimension six. The same support space contains W since it contains p and its projection contains the projected W. It therefore equals P+W. Now G_C+Z is divisible by both factors of P, so is vol(P)∧R for a two-form R on W. The support dimension of G_B=U+vol(P)∧R is four plus the rank of R, by completing P to a basis of V. Hence R has rank two, making D=G_C+Z decomposable.

If P lies in W the same argument gives D=U+Z+vol(P)∧R with R rank two on V. The multiplication ranks of D on eight variables are 1,8,16. Those of D+Γ(A)=B∧C+vol(P)∧R are 1,8,16 or 1,8,20. For the latter calculation each of the two factor planes can be taken to be a paired or an isotropic pair in its own symplectic four-space. Thus k,h_A≥136, inconsistent with (1).

## Indecomposable D with a smaller weight 64

Take h_B=64 by symmetry. Then D=U+vol(P) for a four-space P. We have p=dim(P∩V)≤2 by indecomposability, and k≥120,112,96 for p=0,1,2 respectively.

First suppose P is not contained in V+W. Choose an eight-dimensional direction annihilated by one covector of P outside V+W on which the u and v coordinates are still independent. Restriction gives h_A≥160 and h_C≥120. Thus k≤102, whence k=96 and n₀≥8 as above. This contradicts (1).

Now P lies in V+W. First take P distinct from W. Write q=dim(P∩W). The following are Gram bounds for H_C, whose fourth part is U+Z+vol(P).

| p | q=0 | q=1 | q=2 | q=3 |
|---|---:|---:|---:|---:|
| 0 | 144 | 144 | 136 | 112 |
| 1 | 144 | 144 | 136 | 120 |
| 2 | 136 | 136 | 136 | impossible |

Indeed choose bases of V,W starting with their intersections with P, and lift a basis of the remainder of P. The two lists of projected vectors are independent modulo the respective intersections. We can thus use the first p and q coordinates of V and W and the sums of the next 4−p−q coordinates in order, as in the [checker](check_elliptic844.py). In every entry the linear multiplication rank is at least seven.

This gives k+h_C≥232. Also h_A≥136, so k≤134 and h_A,h_C≤150. The fourth parts of K and H_A have respectively at most two and zero independent linear factors. For K of weight from 128 to 134 the only possibility requiring two factors is p=2. In that case a nonzero rank-two section difference already forces k≥128, and we need a separate check if k reaches this range. In fact p=2 gives h_C≥136, hence k≤110 by (1), so no such check is necessary. Consequently every correction ignores z by the restriction bounds. Now (2) gives a contradiction since 3(232+136+64)/4+63/2>336.

Finally take P=W. Then h_B=h_C=64 and K has fourth part U+Z, so k≥120. The fourth part of H_A is B∧C with multiplication ranks 1,8,18, giving h_A≥144. The cell estimates (4) and (5) of [the earlier reduction](elliptic_one.md) apply to H_B and H_C individually. They give

    n_B+n_C+2(Δ_B+Δ_C) ≥ 36.

Indeed at E=0 each costs at least 24. For E nonzero the dimensions of its factor spaces in V and W total at most five. If both are at most three, the sum of the lower bounds in (5) is at least 40. Otherwise (4) contributes eight and (5) at least 28. By (1) we obtain k+h_A≤270 and hence k≤126 and h_A≤150. Thus all corrections again ignore z. Inequality (2) now yields at least 63/2+27 additional units beyond 3(120+144+128)/4, a contradiction.

## D=U and the relative slopes

Here k=64, H_B=0, h_A≥160 and h_C≥120. K is a cell u=u₀ with u₀ nonzero. On any nine-flat through the origin defined by a u equation avoiding the cell, 1+X/8 mod 2 has degree at most five, so n₀≥16. Thus h_A+h_C≤362.

For H_A the nonzero fourth part on any seven-dimensional hyperplane direction in the eight variables is Γ of a rank-six polar plus at most one volume. On a nonsingular six-space this costs at least six by the Gram calculation of the earlier reduction, so it costs at least twelve on the seven-flat. For H_C the fourth part U+Z has no linear factor, giving at least eight on each seven-flat.

If a z difference has rank two, in a pair with 64 disagreements the three hyperplanes of agreement count each agreeing position twice. The agreeing ones add at least 36 for H_A or 24 for H_C to the pair cost. A larger rank-two weight is at least 128. Thus such variation costs at least 200 in h_A or 176 in h_C. A nonzero affine difference costs at least 128 plus the two other sections of minimum weights 40 or 30 respectively. Rank at least four costs at least 192. Hence H_A and H_C cannot both vary with z.

Suppose the slopes do not all agree. For some d the right side of (3) is B,C or A. Thus exactly one of H_A,H_C varies and has a difference of that polar. Polar A costs at least 240, too much even for H_A since h_C≥120. Polar B or C costs at least 192. In either pair its weight is exactly 96, since 128+96+120>362. Such a difference is supported on six of the sixteen values of u or v respectively. With polar B on the remaining ten u rows, each of the agreeing sections has fourth part Z in v, for both H_A and H_C. This costs at least 96+20=116 per pair, impossible. Polar C likewise fails for H_C by interchanging the roles of u,v.

Thus either all slopes coincide or only H_A varies and all nonzero right sides in (3) are C. In the latter case ζ_A=ζ_B, h_A≥192, and S_B is contained in S_A, so L≥16+2Δ_C. In the former case (2) applies. Both give n_B<32 by (1). Since H_B=0 this zero indicator has degree at most five, forcing n_B=0.

Multiply all slices by a common character to put q_B entirely on u and q_C on v,z, with z slope ζ_C+ζ_B in the old coordinates. Such modulation translates all physical supports together and leaves the corrections and deficits unchanged. Now ζ_A=ζ_B=0. Since Y_B−r_B is always ±8, the common fifth part E is zero in these coordinates. Thus on the earlier nine-flat avoiding K the indicator has degree at most four, giving n₀≥32. Indeed form 1+(X−4K)/8 mod 2 globally using the lift of K on four u bits. Its fifth part is E. Consequently h_C≤139 in either case by (1). In particular H_C ignores z.

## The two exceptional cells of H_C

The eight-bit word H_C(u,v) has weight at most 34 and fourth part U+Z. Each row in u has odd weight and the binary sum of its support points is independent of v, since its cubic coefficients are fixed. The latter follows by summing over the coordinate hyperplanes. Similarly each column in v has fixed support sum. Call these sums a in u and b in v. Then

    H_C = [u=a] + [v=b].

To prove this, let r be the number of rows v≠b of weight greater than one, s the number of columns u≠a of weight greater than one. Every other row with v≠b is a singleton at u=a, and likewise for columns. The weight is at least (15−r)+3r+(15−s), using also the singletons in row b. Thus 2r−s≤4 and 2s−r≤4, giving r,s≤4. After subtracting the displayed cells the residual cubic vanishes on at least eleven whole rows and eleven whole columns. Its coefficients of u degree at least two are affine or constant in v and must vanish. By symmetry its coefficients of v degree at least two vanish too. The remaining affine dependence on either block is zero by the same rows. This proves the assertion and h_C=120.

Write I=[u=a] and J=[v=b]. With integer addition put

    P = 1+(Y_C−r_C−4(I+J))/8 mod 2.

Its degree is at most five and fifth part Z times the z slope of q_C, since E=0 and the cell lifts have no fifth terms. Off both cells it indicates Y_C=r_C. In both slope cases (1) gives n_C<16. On any eight-flat cut out by a u hyperplane avoiding a and a v hyperplane avoiding b, P has degree at most four. It must vanish there. These flats cover all points off both cells. Write λ for the linear z part of q_C. Now P+Jλ is quartic or lower supported on the two cells. Hence it is a constant combination of I,J. Indeed translate a and b to the all-ones vectors. Every monomial not containing all the u bits or all the v bits has its coefficient determined by a subcube disjoint from both cells and therefore absent.

On the row v=b, u≠a, we have Y_C=r_C−4(−1)^P and P differs from q_C by a constant. Consequently the sum of r_C Y_C over the whole row v=b has the form 64±240 plus an error of absolute value at most 32 from the four positions at u=a. It differs from 128 by at least 144. If all deficits on S_C vanished this sum would be 128, by inversion on those sixteen frequencies. Each unit of Δ_C changes it by at most 256/16=16. Therefore Δ_C≥9.

This excludes the case of unequal slopes, since 3(64+192+120)/4+32+16+18>336.

## One remaining frequency

All ζᵢ are now zero. By (1) and (2) there is at most one unit to spare beyond

    3(64+160+120)/4 + 32 + 63/2 + 3·9/2 = 335.

It follows that Δ_C=9, Δ_B=0 and h_A=160 (the weight of a quartic is even). The common frequency of S_B and S_C has δ_A=δ_C=2 since the B value there has magnitude two after division by 256. This improves the 63/2 in (2) to 32. Hence n₀=32 and n_A=n_C=0 by integrality. In particular L=46, so Δ_A=56.

On S_B, δ_A contributes 32. On the other fifteen points of S_C, δ_A contributes at least 30−(9−2)=23, with even excess since the pair deficit has even sum there. Consequently there is exactly one unit of δ_A outside S_B and S_C in S_A.

In the chosen coordinates S_A consists of all (p,q,0), S_B has q=0 there and S_C has p=0. Inverting the two-bit z sum gives

    32 r_A(u,v) − Σ_z Y_A(u,v,z)
       = Σ_{p,q} σ_A(p,q,0) δ_A(p,q,0) (−1)^(p·u+q·v).

The left side is four modulo eight everywhere, because H_A ignores z and the four Y_A values agree modulo eight and are odd. The contribution on S_B is divisible by eight since σ_A restricted to S_B is a four-bit bent sign (the polar of q_A is the orthogonal sum B+C), and δ_A=2 there. The remaining S_C terms are independent of u. But the single extra frequency contributes ±1 and changes sign as u varies with v fixed. This contradicts the residue modulo eight and completes the exclusion.
