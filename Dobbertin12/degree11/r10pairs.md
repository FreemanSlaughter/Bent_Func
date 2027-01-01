# Sum and difference bounds at rank ten

Continue the [degree-eleven normalization](allranks.md) at polar rank ten. The following is a computer-assisted necessary condition. Write t for the weight of T and w for the weight of J. Take ten coordinates a and a radical bit z, so that

    T(a,z) = q(a) + e z.

Write Q for the rank-ten polar of q. At t=1024 we have e=1 and can absorb any linear part into z, taking q to be a sum of five pair products with weight 496. At t=992 or 1056 we have e=0 and q has weight t/2. In all cases the origin is unchanged. Write

    F(a,z) = A(a) + z M(a),      J(a,z) = B(a) + z L(a).

Since the shared fourth part is C=Γ(Q), the divided square of Q, M and L have degree at most two. Since F+J is quadratic, M and L have the same polar P. Put i=rank(P)/2 and j=rank(P+Q)/2. These ranks do not depend on the choice of transverse slice. In particular i+j≥5.

**Result.** The case i=j=5 is impossible for every t. At t=992 the cases (4,5),(5,4) are also impossible. The following upper bounds on w follow before any extra rounding from fixed-radical or small-weight arguments.

| i | j | 992 | 1024 | 1056 |
|---:|---:|---:|---:|---:|
| 0 | 5 | 652 | 640 | 692 |
| 1 | 4 | 712 | 656 | 748 |
| 1 | 5 | 652 | 656 | 692 |
| 2 | 3 | 764 | 640 | 804 |
| 2 | 4 | 696 | 640 | 740 |
| 2 | 5 | 636 | 636 | 680 |
| 3 | 2 | 812 | 644 | 852 |
| 3 | 3 | 756 | 648 | 800 |
| 3 | 4 | 688 | 648 | 728 |
| 3 | 5 | 628 | 644 | 672 |
| 4 | 1 | 876 | 720 | 912 |
| 4 | 2 | 764 | 724 | 808 |
| 4 | 3 | 712 | 728 | 752 |
| 4 | 4 | 680 | 724 | 724 |
| 4 | 5 | excluded | 672 | 664 |
| 5 | 0 | 948 | 748 | 984 |
| 5 | 1 | 828 | 768 | 872 |
| 5 | 2 | 720 | 800 | 764 |
| 5 | 3 | 648 | 756 | 708 |
| 5 | 4 | excluded | 676 | 644 |
| 5 | 5 | excluded | excluded | excluded |

In particular, if P=0 then **L=0**. A constant one would give w=1024. For a nonconstant affine L the points over L=1 contribute 512 ones. On the affine hyperplane L=0 the restriction of Q has rank eight, so B contributes at least 46 on each of two parallel nonsingular eight-flats by the [eight-bit bound](quartic8.md). Thus w≥512+4·46=696, exceeding the three bounds in the first row. When L=0 we have w=2 wt B divisible by eight by the ten-bit weight divisibility in the [quartic calculation](quartic10.md).

The table lists the results of this comparison alone. The [joint estimate](r10joint.md), [fiber argument](r10last.md) and [balanced comparison](r10b45.md) subsequently eliminate (4,5) in every column and (5,4) in both biased columns.

## Two Parseval equations

Write X₀,X₁ and Z₀,Z₁ for the z slices. For each sign s=±1 the normalized Fourier coefficients of X₀+sX₁ and Z₀+sZ₁ are in {0,1,−1}, with exactly one nonzero for each character. Indeed they are twice the corresponding coefficients of X,Z. Thus we have two separate identities, each summed over 1024 positions,

    Σ (X₀+sX₁)² + Σ (Z₀+sZ₁)² = 1024².

For any of the four sum or difference words D, take a quadratic or lower word R of polar rank 2k. Use the bounds

    Σ D (−1)^R ≤ 1024·2^k,      2^k Σ D (−1)^R ≤ Σ D².

The first uses the absolute sum of the normalized quadratic sign spectrum. The second uses its peak 2^(−k), together with the identity that the number of occupied frequencies of D is Σ D²/1024. These hold with either sign of the left side.

## A further quartic on each side

For a pair (x,y) at a given a on one side, use the following notation. On the X side let (x,y)=(X₀,X₁), let f,g be the two F values and m=M=f+g. On the Z side use (Z₀,Z₁), the J values, and m=L=f+g. On each side define u by separate formulas, taken modulo two after division over the integers.

| Side | Condition | u |
|---|---|---|
| X | e=0 | (x−y−4m)/8 |
| X | e=1 | ((−1)^m (x+y)−2)/8 |
| Z | Both | (x−(−1)^e y−4m)/8 |

In every row u is a quartic or lower word with fourth part Γ(P). Indeed on the first and third rows the indicated sum or difference of integers before subtracting 4m is 4m modulo eight. On the second row x+y equals 2 times the sign of m modulo eight. There u is equally (x+y−2+4m)/8 modulo two. In every case the underlying integer sum or difference has all multilinear coefficients of order at least four divisible by sixteen. For the difference this follows by taking a coefficient involving z in addition to the four coordinates, using the Walsh character expansion on twelve bits with division by four. For the sum use twice one slice plus the difference. In lifting m to its integer indicator modulo four, its degree-four contribution is −2Γ(P) and there are no higher terms. This proves the assertion.

## Weight constraints

Use the labels q,m and their product, together with f and u. For binary coefficients take the word

    H = h₀ f + h₁ u + h₂ qm + b₀ q + b₁ m + c.

Its fourth part is D=h₀ C+h₁ Γ(P)+h₂ QP. Each product of H with a quadratic indicator of polar R has sixth part DR. All products of top forms use exterior multiplication. For each of R=Q,P,P+Q the verifier tests weights on the indicated level of q,m,q+m. It also uses the unrestricted weight of H. The weight of m or q+m with polar half-rank k is at least 512−512/2^k.

Here is the support estimate used for the fourth and sixth parts. For a nonzero top form G on ten variables of degree 10−2d, let rₐ be the rank of multiplication by G on exterior degree a. Then the weight of a word with this top is at least

    max(2^(2d), r_d + 2 Σ_{0≤a<d} rₐ).

The first bound is the Reed–Muller distance. For the second, restrict all monomials through degree d to the support. The Gram rank of these evaluations is r_d by the full-degree coefficient rule and exterior duality. The rows of degree below d lie in the radical. At each degree a<d they contribute at least rₐ dimensions modulo lower rows, since any polynomial vanishing on the support gives zero on multiplying its top by G. The sum of dimensions of the row space and its radical cannot exceed the support size. This proves the formula.

For G=Γ(R) of half-rank k=0,…,5 of R, the bounds used on ten bits are respectively 0,0,64,128,184,232, by fixing the radical and using the top monomial, [six-bit](../spectral/degree9.md), [eight-bit](quartic8.md) and [ten-bit](quartic10.md) bounds. For any fourth part we may also sum two sixth-part bounds over opposite levels of the same quadratic.

The verifier computes these lower bounds uniformly for each (i,j). It uses the [simultaneous normal form](twisted8.md) for two alternating forms with Q nonsingular. The same proof by splitting cyclic spaces applies with five pairs. In a basis with Q pairing the two coordinate halves, the cross block of P is a direct sum of companion matrices. The routine forms enumerates all ordered compositions of five with all binary monic polynomials for each block, 512 choices with possible repetitions. Taking the minimum in each rank pair gives a valid common floor.

## Integer verification

Run [the verifier](check_r10pairs.py) with [the certificates](r10pairs.json) in the same directory. Only the Python standard library is needed.

Each row of the linear system is an upper bound on a sum. The possible local states are listed separately on X and Z. On X use each multiple of four in [−16,16] at T=0 and each integer congruent to two modulo four in [−18,18] at T=1. On Z the sign of T times the value runs from −15 to 17 in steps of four. Recover f,g,m,u by the formulas above. There are 1024 positions on each side. At least one X position has q=x=0 by balance.

The integer multipliers in each certificate are nonnegative. The checker forms the indicated linear combination and verifies pointwise that its local coefficient is at least the listed scale times the number of J ones on a Z pair, or at least zero on X. Dividing the summed right hand side by the scale and rounding down to a multiple of four proves the bound. For a zero scale the combined right hand side is negative, giving impossibility. Thus the verification uses exact integers and does not need a linear programming solver.

For the tuple labels in the certificate the first bit selects X or Z. In a weight row the next integer after the tag encodes h₀,h₁,h₂ from least to most significant, followed by b₀,b₁, the mask for the level, c and the level flip. The four masks select 0,q,m,q+m in that order, with mask zero denoting the unrestricted weight. The labels F and occ use the two signed Fourier bounds in the order displayed. These take the sign s, the quadratic mask and the overall sign of the tested correlation.
