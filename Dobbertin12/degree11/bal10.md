# Balanced T at the three smallest auxiliary weights

Let t=1024 and w be 464, 520 or 528 in the [degree-eleven normalization](allranks.md). We give a computer-assisted contradiction for all three values. Throughout, a hat denotes the unnormalized ten-variable Walsh transform. Congruences involving Boolean words use their integer indicators, except that binary polynomial identities and degrees are over the binary field.

## Aligning the halves

Write T=q(x)+z with q nonsingular on the ten core bits. By [the first weight calculation](quartic10.md), J ignores z. Since F+J is quadratic, the difference of F along z is affine on x. In fact we can arrange that F also ignores z.

Translate the odd half Z by a vector b in the eleven coordinates, then multiply both X and the translated Z by the common sign (−1)^ℓ where ℓ(a)=T(a)+T(a+b). This is a linear shear of the full frequency space followed by multiplication by a signed character. It preserves the divisibilities of the integer multilinear coefficients, disjoint spectra, T, and the occurrence of a zero of X. The residue of Z modulo four is restored, J is translated, and F changes by Tℓ. The possible ℓ are all affine functions of x, since the polar of q is nonsingular there and the z component of b adjusts the constant. Take ℓ equal to the z difference of F. Now use the [three normal forms](form10.md) on the core, allowing translations of the distinguished zero. Write

    J=B(x),    F=D(x)=B(x)+U(x),    deg U≤2,    R=(−1)^q.

In these coordinates q is fixed up to affine terms. The X and Z coefficients of order k≥1 are divisible by 2^(k−1) and those of C=X+Z by 2^k, in the orders used below. These facts follow by the [integer character expansion](linear11.md) for the spectra of signs on twelve and eleven bits, respectively.

## Two channels and the first parity bound

At each core point let a be the X value at T=1 and i its value at T=0. Put cⱼ=(−1)^T Z on slice z=j. Thus

    |a|≤18, a≡2−4D,    |i|≤16, i≡4D,    |cⱼ|≤17, cⱼ≡1+4B    (mod 8).
    u=a−i,    v=a+i,    c=c₀+c₁,    l=c₀−c₁.

The difference channel of X,Z is (−Ru,Rc), and the sum channel is (v,Rl). In either channel the two unnormalized transforms have exactly one entry ±1024 and one zero at each frequency, by the two sign slices of the original function. In particular

    Σ(u²+c²) = Σ(v²+l²) = 1024²,   |Σv|≤1024,
    Σ(c±u)≤32768,   32 Σc≤Σc²,   32 |Σu|≤Σu².

Indeed the transform of R has all magnitudes 32. For the last two inequalities count occupied frequencies using Parseval.

Let P=(v−2)/8 and L=l/8 modulo two. Both have degree at most three since the slice sums X₀+X₁ and Z₀+Z₁ have order-four and higher coefficients divisible by sixteen. Also P+L is quadratic or lower since it equals (C₀+C₁−2)/8 modulo two. Each of D,B,D+P,B+L has the prescribed fourth part and so weight at least 232.

The first [integer certificate](check_bal10.py) gives wt P+wt L≤209 from these inequalities and the presence of i=0 somewhere. A nonzero cubic or lower word weighs at least 128, and a nonzero quadratic or lower word at least 256. Thus **P=L=0**.

## One fourth-degree correction

Put p(x)=⌈wt(x)/2⌉ on each free block. Use the following integer lifts.

| w | Free block sizes | m |
|---:|---|---|
|464|10|p(x)−1|
|520|6,2,2|p(x)+p(y)+p(y′)−2|
|528|4,4,2|p(x)+p(y)−p(y′)|

In the first row the [symmetric minimum](quartic10.md) already has this convention, by evaluating it at the eleven possible Hamming weights. In every row B indicates m≡0 or 3 modulo four. Define

    q₀=m mod 2,  r₀=(−1)^m,  d=2m−3,  E=(r₀(1−4B)−d)/8 mod 2.

The product Rr₀ is a signed character. Since L=0, both cⱼ have a common correction V given by

    r₀ cⱼ ≡ d+8V   (mod 16).

The left side on slice zero is Z₀ times a signed character and the coefficients of d in order five and above vanish modulo sixteen. Hence deg V≤4. We have |Σ r₀ d c|≤6144 in the first row and ≤7168 in the other two, from the absolute sums of the normalized coefficients of d, respectively 6 and 7, and the spectrum of Rc.

Put π=(a−2(−1)^D)/8 modulo two. Since v≡2 modulo sixteen we have

    X₀ ≡ 2q+4RD+8π,    Z₀ ≡ R(1−4B)+8(E+V)    (mod 16).

Add the two identities. In integers D−B=U−2BU. The order-four and higher coefficients of C₀ vanish modulo sixteen. The contribution from lifting the binary word U modulo four in degree four is −2Γ(pol U), by expanding an XOR as an integer polynomial. Here Γ denotes the exterior divided square, represented by the sum of products of pairs of distinct quadratic terms, with overlaps immaterial modulo cubics. Since q+q₀ is affine this gives

    π = E + V + BU + q₀U + Γ(pol U)    modulo words of degree at most three.    (1)

In particular π+E has degree at most six. The Gram matrix of affine monomials on the support of π is the same as on E by the full-degree coefficient rule. In all three rows E weighs 12,28,28 respectively, the Gram rank is ten, and the constant row of the Gram matrix vanishes, checked by binary elimination. The constant evaluation vector is nonzero because the rank is positive. It belongs to the radical, so the support has size at least 10+2 by the [moment bound](../spectral/zero.md). In particular **wt π is even and at least 12**.

## Integer upper bounds

The [verifier](check_bal10.py) lists allowed pairs (a,i) and (c₀,c₁) separately. Each list receives 1024 selections with repetitions. It uses the two channel equations, inequalities and four weight floors above. After P=L=0, it also counts the prescribed multiplicities of each pair (B,r₀d) and uses the bound involving d. Write off for the weight of V outside B. The [certificates](bal10.json) use these rows to bound wt π. Here are the even upper bounds. Each entry with a condition on off applies to all larger off values too.

| wt V | w=464 | w=520 | w=528 |
|---|---|---|---|
|0|60|34|32|
|64|22 at off≥22|22,16,14,12,≤10 at off≥8,16,18,22,24 respectively|14,12,≤10 at off≥14,16,20 respectively|
|96|≤10 at off≥24|≤10 at off≥8|≤10 at off≥8|
|112 or 120|≤10 at off≥18|≤10|≤10|
|≥124|≤10|≤10|≤10|

For precision, suppose each row is a sum of local values Aⱼ bounded above by bⱼ and the objective sums local values f. For the positive denominator d′ and nonnegative integer multipliers λⱼ supplied, an upper bound on d′ times the objective is

    Σ λⱼ bⱼ + Σ_groups (group size) max_states in group (d′ f − Σ λⱼ Aⱼ).

The verifier evaluates this expression with integers. The first bound on wt P+wt L uses the same rule. No floating point optimization is required to verify any inequality.

## Excluding nonzero V

By the Kasami–Tokura low-weight theorem, cited in [the earlier proof](../spectral/zero.md), the only positive weights of RM(4,10) below 128 are 64,96,112,120. At 96 the support is the symmetric difference of two six-flats meeting in dimension four. The [intersection checks](r10flats.md) give off at least 36,22,20 respectively. At 112 or 120 in the first column the support is either a symmetric difference of two six-flats, with at most 84 points in B, or contained in an eight-flat. The latter contains at most (232+3·48)/4=94 points of B by its spectrum. These bounds rule out all weights above 64.

At 64 the support is an affine six-flat. For w=464 the maximum intersection is 42, so wt π≤22. The [symmetric moment test](r10moment464.md) applied to (1) forces U constant. At U=1 the inactive weight h=792 contradicts the [basic estimate](allranks.md). At U=0 the distance of E+V from the zero word is between 52 and 76, so its distance from any cubic or lower word is at least 52 by minimum distance 128. This contradicts (1).

For w=520,528 the intersection check leaves 690 flats across the two cases. The [orbit calculation](check_bal10flats.py) reduces them to 16 using adjacent transpositions in the augmented even-subset blocks. These preserve B,q₀,E. The six-variable test below excludes every one.

## Projection and moment tests

For fixed V, (1) constrains the polar of U. The [six-variable checker](check_bal10.cpp) chooses a linear basis split into six plus four and works on its sixteen parallel six-flats. The restriction of the polar is common, with 32768 choices. On each flat we allow its own affine part for U, giving 128 continuations. The contribution Γ restricts naturally modulo cubics. For a flat indicator V only the product of the four restricted linear normals matters modulo cubics, also common to the sections. To compute distance from cubics, take the syndrome of 22 binary moments through degree two on six variables. This describes exactly the quotient by RM(3,6) by Reed–Muller duality. A breadth-first search adding single-position syndromes gives minimum distance in all 2^22 classes. Sum the sixteen individual minima to obtain a lower bound on wt π. For nonzero V at weights 520 and 528 the first two bases tried suffice.

At V=0 the limits for w=520,528 are 34,32 respectively. The same method leaves lists of 223 and 35 possible restrictions respectively. Apply each list to 30 bases obtained by permutations within blocks. These preserve the three fixed words. The first three projection maps together have rank 42 on 45 polar coordinates. Enumerate triples obeying the three consistency relations and all eight lifts per triple, then filter by the remaining 27 projections. The checker constructs its bases by invertible elementary operations with fixed seeds. The rejection of a polar uses necessary conditions only. It leaves 35 and 7 polars respectively.

For every surviving polar try all 2048 affine corrections. Compute the Gram matrix of all monomials through degree three on the support of the right hand side of (1). Products have degree at most six, so the unknown cubic contributes nothing. Its rank cannot exceed wt π. This leaves **four candidates at each weight**. At w=464 use instead the [twelve-point moment enumeration](r10moment464.md), leaving **39 candidates** after unique decoding. The affine symmetries used there preserve B,E and the polar of q₀. Since our proof permits q to change by any affine function, they also preserve the required conditions on actual solutions.

## The remaining 47 candidates

Decode the cubic in (1) by coordinate-flat majorities in descending degree. This is exact for the required radius at most 60, below half the cubic minimum distance. The [integer verifier](check_bal10.py) recomputes D and π for every candidate. Write g=(−1)^D. In the earlier inequalities fix wt D to its actual value and add

    Σ gv ≤ Σ |ĝ|,
    4 Σ gu + b Σ c ≤ Σ max(4 |hat(r₀g)|, 32b),    b=0,…,10.

For the first use the spectral bound on v. For the second use the disjoint spectra of Ru and Rc. The sign R differs from r₀ by a signed character and has constant transform magnitude 32. The pointwise maximum follows because at most one of the two transformed entries contributes. For 39 candidates the resulting upper bound is strictly below the decoded weight, including cases where the bound is negative.

For the other eight, group the core by sizes of the even subsets in the displayed blocks. At w=464 use subblocks generated by transpositions of the eleven augmented positions that fix D and π. The verifier tests each such transposition on the entire core. For every group it verifies constancy of D,π,r₀,d and thus B. In particular these groups are orbits under linear permutations preserving the local constraints. Take a distribution on admissible X states and one on admissible Z states at each orbit, with D,π fixed and V=0. An actual solution gives such distributions by averaging over the permutation group.

The two total energies, linear in the state distributions, still equal 1024². The means of each of

    v,    r₀ l,    r₀(u+c),    r₀(u−c)

have Walsh magnitudes at most 1024. This holds before averaging by disjointness and the common character change, and afterwards by convexity since the linear permutations just permute Walsh coefficients. For each character sum the signs over each orbit to encode these bounds. Using only the two lower energy bounds and the signed spectral bounds, the last certificates give a strictly negative upper bound on the zero objective. This rules out all eight distributions and completes the balanced case.
