# Degree eleven, rank ten. Exclusion of the fixed radical

**Theorem.** In the [degree-eleven normalization](allranks.md), if the polar of T has rank ten, J must vary along its radical. This eliminates the whole fixed-radical branch. It leaves the varying-radical problem open.

Balanced T is covered by [the balanced exclusion](bal560.md). In the two biased cases the [earlier reductions](allranks.md) and [uniform coset tests](fixedrad_uniform.md) cover w through 592. Here we give one proof for all w ≥ 600. In particular no classification at core weight 300 or beyond is required.

## Reduction to a level of a quadric

Use ten core bits x and the radical bit z. Write

    T=T(x),    J=B(x),    F=A(x)+zL(x),    n=wt T ∈ {496,528},    β=wt B=w/2 ≥ 300.

The polar Q of T is nonsingular. A and B have quartic part Γ₂(Q), the sum of products of two distinct paired monomials in symplectic coordinates. Their difference is quadratic or lower. Put μ=min{wt(B+V) : deg V ≤ 2}.

Use [parts 1 and 2 of the uniform tests](fixedrad_uniform.md). L cannot be constant one. If L=0 put K=A and T′=T. If L is nonconstant, use the correction D defined by X₁−X₀ ≡ 4L+8D modulo sixteen. Then D is quadratic or lower, zero on L=0, and we take K=A+L+D and T′=T+L. In both cases K+B has degree at most two. For β≥300 the proof of part 2 uses only the minimum 232 and the elementary bounds there.

We only need **μ>272**. This follows from [part 3](fixedrad_uniform.md) using just the rows through 272. Each of those cosets fails the tests for every β≥300. This small subset of the computation can also be reproduced by building [the coset checker](check_fixedrad_cosets.cpp) with no extra defines. For n′=wt T′ and h=wt(K on T′=0), the [level bound proved below](#level-bound) gives

    h ≥ 90 if n′=496,       h ≥ 86 if n′=528.                         (1)

## Charging the even channel point by point

As in [the channel estimate](aff528.md), reserve 112 per one of J and 256 for one required zero of X. The allowance is

    b=136n+63232−224β ≤ 63488 if n=496, or 67840 if n=528.

Write R=(X₀+X₁)/2. Its normalized transform has entries 0 or ±1/2, and the reserved frequency charge is at least 64 per nonzero entry. Parseval therefore charges at least **Σ R²/4**. Use this locally, adding R²/4 at each x to the sum of the two X defects. An X defect is 324−Xᵢ² at T=1 and 256−Xᵢ² at T=0. At the one designated zero subtract 256 from the pair cost. The resulting sum of local costs is at most b.

These costs use only |Xᵢ|≤18 and Xᵢ ≡ 2T+4(A+iL) modulo eight, with Boolean operations inside the parentheses. On L=0 we also have X₁−X₀ divisible by 16, either by the vanishing of D there or by the stronger divisibility below. The table gives minima under this condition. The last two columns assume X₁−X₀ divisible by 32 and specify its quotient modulo two. A dash means impossible.

| Condition | Divisible by 16 | 0 | 1 |
|---|---:|---:|---:|
| T=1 | 81 | 81 | 129 |
| T=0, A=1 | 260 | 260 | — |
| T=0, A=0 | 0 | 64 | 0 |

For example the signed active values (−1)^A Xᵢ belong to {−14,−6,2,10,18}. A difference of magnitude 32 forces the endpoints. At T=0 the two lists are {−12,−4,4,12} for A=1 and {−16,−8,0,8,16} for A=0. In the last row, a designated zero with difference divisible by 32 forces both entries to vanish, still costing 256.

**L=0.** By [the divisibility argument](genzero.md) the word U=(X₁−X₀)/32 modulo two has degree at most five. Hence

    M=U+(1+T)(1+A)

has degree six and top Γ₃(Q), the sum of products of three distinct pairs. Indeed each triple occurs three times in the leading product. The [ten-bit moment bound](../spectral/zero.md) gives wt M≥66. The table charges at least 81 per active index, 260 per inactive A one, and a further 48 per one of M. Thus

    b ≥ 81n+260h+48·66 ≥ 66744 if n=496, or 68296 if n=528,

impossible in both cases.

**L nonconstant.** Let p=(n+n′−512)/2 count T=1,L=0, and let k and e count K ones at T=L=0 and T=L=1 respectively. Then k+e=h and k≥20 by the [hyperplane estimate](aff528.md). On L=1 each inactive point costs at least 113, since exactly one F value is one and |R|≥2. This includes the designated zero. Each active K one costs at least 224 by the [active parity bound](aff528.md). Together with the first numerical column this gives

    b ≥ 81p+260k+224e+113(512+p−n)
      ≥ 81p+224h+36·20+113(512+p−n).

For (n,n′)=(496,496),(496,528),(528,496),(528,528) the last expression is at least 69248, 71456, 68736, 70944 respectively by (1). All exceed the allowance. This completes the reduction to (1).

## Level bound

Here T′ is any ten-bit quadratic of nonsingular polar Q and K any word with quartic part Γ₂(Q). Write H=(1+T′)K and h=wt H. By the [moment bound](../spectral/zero.md) and [weight congruence](genzero.md), h≥66 and h≡2 modulo four. We will show that

    n′=496 and h≤86,   or   n′=528 and h≤82

forces the coset of K modulo quadratics to contain a word of weight at most 272.

### Finding a small section

We first prove that some affine eight-flat with nonsingular restricted polar has H-weight at most 14. Suppose to the contrary that every such flat has weight at least 16. These weights are even by degree.

For nonzero v put ℓᵥ(x)=T′(x+v)+T′(x). Denote the two hyperplanes ℓᵥ=0,1 by I and S respectively, and their H-weights by i,s. Write Mᵥ=i−s. Since H is supported on T′=0,

    Mᵥ=Σ_{x in supp H} (−1)^T′(x+v).
    Σ_{v≠0} Mᵥ = h(1024−2n′−1),    Σ_{v≠0} Mᵥ² = h(1024−h).

The second equality uses orthogonality of the translates of a nonsingular quadratic sign, and M₀=h.

On either hyperplane split into two halves by any linear form b with b(v)=1. Each half has nonsingular restricted polar, since the radical of the hyperplane direction is precisely the line of v. If the total weight is a, the absolute difference of the half weights is at most a−32. Its mean square over b equals the number of pairs {x,x+v} on which H differs, by orthogonality on the quotient by v. On S every occupied pair is a singleton. Hence s≥32 and (s−32)²≥s, giving s≥40 since s is even.

On I, if i≤36, at most sixteen pairs differ. In coordinates (y,u,z) with v flipping z, take T′=q(y)+ε+uz, where q has rank eight and I is u=0. Such coordinates follow by splitting off a symplectic pair and translating. On I the derivative of K along v is a quadratic or lower P(y), because its cubic part before restriction is u q(y). At most sixteen points on q+ε=0 have P=1. Thus P is zero or q+ε. Indeed the weight of P there is

    (256+Σ (−1)^(q+ε)−Σ (−1)^P−Σ (−1)^(P+q+ε))/4.

If neither P nor P+q+ε is constant, the last two sums together are at most 160. For nonzero polar ranks 2a and 2b use a+b≥4 and the quadratic Walsh formula, and a nonconstant affine sign sums to zero. This gives weight at least 20. The constant cases give the claim directly.

On S the level T′=0 is z=q+ε. The coefficient of z in K there, before substitution, has quadratic part equal to that of P+q, by the term uzq in Γ₂(Q). Substituting z=q+ε therefore adds no fourth-degree term. Consequently s is the weight of an eight-bit word with fourth part Γ₂ of a nonsingular polar, so **s=46 or s≥54** by [the eight-bit quartic gap](quartic8.md), whenever i≤36.

For h≤78 we have −14≤Mᵥ≤−2. Summing (Mᵥ+14)(Mᵥ+2)≤0 contradicts the two moments above for both n′. For h=82, i=32,34 would give s=50,48, impossible. Then −10≤Mᵥ≤2 and summing (Mᵥ+10)(Mᵥ−2)≤0 again contradicts the moments.

There remains h=86 with n′=496. Now i=34,36 would give s=52,50. Let E consist of the directions with i=32. Then Mᵥ=−22 on E and −10≤Mᵥ≤6 elsewhere. Thus

    336 |E| ≥ Σ_{v≠0} (Mᵥ+10)(Mᵥ−6)
            = 86·938 + 4·86·31 − 60·1023 = 29952,

so |E|≥90.

### A bound on the exceptional directions

For v in E, H is constant on v-pairs in I. So the affine map x ↦ x+(1+ℓᵥ(x))v preserves both T′ and H. Its linear part therefore preserves E. In particular if v,w belong to E and Q(v,w)=1 then v+w belongs to E.

Join two members of E when they pair to one. A vertex v cannot have three mutually orthogonal neighbors w₁,w₂,w₃. Otherwise the three are independent, since they are distinct and pair to one with v. Write ℓⱼ=ℓ_{wⱼ}. The derivative of K along wⱼ on ℓⱼ=0 is zero or T′ as proved above. Adding T′ times a linear word to K makes all three derivatives vanish there, by prescribing the three values of the linear word on wⱼ. This leaves H and the quartic part unchanged.

Choose x₀ with all three ℓⱼ(x₀)=0. On the cube x=x₀+Σ yⱼwⱼ the modified K is constant. For distinct j,k its double derivative along wⱼ,wₖ vanishes on each of ℓⱼ=0 and ℓₖ=0 by orthogonality. Its degree is at most two and its top part is the product of the two linear parts, by double contraction of Γ₂(Q) along orthogonal vectors. Hence it equals ℓⱼℓₖ. On the translated cube x+v all three ℓⱼ equal one. There K has quadratic part Σ_{j<k} yⱼyₖ. It follows that the derivative along v on the first cube has this same quadratic part. On the plane ℓᵥ=0 of that cube the parity of the three yⱼ is fixed, and this quadratic part restricts to a nonzero quadratic part in two variables. But on that plane the derivative is zero or T′, both affine there. This contradiction proves the claim.

Neighbors of v occur in pairs {w,w+v}. Choose one representative r₁ of the first pair, then representatives from the other pairs pairing to one with r₁. Any two of these latter representatives must pair to one, since otherwise they and r₁+v would be three mutually orthogonal neighbors. Together with v the representatives therefore have Gram matrix with every off-diagonal entry one and zero diagonal. Its rank is at least its size minus one, hence the size is at most eleven. Every vertex has degree at most twenty.

The 1024 by 1024 sign matrix with entries (−1)^Q(v,w) has operator norm 32 by orthogonality. Summing its entries over E×E gives at least |E|(|E|−40) and at most 32|E|. Thus |E|≤72, contrary to |E|≥90. This proves the small-section assertion.

### Enumerating the small sections

Choose an eight-flat of minimum H-weight m among those with nonsingular restricted polar. The [eight-bit moment bound](../spectral/zero.md) and the preceding argument give m=10,12,14. Use symplectic coordinates y on it and the orthogonal two-space as labels a=00,01,10,11, with the chosen flat at 00. Write q as the sum of four paired products and C as the sum of their six pairwise products. We can take

    T′(y,a)=q(y)+εₐ,        K(y,00)=C(y)+a cubic or lower word.

The following finite steps are implemented in [the verifier](verify_levelgap.sh). All sums of binary words in the description are over the binary field.

1. **Supports.** Order the m points on the chosen flat. The eight coordinate rows in length m are even and have symplectic Gram matrix by the eight-bit moment argument. Modulo the all-ones row in the even code, they span a nonsingular eight-space. Its orthogonal complement in that quotient has dimension r=m−10. The [support program](level8_support.cpp) enumerates r even rows with nonsingular Gram by their column multiplicities. A basis change and adding all-ones rows act by an affine permutation on the r-bit column labels. The columns affinely span, since otherwise some nonzero row combination is constant. Thus take the first r+1 columns as zero and the unit vectors and enumerate the remaining nine as a multiset, forcing their sum so that all rows are even. Orbit removal uses bit flips and elementary row additions, generating the affine group. Recover the eight coordinate rows as a symplectic basis of the orthogonal complement, lifting each row with last bit zero. The choices amount only to symplectic coordinates, translations and permutation of points. Discard repeated points. Test all translations to put the points on q=ε₀₀. The level is uniquely determined since the points affinely span by the Gram matrix. This leaves five supports.

2. **Lifting.** On q=ε₀₀, require K(y,00) to be the support indicator. [Binary elimination](level8_lift.py) gives four consistent solutions up to the kernel, of weights 10,12,14,14 on the level. In each case the rank is 84 on 93 cubic or lower coefficients. The kernel consists exactly of (q+ε₀₀) times an affine word. These nine dimensions are independent since the opposite level affinely spans. Choose one lift V, as adding T′ times an affine word to K leaves H unchanged and only shifts or negates the active transform.

3. **Other labels.** Put K(y,a)=V(y)+Pₐ(y) for a≠00. Each Pₐ has degree at most two because the quartic top has no term with three y bits and one label bit. The sum of their polar forms must equal the polar of q, from the term q(y)a₁a₂. The remaining affine parts are unrestricted. The three labels may be ordered by their weights on q=εₐ, since every permutation is linear on the label space. Their first two weights are at most ⌊86/2⌋−m, since the smallest is at least m and the largest is at least the middle. On each of these first two labels take polars modulo the polar of q by clearing its first paired coefficient. Indeed adding T′ times a linear form in the labels allows these two choices independently, with the third then forced.

4. **Scanning.** For each level q=t the [polar scan](level8_scan.cpp) lists all quadratic parts modulo q admitting an affine correction of level weight at most 43−m. Split y into two four-bit blocks. Loop over the 32 first-block quadratic parts, all 65536 mixed matrices and 16 first-block linear masks. The 16 partial signed sums over the first block are read from four-bit transforms. Their absolute sum bounds the final correlation for every second-block term. If this could attain the cutoff (level size minus twice the weight limit), try all 64 second-block quadratic parts and transform in the second block. Retain a polar whenever the maximum absolute value reaches the cutoff.

5. **Assembly.** The [assembly program](level8_glue.cpp) recomputes all linear masks by full eight-bit transforms for each retained polar, now enforcing the minimum m. For each ordered pair of corrections within the total budget it computes the last polar as the sum of the first two modulo q and tries every affine correction on that label. The required extra q+ε₁₁ is restored at reconstruction. Only the better constant sign can occur, since even the largest weight is at most 86−3·10=56, below half of either level size. The four ε values have exactly one one for n′=496 and three ones for n′=528. Both placements and weight ties are included.

For each output [the final check](level8_test.cpp) reconstructs all 1024 values, checks n′ and h, and computes the peak P of the absolute unnormalized Walsh transform of T′(−1)^K. The complete [transcript](levelgap_checks.txt) gives the following counts, with repetitions allowed.

| n′ | h | P | Records | h+(n′−P)/2 |
|---:|---:|---:|---:|---:|
|496|66|164|264|232|
|496|86|148|43578|260|
|528|82|148|48779|272|

For an affine λ chosen at the peak with the favorable sign, K+T′λ has weight h+(n′−P)/2. This word is in a translate of the coset of K, since the derivative of Γ₂(Q) along u equals T′Q(u,·) modulo quadratics and Q is nonsingular. Hence the original coset contains a word of that weight, proving (1) and the theorem.

Run `bash verify_levelgap.sh` to reproduce the new calculation with g++ and Python 3.10 or newer. No model files or third-party Python packages are needed for the level bound.
