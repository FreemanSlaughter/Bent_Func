# A uniform cross-correlation bound for one vanishing section

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Use the [ten-coordinate notation](dc704.md) for a residue of weight w≥704 independent of a bit t. Suppose the phase is p(x)+tλ(x) up to affine terms, with λ nonconstant. On ten variables x put U=ΔₜB, V=ΔₜC.

**If U and U+T both weigh at least 256, the cubic part A of the restriction of T to a λ level is zero or a single volume on three coordinates.** Thus any lower bound above 64 for the weight of T modulo quadratics on these levels excludes the case. This applies to **all 109 ten-coordinate boundary models at 704**, by the [checked minimum of 96](dc704.md#the-109-boundary-models-for-weights-below-192).

## Averaging translated cross-correlations

By the [two-section obstruction](twovol704.md), V vanishes on at least one λ level and D≥370, c≤165. Choose J among U and U+T so that

    V = J + σp + Q,      deg Q ≤ 2,     σ=λ+ε,

with V vanishing on σ=0. Put K=J+T. The two restrictions of J are quadratic or lower and those of K have cubic part A. Write μ for the actual minimum weight of A after adding arbitrary lower terms. The weight v of V on σ=1 is at least μ. Write f for the common value of C at both t entries on σ=0 as a nine-bit word. Then

    c ≥ v + 2 wt f.

Switching from J to K interchanges the levels. By [inequality (1)](dc704.md#the-inequality) applied to K **every transverse difference of K has rank at least six**, since

    32·370 > 8192 + 512·4 + 8·165.

Let S₀,S₁ be the sign sums of the two sections of K. Each has magnitude at most M=512−2μ. The translated cross-correlations are sign sums of the transverse differences, each at most 64. Summing over the 512 translations gives

    S₀ S₁ ≤ 32768.

For any positive upper bound N on M we have S₀+S₁≤N+32768/N, by expanding (N−S₀)(N−S₁)≥0. Since K has weight divisible by eight, this gives the following bounds. Use wt J≥256 in the [first defect estimate](twovol704.md#forcing-a-small-section).

| μ at least | N | wt K at least | D at least | c at most |
|---:|---:|---:|---:|---:|
|128|256|320|394|137|
|112|288|312|390|142|
|96|320|304|388|144|

When the divided square of A vanishes, the two nine-bit phase spectra divided by 16 each have constant parity. Indeed by the [exterior calculation](../spectral/cubic.md#a-nonvanishing-obstruction) A either has a linear factor or uses at most seven coordinates. In adapted coordinates no three cubic monomials cover eight coordinates. In an eight-bit sign sum obtained by fixing one coordinate, the only possible contribution modulo 16 is therefore from two disjoint cubic monomials and a quadratic. For each such quadratic the parity of partitions of the remaining six coordinates is zero by the divided square, also after restriction. The nine-bit sign sums themselves are divisible by 16 by the same expansion. Changing a frequency bit changes a nine-bit sum by twice such an eight-bit sum. This proves the parity claim.

Thus the [second-digit weight P](common704.md#the-even-spectra-in-the-24-high-models) is 0, 1024 or 2048. The [spectral inequalities](../spectral/cubic.md#spectral-cost) give e≤max(1920−4D,1664−7D/2). Hence the three caps on c improve respectively to **114, 120, 122**.

## Minimum at least 128

If the divided square is nonzero, f has degree six with this sixth part by [the integer expansion](b21_672.md). Thus wt f≥8 and c≥144, impossible. Otherwise the improved bound c≤114 gives the contradiction.

## Smaller nonzero minima

Apply [Kasami–Tokura](cubicfactor.md) to a word attaining μ. Apart from a three-volume there are two possibilities with 0<μ<128. We use the phase sections p₀,p₁ on σ=0,1 and write Lᵢ for the absolute Walsh sum of their signs divided by 512. Summing first on t shows that

    D+e/4 ≤ 16(L₀+L₁)−32.

Indeed each section entry contributes twice with its magnitude doubled in the full phase spectrum. Apply the [correlation identity](../spectral/cubic.md) and bound the time entries by one. By Cauchy–Schwarz Lᵢ≤√512.

### A sum of disjoint triples X+W

Here μ=112, so wt f≤15. Its sixth part XW is a volume. By Kasami–Tokura f must be a minimum word of weight eight. In the other forms below twice the minimum the top has fewer than six independent linear factors, since after removing the common factors the remaining sum of two disjoint volumes of degree at least two has none. Thus f is a product of six affine forms with normals spanning exactly the six coordinates of X and W. Its fifth part uses no other coordinates.

By the integer expansion this fifth part is the exterior product of A with the quadratic part of p₀. Hence p₀ has no quadratic terms with any outside coordinate. Indeed two outside indices give a multiple of A and one gives the product of A with a linear form on the six variables, injective since A has no linear factor. Therefore L₀≤8 by Cauchy–Schwarz on six bits. But

    16(8+√512)−32 < 390+3·112/4.

### A product zB with B a sum of k independent pairs

Here k=2,3,4 and μ is respectively 96,112,120. The divided square of A vanishes, so c≤122. The degree of f is at most five and wt f≤13, forcing f=0. Write R for the quadratic part of p₀ after setting z=0. The fifth part of f is z times the sum of the divided square of B and B∧R. Indeed the product of two cubic monomials sharing z contributes z times the two corresponding pairs, and products with quadratic monomials give the wedge term. Thus

    B∧R = Γ(B).

For each full pair in B write rᵢ for its coefficient in R. Comparing at any two full pairs gives rᵢ+rⱼ=1. This is impossible for k≥3 by summing around a triangle.

For k=2, R uses only the four coordinates of B. Indeed an outside pair contributes a multiple of B, and each single outside index contributes B wedged with a linear form on the four coordinates, injective since B has rank four. Besides these four coordinates and z, the terms containing z can use only one extra linear combination. Hence again L₀≤8. But

    16(8+√512)−32 < 388+3·96/4.

This leaves only the stated zero and three-volume alternatives. Run `bash verify_cross704.sh` to verify the arithmetic.
