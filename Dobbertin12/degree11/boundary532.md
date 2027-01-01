# The boundary at auxiliary weight 532

**Subsequent result.** [Excluding weights 384 and 532](boundary.md) gives the updated bounds and proof guide.


This is a reduction of an open case. The same normal form of J works for each parity weight. For balanced T we further reduce the possible differences and error sets.

## A single class for J

By [the first weight gap](quartic10.md) there is a transverse section B of weight 232, the other section has weight 300, and their sum L has weight 256. Choose the first section as z=0 and the symmetric coordinates B=1+σ₃+σ₄. The polar Q of the quadratic on the core equals that of σ₂. The word L is quadratic or lower and hence the indicator of an affine eight-flat S. The intersection size of B with S is (232+256−300)/2=94. Thus all three nonconstant normal characters of S must give their maximum possible signed sum 48 on B, since 4·94=232+3·48.

Use the [twelve-point description](split10.md). The 66 large characters correspond to the edges of the complete graph on the twelve positions. Indeed they test the parity of two positions, giving the covectors of weights 1,2,9,10. The sum of two distinct such characters, in binary notation, is another edge exactly when they meet. Thus the normals are a triangle. Permutations are transitive on triangles and preserve Q by the [pairing description](r10moment464.md). For each triangle the three required signs determine at most one coset. Taking the pairs with the fixed last position and the first two positions gives the special coset x₁=x₂=1, since the character sums at the two singletons are −48 and at their sum are 48. Consequently

    J(x,z) = B(x)+z x₁x₂,       B(x)=1+σ₃(x)+σ₄(x).                  (1)

There are 220 choices for S in the fixed B model. The polar P of L=x₁x₂ has rank two, and Q+P has rank eight. Indeed the inverse matrix of Q equals its matrix, with ones off the diagonal, so the two coordinate normals pair to one. The corresponding rank pair in [the general bounds](r10pairs.md) is (1,4).

As an additional check, on S the remaining eight variables have weights 0,5,6,7,8 on the support of B. The indicator transform there has absolute values 34,6,2 at nonzero slopes, with multiplicities 9,120,126. This follows by the binomial character sums as in [the exceptional row](tenone.md). For the 1024 slopes of transverse graphs z=ℓ(x) the unordered section weights are therefore

| Weights | Slopes |
|---|---:|
|232,300|40|
|260,272|480|
|264,268|504|

Each eight-bit slope has four extensions. For zero slope on S the difference is 68, and for nonzero slope it is twice the transform magnitude.

## Two derivative forms for balanced T

Let T=q(x)+z. Write M for the difference of F along z, so M+L is affine. The odd-half translation and common sign used in [the balanced proof](bal10.md), followed by translating both halves back by the same vector (b,c), restore J exactly. They replace M by

    M(x+b)+q(x)+q(x+b)+c.

Thus we may change the slope of M+L by any element in the image of Q+P, and its constant arbitrarily. The slopes x₁,x₂ span a complement to that image, since they restrict to a basis on its radical. The permutations of the three triangle vertices act as the full linear group on these two slopes and preserve the coset S. They act transitively on the three nonzero classes. Hence we may use **M=L or M=L+x₁**. The affine terms in q remain unrestricted, and a zero of X persists.

## Corrections on the four sections

Keep the definitions of a,i,u,v,c₀,c₁,c,l,r₀,d from [the balanced proof](bal10.md) with the first row for B. Here the value of F at T=0 is D=F(x,0)+qM and its value at T=1 is D+M. In particular

    a≡2−4(D+M mod 2),     i≡4D,     cⱼ≡1+4(B+jL)      (mod 8).

Define the binary words

    P₀=(v−2+4M)/8,     H=(Z₀+Z₁−4L)/8,    H₀=(l−4L)/8=H+qL,
    π=(a−2(−1)^(D+M))/8,       V=(c₀−r₀d)/8.

Then P₀,H have degree at most three and P₀+H degree at most two, by the same slice divisibilities and the fact that M,L involve only x₁,x₂. The degree of V is at most four. On each of the four eight-bit sections indexed by (x₁,x₂), the words D,D+P₀,B,B+H₀ all have fourth part the divided square of the nonsingular eight-bit restriction. Thus their weights are between 46 and 210. The section sizes of B are 46,46,46,94.

Use these conditions, the two channel equations and inequalities, the occurrence of i=0, and |Σ r₀ d c|≤6144. We keep the exact multiplicities of B and r₀d on each section. For every two-bit character χ also impose

    |Σ χ v|≤1024,    |Σ χ(−1)^L v|≤2048.

The second sign has normalized spectral absolute sum two, giving the second inequality. The [integer checker](check_bal532.py) applies the [certificates](bal532.json) by the same local maximum formula as in the earlier balanced proof. Write h for the weight of H outside S, where it equals H₀.

| Assumptions | Upper bounds |
|---|---|
|None|wt P₀≤151, h≤124|
|wt P₀≥128|h≤23|
|h=0 and wt P₀≥128|wt π≤23, wt V≤87, wt V outside S≤28|
|h=0 and P₀=0|wt π≤45|

The cubic low-weight gap gives wt P₀=0 or 128. If it is 128, h≤23 forces H zero off S, since a nonzero cubic on eight bits weighs at least 32. If it is zero, H is quadratic or lower. A nonzero common quadratic part in the eight free bits would give at least 64 on each of the three outside sections. Otherwise each nonzero restriction has weight at least 128. Thus **H vanishes outside S in both cases** and it is affine on S by factoring out L.

If P₀=0 then H is zero or L. Otherwise P₀ agrees off S with the quadratic P₀+H. Again a nonzero common quadratic part would cost at least 192. Hence P₀ is affine on each outside section, and weight 128 forces it to be supported in a single section, including the possibility of S. Its restriction there is nonconstant affine, by factoring out the two affine equations of that section.

Finally when P₀ is nonzero, at most one outside section of V can be nonzero, since the quartic minimum on eight bits is 16. The common fourth part therefore vanishes and the cubic minimum 32 rules out even that section. Hence V is L times a quadratic or lower word and its weight is zero or 64 by the bound of 87. These are necessary conditions. No surviving pattern is asserted realizable.

## The next binary digit when P₀ vanishes

In this case H=0 or L. Define two further binary words

    N=(v−2+4M)/16,      N′=(Z₀+Z₁−4L−8H)/16     modulo two.

Both have degree at most four and their sum degree at most three, from the next order of the same coefficient divisibilities. Off S the N′ bit is just l/16 modulo two, since l is divisible by sixteen there and Z₀+Z₁ differs from l only by a sign. Write m for the sum of wt N and the weight of N′ outside S. The last three certificates give

    wt N≤78,       m≤94,       wt π≤20 if m≥64.

If N is nonzero it is a six-flat indicator by the quartic weight gap. N′ has at most 30 ones off S, so the same argument as for V forces N′ to vanish off S. The common fourth part of N and N′ is then divisible by both x₁ and x₂. For the six-flat indicator this fourth part is the exterior product of its four independent normals. A covector annihilates that product by exterior multiplication exactly when it belongs to the span of the normals. Thus the six-flat lies entirely in one section.

If N=0 then N′ is cubic or lower. Its restrictions to the three outside sections cannot have a nonzero common cubic part since 3·32>94. Each restriction is therefore quadratic or lower. At most one is nonzero, and its only possible positive weight below 95 is 64. In particular m is either 0 or 64, and if m=0 both slice sums are fixed modulo 32 off S.
