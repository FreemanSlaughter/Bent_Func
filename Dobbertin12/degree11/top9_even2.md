# Even types at 912, continued

Work in progress. Not refereed. Proved here, with exact checks: a lemma on rank four, the exclusion of c=100 for the type k=2, p=768, D=408 at w=912, the exclusion of c=96 whenever g=x−2v vanishes off the odd quadric, and for k=0 the exclusion of c=80 with z₁≤15. Still open: c=96 with g nonzero somewhere off the quadric, and c=80 with z₁≥16.

Notation is that of [upper712.md](upper712.md) and [top9_even912.md](top9_even912.md). The type in question has rank Ξ=4, p=768, D=408 and c in {96, 100}, with e=3c+4z₁ and wt v=m=1024+D/2=1228.

## A lemma on rank four

**Lemma.** If Ξ has rank four and V=im Ξ, then A vanishes on V×V×V.

*Proof.* Work in the squarefree algebra of [top9_even920.md](top9_even920.md#the-lemma), with Pₐ=iₐA, ℓ_{ab}=iₐi_bA and the contraction rule i_w(A^[k])=(i_wA)A^[k−1]. Choose a basis adapted to V, so that Ξ=ε₁ε₂+ε₃ε₄ and the dual coordinates e₅,…,e₁₁ span the annihilator of V. By the duality, A^[3]=ΩE with Ω=e₁e₂+e₃e₄ and E=e₅⋯e₁₁. Vectors of V kill E, so for a,b in V

    iₐA^[3] = (iₐΩ)E,     iₐi_bA^[3] = Ω(a,b)E,

and every triple contraction by V vanishes. Here Ω is nondegenerate on V. Expanding with the rule and the derivation property gives, for all vectors a,b,c,

    iₐi_bA^[3] = ℓ_{ab}A^[2] + PₐP_bA,
    iₐi_bi_cA^[3] = A(a,b,c)A^[2] + (ℓ_{bc}Pₐ + ℓ_{ac}P_b + ℓ_{ab}P_c)A + PₐP_bP_c.

Suppose a,b,c in V with A(a,b,c)=1. The second identity then expresses A^[2]. Multiply it by Pₐ. Since Pₐ²=0 and PₐA^[2]=iₐA^[3], the first identity gives

    (iₐΩ)E = Ω(a,b)ℓ_{ac}E + Ω(a,c)ℓ_{ab}E.

A covector λ has λE=0 exactly when it vanishes on V. Hence iₐΩ and Ω(a,b)ℓ_{ac}+Ω(a,c)ℓ_{ab} agree on V, and the same holds for b and c by symmetry. Complete a,b,c to a basis of V by a vector d. Replacing d by d+A(b,c,d)a+A(a,c,d)b+A(a,b,d)c we may assume A(a,b,d)=A(a,c,d)=A(b,c,d)=0. Evaluating the three agreements at d gives Ω(a,d)=Ω(b,d)=Ω(c,d)=0, so d is in the radical of Ω on V, a contradiction. ∎

Consequently q is quadratic on every coset t+V. Its polar form B(t) on V is affine in t modulo V, since the cubic part contributes Σₖ tₖ·(i_{εₖ}A)|_V over the coordinates tₖ off V.

## The slack and the fibres

For p=768 the pointwise slack of the ordinary even inequality is exactly

    x²+4|v|−(x mod 2)−4xv = g² − [x odd],     g=x−2v,

since v²=|v|. Here g is odd exactly on the odd set Ω of x, a union of six cosets of R=V^⊥, and its transform is hat g=8y with y=r(4G−1), as in [top9_even912.md](top9_even912.md#the-rank-four-type-at-912-is-nearly-tight). The six cosets form a set Ω̄ of characters of V. It is the support of a quadratic function with nondegenerate polar form on F/R≅F₂⁴, since p=768 is not 1024. The total slack is 48−16z₁ for c=96 and 0 for c=100.

For a coset F=t+V and a character β of V put R_F(β)=Σ_{h∈V} r(t+h)(−1)^{β·h} and define Y_F(β) from y likewise. These depend on t only through a common sign. Projection and Parseval along V, as in [upper712.md](upper712.md#even-spectrum-with-512-odd-quotients), give for every β, with sums over the 128 cosets on the left and over the coset β of R on the right,

    Σ R_F(β)² = 8Σ x²,     Σ Y_F(β)² = 512Σ g²,     Σ R_F(β)Y_F(β) = 64Σ xg.

In particular, if g vanishes on a coset of R outside Ω, then Y_F(β)=0 for the corresponding β and every F. We say a fibre is **in the span** if y on it is a combination of the six characters of Ω̄.

## Fibres in the span

The [checker](check_top9_even2.py) enumerates the functions y on F₂⁴ with values r(4G−1), G in 0..4, in the span of six characters, by choosing six points on which the span is determined. There are 448 possible sets Ω̄, in two orbits under GL(4,2) that are exchanged by translations. Translating Ω̄ corresponds to multiplying y and r by a character, which keeps |y| and hence G. So two representatives suffice, and both give the same statistics. We find:

* With G≠2 there are 2112 patterns. On each, r is affine or bent, and ΣG−c' ≡ 0 modulo 8, where c' counts the odd G. Bent patterns have c' in {1, 5}, and affine ones concentrated off Ω̄ have c'=4.
* With G=2 allowed there are 23340 patterns. The number z₁' of entries G=2 is never 2 or 3, and it is 1 only with ΣG−c' ≡ 2 modulo 8.

As a control, for a six-set that is not a quadric support the congruence fails on 1536 of 8320 patterns.

## A global congruence

Summing ry=4G−1 over the time domain and using Walsh inversion,

    4ΣG − 2048 = Σ ry = 4Σ xg = 4(4096 − 2(128+4D+e)).

Thus ΣG = 4352−8D−2e, and since e=3c+4z₁,

    ΣG − c ≡ c  (mod 8).

This holds for every even spectrum.

**c=100.** The slack vanishes, so z₁=0, g vanishes off Ω and every fibre is in the span with G≠2. The fibre congruences add up to ΣG−c ≡ 0, while c ≡ 4 modulo 8. Thus **c=100 is excluded**.

**c=96 with z₁=3.** Again the slack vanishes. The three entries G=2 lie in three fibres with z₁'=1, since no fibre in the span has z₁' equal to 2 or 3. The residues add to 6 modulo 8, but c ≡ 0. Excluded.

**c=96 with z₁ in {1, 2} and g=0 off Ω.** The same count gives 2z₁ ≢ 0 modulo 8. Excluded.

## c=96 with z₁=0 and g=0 off Ω

Every fibre is in the span, hence bent or affine. Write N₄ for the number of bent fibres. By the lemma B(t) is an affine map from the 128 cosets to the alternating forms on V, and it takes no value of rank two. If the value 0 is taken, the image is a linear space whose nonzero members are nondegenerate. Such spaces have dimension at most two (checked over all 64 forms), so N₄ is 0, 64, 96 or 128.

Off Ω we have x=2v, so the r-energy off Ω̄ is

    Σ_F Σ_{β∉Ω̄} R_F(β)² = 32Σ_{a∉Ω}|v| ≥ 32(1228−768) = 14720.

On every pattern this energy is at most 64c'+96[bent], so 14720≤64·96+96N₄ and N₄≥90. If N₄=128 then c≥128. If N₄=96 then c=96 forces c'=1 on the bent fibres and c'=0 on the 32 affine ones. The checker shows that the affine patterns with c'=0 are of three kinds, with Y_F²=256, 57600 or 12544 at the concentration character (the last with 16384 at one other character of Ω̄), while the bent ones have Y_F²=64 at all six. The coset slack s_β is a multiple of eight. Reducing the identity for ΣY_F(β)² modulo 4096 shows that the number of affine fibres concentrated at β is 8 modulo 16. Six characters would need 48 of the 32 affine fibres. This excludes the case.

## What remains at rank four

Only **c=96 with z₁≤2 and g≠0 at some a∉Ω** is left. There every such position costs at least four in slack, so there are at most twelve of them, and the fibres through the corresponding characters leave the span. Two facts proved above constrain this case and are not yet exploited.

* For each character β, the residue of Y_F(β) modulo 8 does not depend on F, since g has constant parity on each coset of R. As Y_F ≡ −R_F+4c' modulo 8 and r is quadratic on each fibre, this residue is a constant ε for all β, bent fibres have c' ≡ 1+ε/4 and the others c' ≡ ε/4 modulo 2. If ε=4, every coset of R outside Ω contains an odd number of entries g ≡ 2 modulo 4, which costs at least 40.
* The number of bent fibres is the weight of a quadratic function on the 128 cosets, so it lies in {0, 32, 48, 56, 64, 72, 80, 96, 128}.

## The pairs with c=80 for k=0

Take k=0 and p=0 at 912, where [top9_even912.md](top9_even912.md) leaves 18 pairs (D,c). We exclude c=80 whenever z₁≤15. This removes the pairs (412,80) and (408,80) and leaves (404,80) only with z₁=16 and (400,80) only with 16≤z₁≤20.

The argument is the one that [finishes 928](upper712.md#the-two-defects), with Ẑ in place of a single occurrence. Write Z₁ for the set of occurrences of Y₁=r, so z₁=|Z₁|, and F for the transform of the indicator of C. Three facts from [upper712.md](upper712.md) are used, none of which depends on w.

* An empty nine-flat with fewer than eight occurrences costs at least 128 in the slack 960−2D−e/2. Here the slack is at most 40−2z₁, since D≥400 and c=80. So every empty nine-flat contains at least eight occurrences.
* A hyperplane with at most 38 points of C contains an empty nine-flat, by the extension to 38 points.
* Hyperplane weights of C are even.

Hence a side of a hyperplane with at most seven occurrences carries at least 40 points of C. Let a≠0 and write Ẑ(a)=z⁰−z¹ for the numbers of occurrences on the two sides. If Ẑ(a)>0 and z₁≤15, then z¹≤7, so the side a·x=1 carries at least 40 points and F(a)≤0. Symmetrically F(a)≥0 when Ẑ(a)<0, and F(a)=0 when Ẑ(a)=0. So F(a)Ẑ(a)≤0 for all a≠0, with F(a)=0 where Ẑ(a)=0. Since C and Z₁ are disjoint, inversion gives

    Σ_{a≠0} F(a)Ẑ(a) = −F(0)Ẑ(0) = −80z₁.

Therefore Σ_{a≠0}|F(a)| ≤ 80z₁, and since |F(a)|≤80,

    2048·80 − 80² = Σ_{a≠0} F(a)² ≤ 80·80z₁,

which fails for z₁≤24. For larger z₁ the argument breaks at hyperplanes with at least eight occurrences on each side.

## Verification

Run `python3 -B check_top9_even2.py` with assertions enabled, or `bash verify_top9_even2.sh` to compare with the [transcript](top9_even2_checks.txt). It takes about eight seconds and imports nothing from the repository.

* Part A tests the two contraction identities on random dense forms and the lemma on 880 random cubics of rank four. As a control, a random four-space carries a nonzero restriction of A in 814 of them.
* Part B lists the 448 six-point supports and their two orbits.
* Part C enumerates the fibre patterns for both representatives and checks every statement of the section on fibres, directly on each pattern.
* Parts D and E do the arithmetic of the sections on the rank-four type. The anisotropy bound is checked over all pairs and triples of nondegenerate forms. As a control, if the coset slack could be 4 modulo 8, fewer than eight affine fibres per character would be possible.
* Part F checks the arithmetic for c=80 over all D and z₁ and lists what is left. As a control, the final comparison does not exclude z₁=25.
