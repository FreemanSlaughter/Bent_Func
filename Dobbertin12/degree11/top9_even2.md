# Even types at 912, continued

Work in progress. Not refereed. Proved here, with exact checks: a lemma on rank four, the **exclusion of the type k=2, p=768, D=408 at w=912** (both c=100 and c=96), and for k=0 the exclusion of c=80 with z₁≤15. Still open in this note: c=80 with z₁≥16 for k=0, and the other even types listed at the end.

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

## A residue modulo eight

Now let g be nonzero somewhere off Ω. Every such position costs at least four in slack, so there are at most twelve of them.

**Lemma.** The residue of Y_F(β) modulo 8 is the same number ε in {0, 4} for all fibres F and all characters β.

*Proof.* Up to sign, Y_F(β)=2Σ g(a)(−1)^{a·t} over the coset β of R, for a representative t of F. The terms have a common parity on each coset, and changing the sign of an even number of odd terms, or of any even term, changes the sum by a multiple of 4. For every t the functional a↦a·t is constant or balanced on the coset, so the number of sign changes is even. Hence Y_F(β) ≡ 2Σ_{a∈β} g(a) modulo 8, independent of F. On the other hand y=r(4G−1) gives Y_F=4U_F−R_F with U_F the transform of rG on the fibre, and U_F(β) ≡ c' modulo 2. So Y_F(β) ≡ 4c'−R_F(β) modulo 8. Since r is quadratic on the fibre, R_F(β) ≡ 4 modulo 8 for all β if the fibre is bent and ≡ 0 for all β otherwise. So the residue is also independent of β. ∎

In particular bent fibres have c' ≡ 1+ε/4 and the other fibres c' ≡ ε/4 modulo 2. Fibres in the span have ε=0. Fibres of rank two are never in the span, since patterns in the span are bent or affine.

## The case ε=4

Let ε=4. Then every coset of R outside Ω carries an odd number of entries g ≡ 2 modulo 4. This costs at least 40 of the slack 48−16z₁, so z₁=0, and off Ω the values of g are 0 and ±2. Either each of the ten cosets carries one entry ±2, and then one entry of g on Ω is ±3, or one coset carries three and the others one. A single entry ±2 in the coset β gives |Y_F(β)|=4 on every fibre. Three entries give |Y_F(β)| in {4, 12}. So every fibre has Y_F=±4 at the ten characters off Ω̄, except possibly for one value ±12, and Y_F ≡ 4 modulo 8 on Ω̄.

The checker lists all fibre patterns with values in A0 and such a spectrum off Ω̄. The 120 linear maps fixing Ω̄, the translations of V and the change of sign act on the spectra with 12 orbits, and the patterns number 5479552 in all. This agrees with a direct enumeration without symmetry in scratch. Then it checks an exact integer combination of the aggregated identities of the section on fibres, summed over Ω̄ and over its complement, together with #Ω=768, Σ|v|=1228 and Σxv−e=1760. In the combination every fibre term is nonnegative on every pattern, and every point term is nonnegative on every pair (x,v) with (x−2v)²−[x odd]≤48. The total is −1414103040. Thus **ε=4 is excluded**. The combination does not use c.

## The case ε=0

Now ε=0, so every value Y_F(β) is divisible by eight. We show that **c=96 is impossible**. The proof is a finite computation with exact certificates, in the checker [check_top9_even2_eps0.py](check_top9_even2_eps0.py).

**Coordinates.** Fix a complement C of V. The complement C^⊥ of R=V^⊥ picks one frequency in each coset β of R, so every frequency is a=(ρ,β) with ρ∈R. For a fibre with representative t∈C we get a·t=ρ·t, hence

    R_F(β) = (1/4)·Σ_{a∈β} x(a)(−1)^{ρ·t},   Y_F(β) = 2·Σ_{a∈β} g(a)(−1)^{ρ·t}.

Another complement translates the coordinates ρ on the coset β by L(β), for a linear map L from V^* to R, and multiplies each fibre spectrum by a character of V. Fibre types are taken up to these characters, so such translations are free.

**Points off Ω.** Off Ω the word x is even, so g is even. Put h=g/2. The slack identity gives Σ_{a∉Ω} g² + Σ_{a∈Ω}(g²−1) = 48−16z₁, so Σh² ≤ 12−4z₁. Since Y_F(β)≡0 modulo 8, every coset off Ω̄ carries an even number of odd values of h. For β off Ω̄ we have Y_F(β)=4·W_β(t), where W_β is the Walsh transform of h on the coset β, a function of seven bits. The ℓ¹-norm of the ten off values of a fibre is at most 4Σ|h|≤48.

**Fibre types.** The vectors in (8ℤ)^10 with ℓ¹-norm at most 48 fall into 158 orbits under the stabilizer of Ω̄, the characters of V, and sign. For each orbit the checker lists all fibre words y with values r(4G−1), G≠2, and the given ten off values, leaving the six values on Ω̄ free. For z₁≥1 it also allows G=2, with ℓ¹-norm at most 32. The counts in the span, 2112 and 23340, agree with Part C of the first checker. Each word is reduced to its aggregates: the sums of R², Y² and RY on Ω̄ and off it, c', e', and the number of entries G=2.

**Linear programs.** The unknowns are the numbers of fibres in each aggregate class and the numbers of spectral positions in each state (x,v). The rows are the fibre counts, c=96, z₁, the point counts, the slack budget on Ω, the six aggregated energy identities of [the fibres](#the-slack-and-the-fibres), wt v=1228, and Σxv=1760+e. A certificate is a vector y that makes every column nonnegative and the right side negative. The file stores only the multipliers of the global rows. The checker recomputes those of the count rows as exact minima over their columns.

**Step 1. All off values at most 24.** For every vector of counts of |g| in {2, 4, 6} allowed by the budget and the parity, and z₁ in {0, 1, 2}, the program with a free distribution of fibre types whose entries are at most 24 is infeasible. This takes 28 certificates. It settles z₁=2, since there Σ|h|≤Σh²≤4.

**Step 2. A big coset.** Otherwise some |Y_F(β₁)|≥32, so |W_{β₁}(t)|≥8 for some t. A translation of time and the complement f↦f+1 move a largest value to t=0 with W_{β₁}(0)=Σh≥8. Then Σ_{β₁}h²≥8, and the weights on β₁ form one of ten multisets: eight, ten or twelve values ±1, one value 2 with six or eight values ±1, or two values 2 with four values 1. The checker enumerates the point sets up to affine equivalence, confirms completeness by counting orbits with their stabilizers, and lists the histograms of |Y_·(β₁)|. For z₁=1 the budget allows only eight values 1 and no other point. Its twelve histograms are excluded by three certificates.

**Step 3. The other points.** For z₁=0 the rest of the budget is 0, 2 or 4 units. It holds nothing, a pair ±1 in a second coset, four values ±1 in one coset, two pairs in two cosets, or one value ±2. The columns of these cosets have four possible histograms. A program fixes the histogram of each column and leaves their joint distribution free. Running over the two orbits of a second coset and the orbits of a third, 42 certificates cover all 733 cases except 28. These are the three-flat with four extra points, two cores close to a three-flat with a pair, and twelve histograms of a single coset.

**Step 4. A moment identity.** Let U be a subspace of R and P=U^⊥ in C. The formulas above give

    Σ_{t∈P} R_F(β)·Y_F(β) = (|P|/2)·Σ_C X_C·G_C,

where C runs over the cosets of U in β and X_C, G_C are the sums of x and g over C. Summing over β off Ω̄ gives an identity for the off part of Σ RY over the fibres in P. If g=2 on a flat C then X_C≤4|C|, since x=g+2v. For a three-flat this bounds the average of R_F(β₁) over its sixteen fibres by 8, while the relaxed programs put 16 there. These identities settle the 28 cases.

* For the three-flat with four extra points, one extra point in each coset is moved to ρ=0, and the stabilizer of the flat moves the configuration into span(e₁,…,e₆). Over all placements there are 164 joint histograms. Two certificates cover them, and 20 of them need the identity.
* The other cases are 7063 explicit configurations. They use the identity for the flat where the big coset aligns, or for all flats of dimension two and three on which g is constant. Twenty certificates cover them.

Hence c=96 is impossible. With c=100 this **excludes the type k=2, p=768, D=408 at w=912**.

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

Run `python3 -B check_top9_even2.py` with assertions enabled, or `bash verify_top9_even2.sh` to compare with the [transcript](top9_even2_checks.txt). It takes about fifteen seconds and imports nothing from the repository.

* Part A tests the two contraction identities on random dense forms and the lemma on 880 random cubics of rank four. As a control, a random four-space carries a nonzero restriction of A in 814 of them.
* Part B lists the 448 six-point supports and their two orbits.
* Part C enumerates the fibre patterns for both representatives and checks every statement of the section on fibres, directly on each pattern.
* Parts D and E do the arithmetic of the sections on the rank-four type. The anisotropy bound is checked over all pairs and triples of nondegenerate forms. As a control, if the coset slack could be 4 modulo 8, fewer than eight affine fibres per character would be possible.
* Part F checks the arithmetic for c=80 over all D and z₁ and lists what is left. As a control, the final comparison does not exclude z₁=25.
* Part G lists the patterns for ε=4, cross-checks the symmetry reduction on random spectra, and checks the certificate on all patterns and point states. As controls, the fibre inequality fails on some patterns in the span, which have ε=0, and it fails on some pattern for ε=4 when one multiplier is lowered by one.
