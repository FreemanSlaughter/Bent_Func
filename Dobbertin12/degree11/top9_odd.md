# Odd spectra from the top: the second projection with exceptions

Work in progress. Not refereed. Proved here, with exact certificates checked in exact arithmetic: the fibre identity for every k, the residue lemma at k=3, **w≤888 for k=5**, the bound L1≥10 for k=4 at w=904, and two partial exclusions for k=3 at 912. Scratch: the floating-point programs for the classes that remain open at k=3, listed at the end.

Notation is that of [upper712.md](upper712.md#odd-spectrum-localizing-both-correlations). The spectrum of r is 16 modulo 32, h=hat r/16, χ is the quadratic sign congruent to h modulo four, Ξ is its polar form of rank 2k, R=2^k, s=r·hat χ·R/2048, t=hχ, j=vχ, ρ=rY₁, c=#{ρ=−3 or 5}, D=2 wt v−2048. As in [upper712.md](upper712.md) we use D≥1+7w/16+3b/4 with b≥2k+2, four divides D, and c≡2 modulo four by the [first congruence](differences712.md).

## Results

| k | previous bound on w | new |
|---:|---:|---|
| 3 | 912 | at 912: the class with all T'≡0 mod 32 is impossible (also at 904), and the class (c) needs L1≥7. Open otherwise |
| 4 | 904 | at 904: L1≥10 when c=98, and L1≥18 when c=102 |
| 5 | 896 | **888** |

Here T' is a fibre sum along the radical of Ξ and L1 is the size of the exception set on the Walsh support of χ, both defined below. With k=5 at 888 the odd spectra with w>888 have k=3 or k=4.

## The fibre identity

Let U=rad Ξ, of dimension 11−2k, and V=U^⊥=im Ξ. The transform hat χ has absolute value 2^(11−k) on a coset W=a₀+V and vanishes elsewhere. Put σ=hat χ/2^(11−k) on W, so that s=rσ on W and s=0 off W. For a function f on the frequencies and a time point y write

    RT_W(f)(y) = Σ_{a∈W} f(a)(−1)^{a·y},     T'(y) = Σ_{z∈U} t(y+z),     J'(y) = Σ_{z∈U} j(y+z).

On W define x=(Y₁−r+8σ)/4=r(ρ−1+8s)/4 and X=RT_W(x). The ten states (ρ,s) with s≠0 give

    |x| = 0 on (−7,1),(9,−1),   1 on (−3,1),(5,−1),   2 on (1,±1),   3 on (−3,−1),(5,1),   4 on (−7,−1),(9,1).

Thus x is an integer. Put L1=Σ_W|x|, so that |X|≤L1.

**Lemma 1.** On every coset y+U,

    T' = 2^(7−2k) χ(y) RT_W(r)(y),     J' = 2^(2−2k) χ(y) RT_W(Y₁)(y),
    2^(10−k) + 32J' − T' = 2^(9−2k) χ(y) X(y).

Summed over the 4^k cosets, ΣT'²=16384, ΣT'J'=2^(9−2k)Σ_Wρ and ΣJ'²=2^(4−2k)Σ_Wρ². Moreover |T'|≤128.

*Proof.* Write χ=χ₀(−1)^ξ. For z in U the polar term vanishes, so ξ(y+z)=ξ(y)+ξ(z), and ξ is linear on U. Substituting y+z for y in hat χ shows that the support of hat χ is the coset of V on which a·z=ξ(z) for all z in U. Hence χ(y+z)=χ(y)(−1)^{a₀·z}. Summing the character over U,

    Σ_{z∈U} hat r(y+z)(−1)^{a₀·z} = 2^(11−2k) RT_W(r)(y),

and likewise Σ_{z∈U} v(y+z)(−1)^{a₀·z} = 2^(−2k) RT_W(hat v)(y) by Walsh inversion of v, with hat v=4Y₁. This gives the first two formulas. Walsh inversion of χ gives RT_W(σ)=2^kχ. Substituting Y₁=r−8σ+4x into the formula for J' and using the one for T' gives the identity. Parseval on the 2k-dimensional flat W gives the three sums, and |RT_W(r)|≤4^k gives |T'|≤128. ∎

At k=3 the identity reads 128+32J'−T'=8χX. At k=4 it reads 64+32J'−T'=2χX. Each T' at k=4 is a sum of eight values t≡1 modulo 4, so X is even, and L1 is even since X≡L1 modulo two.

## The residue lemma at k=3

Let C∩W be the positions of W with ρ in {−3,5}, where x is odd, e_C its size and β the sum of its points. Let e_Z count the positions of W with ρ=1.

**Lemma 2.** At k=3 we have T'≡−8χX modulo 32 and

    X(y) ≡ 2e_Z + Σ_{a∈C∩W} x(a) + 2β·y   (mod 4).

Hence exactly one of the following holds.

* (a) T'≡0 modulo 32 on all 64 fibres.
* (b) T'≡16 modulo 32 on all 64 fibres. This needs e_Z odd, or e_C≥4 with β=0.
* (c) T'≡0 on 32 fibres and T'≡16 on the other 32. Here e_C is even and β≠0, so e_C≥2.
* (d) e_C is odd, and T'≡8 modulo 32 on 28 or 36 fibres and T'≡24 on the others.

*Proof.* The first congruence is Lemma 1 modulo 32. Modulo four a term x(a)(−1)^{a·y} is 0 for |x|=4, 2 for |x|=2, and x(a)−2(a·y) for odd x. If e_C is even then β lies in V, so β·y is a linear function on the 64 cosets, zero exactly when β=0. Two distinct points have a nonzero sum, which explains e_C≥4 in (b). If e_C is odd then X is odd and T'≡8 or 24 according to the sign χ(y)(−1)^{β·y} up to a global sign. This sign is a quadratic function of full rank six on the quotient by U, since β lies in W. A bent function on six bits takes one value 28 times and the other 36 times. ∎

## The certificates

For each case below we solve the linear program in the frequency states (ρ,s), 15 of them, and the fibre multisets of 2^(11−2k) spectral states (t,j), with t≡1 modulo 4, |t|≤127, j in {−1,0,1}. This domain is complete since |h|≤128 and h is odd. The rows are the first comparison identities of [upper712.md](upper712.md), Σ|s|=R², Lemma 1 summed, c fixed, and the class counts of Lemma 2. A case with L1 in [λ₀,λ₁] adds Σ_W|x|≥λ₀ on the frequency side and |2^(10−k)+32J'−T'|≤2^(9−2k)λ₁ on each fibre. Class (c) also adds e_C≥2.

A certificate consists of multipliers a for the ten equality rows and z≥0 for the three inequality rows, with common denominator Q=2^24. The checker computes the largest frequency value over the 15 states in rational arithmetic. It computes the largest fibre value over all multisets by an exact integer dynamic program over the sums (Σt, Σj), and then maximizes over the admissible (T',J') of each class. It then forms the bound D+a_c c≤K. Every certificate has a_c>0, so a bound at c extends to all larger c.

| name | case | bound from the certificate |
|---|---|---|
| k3a | k=3, class (a), any L1 | D+0.85714c≤481.8523, so D≤401.28 at c≥94 |
| k3c6 | k=3, class (c), L1≤6 | D+0.83422c≤486.1642, so D≤407.75 at c≥94 |
| k4c98L4 | k=4, L1≤4 | D+0.81723c≤477.2676, so D≤397.18 at c≥98 |
| k4c98L8 | k=4, 5≤L1≤8 | D+0.83813c≤485.4901, so D≤403.35 at c≥98 |
| k4c102L16 | k=4, L1≤16 | D+0.82561c≤487.6094, so D≤403.40 at c≥102 |
| k5c98 | k=5, no coupling | D+0.83721c≤482.2507, so D≤400.20 at c≥98 |

The exact values are in [top9_odd_certs.json](top9_odd_certs.json). The multipliers were found by column generation in floating point and rounded. Only the exact recomputation is used.

## Consequences

**k=5.** By [upper712.md](upper712.md) c≥96, hence c≥98. The certificate k5c98 gives D≤400 since four divides D. At w=896 we need D≥1+392+9, so D≥404. Thus **w≤888** for k=5. The second projection alone does this. The fibres here are pairs along a radical line.

**k=4.** At w=904 we need D=404, and the bound 16379D+13332c≤7978752 of [upper712.md](upper712.md#a-stronger-odd-bound-at-rank-eight) leaves c in {98, 102}. The certificates exclude L1≤8 for c=98 and L1≤16 for c=102. Since L1 is even, w=904 at k=4 needs **L1≥10 when c=98 and L1≥18 when c=102**.

**k=3.** At w=912 we have D=408 and c=94. The certificate k3a gives D≤400 in class (a), so class (a) is impossible at 912 and at 904. The certificate k3c6 excludes class (c) with L1≤6 at 912. In the first comparison of [upper712.md](upper712.md) each position of W costs at least 512|x| in slack, and the total slack at w=912 is 15872, so L1≤31 there.

## What remains at k=3 (scratch)

These values come from floating-point linear programs and are not certified. They are the maxima of D at c=94 with the classes of Lemma 2 and L1 in the given range. Class (a) gives 401.28 for every L1, as certified above.

| class | L1≤6 | 7 to 12 | 13 to 20 | 21 to 40 |
|---|---:|---:|---:|---:|
| (b) with e_Z odd | 409.79 | 409.29 | 408.70 | 407.90 |
| (b) with e_C≥4 | 410.68 | 410.39 | 409.79 | 408.99 |
| (c) | 407.74 | 410.39 | 409.79 | 408.99 |
| (d), 28 fibres ≡8 | 410.46 | 410.39 | 409.79 | 408.99 |
| (d), 36 fibres ≡8 | 410.60 | 410.39 | 409.79 | 408.99 |

From L1=7 on, each value is 411.08 minus the least price in the first comparison of an exception set of that size, that is 512 per unit of |x| and 6656 for a position with ρ=1, divided by 5152. So the fibres add nothing there. In class (b) with e_Z odd the optimum at L1≤6 pays exactly the price 6656 of one position with ρ=1 on W. All its fibres consist of the free spectral states (t,j) in {(−3,−1),(1,0),(1,1),(5,1)} of the k=3 certificate, and they satisfy every identity above. An argument based only on fibre sums along the radical of Ξ therefore cannot close 912 at k=3.

The following gave no gain, all in floating point.

* The second projection at k=3 without the exception coupling gives 411.04, against 411.08 from the first comparison. Fibres along subspaces of the radical give 411.08.
* Rows for the even half Y₀: ΣY₀Y₁=0, ΣY₀r=4Σuh, ΣY₀rs=(R/4)Σuχ, ΣY₀²=128 wt u and wt T=w. The first comparison with these rows has the same optimum at every k tested, 0 through 5.
* Branching on Σ_W s, which is 64 minus twice the weight of a cubic on a six-flat, gives 409.14 and 409.07 in class (b) with e_Z odd.
* The [rank-four lemma](top9_even2.md#a-lemma-on-rank-four) does not extend to rank six. In a random sample, A restricted to V=im Ξ was nonzero for 66 of 150 cubics with rank Ξ six, and its divided square was nonzero for 2 of 950. The parity of e_C equals that divided square, because C has degree at most six with sixth part A^[2], so the top coefficient of C on the six-flat W is A^[2] evaluated on V. Thus class (d) is not excluded by algebra alone. The contraction of A by the two-vector Ξ vanishes for every cubic, since (i_cA)A^[3]=i_c A^[4]=0, so it gives nothing.

What the programs lack is information on the other 31 cosets of V. For each coset the sum over fibres of the squared Fourier coefficient of t along U is 16384, equivalently the autocorrelation of t vanishes on U∖{0}. This is not a function of the fibre multisets. The cubic part of q on W, which is the same on all 32 cosets, is the other missing ingredient.

## Verification

Run `python3 -B check_top9_odd.py` in this directory to reproduce the [transcript](top9_odd_checks.txt). It takes about six seconds and imports nothing from the repository.

* Part A finds random cubics of rank 2k=6, 8 and 10 with odd spectrum and checks every formula of Lemma 1, and the three sums, in exact integers for two random ternary words v each.
* Part B draws 3000 random integer functions x on W for a cubic of rank six, with up to twelve nonzero values in ±1,…,±4, and checks the congruence of Lemma 2 and its class patterns. All five patterns occur.
* Part C compares the fibre dynamic program with brute force for one, two and three entries and confirms that every cell is reachable for 2, 8 and 32 entries.
* Part D recomputes each certificate exactly, compares it with the stored value and the claimed bound, and checks a_c>0. Controls: a tampered multiplier changes the certified value, the multipliers of k3a without the class restriction give only D≤429.76, those of k4c98L8 without the coupling give D≤3848.09, and those of k5c98 without the three fibre rows give D≤622.46.
* Part E recomputes the least admissible D for each weight and k, the total slack 15872 at 912, and the price 512 per unit of |x|. As a control, 513 per unit fails.
