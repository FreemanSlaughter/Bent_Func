# The varying rank-two model at weight 560 with balanced T

**Claim.** At t=1024, w=560, the [first varying model](vary560.md) is impossible. Rank two here refers to the polar of the radical difference of J. The polar of T has rank ten.

## Four labels and two channels

Use the [balanced channel notation](bal10.md) and put

    J=B+zL,   B=1+σ₃+σ₄,   L=x₁(1+x₂+x₃),   T=q+z,   R=(−1)^q.
    e=(x₁,1+x₂+x₃),   S={L=1},   Q=pol(q)=pol(σ₂),   Q′=Q+pol(L).

Since Q′ is nonsingular, the [translation argument](boundary532.md) sets Δ_z F=L. Put D=F(x,0)+qL, the value of F at T=0. The active value is D+L. The fourth part of D is Γ(Q′) by the divided square addition law and Γ(pol L)=0. Thus D, and also D plus any cubic, have weights between 232 and 792 by the [quartic minimum](quartic10.md) applied to both signs.

Use the active and inactive X values a,i and write cⱼ=(−1)^T Zⱼ, u=a−i, v=a+i, c=c₀+c₁, l=c₀−c₁. The pointwise possibilities have

    |a|≤18, |i|≤16, |cⱼ|≤17,
    a≡2−4(D+L mod 2),  i≡4D,  cⱼ≡1+4(B+jL)   modulo eight.

Each pair (−Ru,Rc) and (v,Rl) has disjoint unnormalized Fourier spectra, with one entry of magnitude 1024 at every frequency. Use both energy identities, all channel inequalities and the occurrence of i=0 from [the balanced proof](bal10.md). Put m=⌈wt(x)/2⌉−1, q₀=m mod 2, r₀=(−1)^m and G=r₀(2m−3). The sign Rr₀ is a signed character. Consequently both |Σ Gc| and |Σ Gl| are at most 6144 by the normalized spectral absolute sum six of 2m−3. For a character χ of the labels we also use |Σ χv|≤1024 and |Σ χ(−1)^L v|≤2048. The latter multiplier has normalized spectral absolute sum two.

## Successive binary digits

The following divisions precede reduction modulo two.

    P=(v−2+4L)/8,   H=(Z₀+Z₁−4L)/8,   H₀=(l−4L)/8=H+qL.

Exactly as in the [four-section argument](boundary532.md), P,H have degree at most three and P+H at most two. Here L has an integer lift depending only on the first three coordinates. On every label section Q and Q′ restrict to the same rank-six form since the two normals are orthogonal for the inverse polar. The fourth parts of D,D+P,B,B+H₀ on the section are its divided square. Splitting off the two radical bits gives four nonsingular six-variable sections, each with weight at least eight for either sign by the [six-variable bound](../spectral/degree9.md). Hence all four weights on every label lie between 32 and 224.

The [checker](check_j2balanced.py) uses the [integer multipliers](j2balanced.json) by the local maximum rule in [the balanced proof](bal10.md). The groups are the X and Z positions separately, each of size 1024. The labels on each side have size 256 and the counts of each (e,B,G) are fixed on the Z side. First wt P≤127, so P=0. Next N=(v−2+4L)/16 has degree at most four by the slice divisibilities and wt N≤63, hence N=0. Therefore (−1)^L v≡2 modulo 32. With R′=R(−1)^L we have

    E=(a−2(−1)^(D+L))/8,   (−1)^L u≡2−8D+16E   modulo 32,

using u=2a−v. Since R′(−1)^L u=Ru, the [sparse reconstruction](bal560.md) applies to D,E with Q′, so wt E is even and at least twelve.

With this floor, H has at most 105 ones outside S. It is quadratic or lower. A nonzero common quadratic part on the three outside sections costs at least 3·64, and a nonzero affine restriction costs at least 128. Thus H=εL for a constant ε. The digit

    N′=(Z₀+Z₁−4L−8H)/16

has degree at most three since N=0 and the order-four and higher coefficients of v+Z₀+Z₁ are divisible by 32. Off S it equals l/16 modulo two. Its weight there is at most 53, so it vanishes there by the analogous alternatives 3·32 and 64.

Put B₁=B+H₀=B+L(q+ε). Then D+B₁ has degree at most two because F+J does. From c=2c₀−l we have (−1)^L c≡2−8B₁ modulo sixteen. Thus C₁=((−1)^L c−2+8B₁)/16 also has even weight at least twelve by the same sparse argument with Rc. Finally on S the sign of H₀ equals ±R, so |Σ L(−1)^H₀ f|≤1024 for f=c,l since L has normalized spectral absolute sum one.

## Reduction to two choices

Over the 2048 affine corrections to q₀, classify H₀ by the three counts of its ones where G=1,−3,5. There are thirteen triples. For nine, dropping the first energy equality and bounding Σ(u²+c²) gives strictly less than 1024². The other bounds are as follows.

| Triple | wt E at most | wt D | Extra condition |
|---|---:|---:|---|
|70,35,7|15|308–533| |
|84,38,6|14|392–551| |
|78,49,1|19|308–507|wt D≥396 if wt E≥16|
|64,64,0|29|≤559|wt D≥438 if wt E≥28|

The [reconstruction through eighteen](bal560.md) excludes the first three rows. In the last row B₁ has weight 232 since G≡1+4B modulo eight. By the [minimum classification](quartic10.md) put B₁ in the symmetric form 1+σ₃+σ₄ in new coordinates. Its fourth part determines Q′. With U=D+B₁ we have

    E = E_ref + B₁ U   modulo quartics,

where E_ref indicates weights 0,9,10. Indeed subtract the two lifts R′(1−4D) and R′(1−4B₁) modulo sixteen as in [the correlation proof](corr568.md). The reference lift uses the symmetric m above, up to signed character multiplication. Such multiplication preserves the requisite divisibilities. The terms q₀U and Γ(pol U) have degree at most four.

Apply the [twelve-point enumeration and moment ranks](r10moment464.md) to this coset. The ranks of M(2,2) and M(2,3) are unchanged by quartics and cannot exceed wt E≤28. The [checker](check_j2moments.cpp) covers 194369 polar representatives, eleven passing the first test. Trying all 2048 affine choices on each leaves the following four pairs in the encoding of that enumeration.

| Polar mask | Affine index | Second rank | wt D |
|---:|---:|---:|---:|
|0|0|12|232|
|0|1024|12|792|
|17592186044415|255|28|328|
|17592186044415|1279|28|696|

The weight bounds leave only D=B₁. Return to the original coordinates. The last triple gives only H₀=Lq₀ and H₀=L(q₀+x₁+x₂), by enumerating the restrictions. A shear z ↦ z+ℓ(x) for an affine ℓ vanishing on S does not change J, D or the active and inactive X values. It permutes c₀,c₁ off S and preserves H₀. Thus q can be taken to be q₀ or q₀+x₁+x₂ respectively, up to a constant ε. The constant only changes the common sign of the R factors in the spectral tests.

## Averaging on seven coordinates

For either choice the coefficients in orders at least five of R′(1−4D) divided by eight, modulo two, determine E modulo quartics. The checker recovers the unique candidate of weight at most 28 by majority on parallel coordinate flats in descending orders from four to zero. At each step there are at least 64 flats, with at most 28 corrupted parities. The result has weight twelve in both cases.

Permuting the last seven coordinates preserves the prescribed words, including E by uniqueness. Average the local state indicators over this group, separately on X and Z. This preserves linear sums of local energies. For each dual orbit the checker uses all four signs in each of

    |hat(Ru)|+|hat(Rc)|≤1024,   |hat(v)|+|hat(Rl)|≤1024.

These convex constraints hold for the averages. A transform is evaluated by transforming the orbit indicators and multiplying by their local averages. There are 64 orbits indexed by the first three bits and the remaining weight. In each orbit on each side the state fractions sum to one. Dropping the two energy equalities and applying the final integer multipliers gives in **each** case

    Σ(u²+c²+v²+l²) ≤ 2081360 < 2097152 = 2·1024².

This excludes the first varying model for balanced T. The second model and both biased values of t require separate arguments.
