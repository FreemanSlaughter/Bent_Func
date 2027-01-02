# Odd spectra at the top: empty nine-flats and c=94

Work in progress. Not refereed. Proved here, with exact checks: at the top weights an affine nine-flat disjoint from C costs more than the available slack, so C meets every nine-flat. This excludes c=94 for k=3 when D≥404 and for k=2 when D≥384, and c=102 for k=3 at 904. Hence **k=3 at 912 and k=2 at 880 are impossible**, and every odd spectrum has w≤904. Left open: c=98 with D=404 for k=3 at 904, and c=98 with D=388 for k=2 at 872. Scratch: the last section.

Notation is that of [top9_odd.md](top9_odd.md) and [upper712.md](upper712.md#odd-spectrum-localizing-both-correlations). The spectrum of r is 16 modulo 32, h=hat r/16, χ is the quadratic sign congruent to h modulo four, Ξ is its polar form of rank 2k, U=rad Ξ, V=U^⊥ and W=a₀+V is the Walsh support of χ. Further t=hχ, j=vχ, ρ=rY₁, C is the set of frequencies with ρ in {−3,5}, c=|C|, D=2 wt v−2048, and z₁ counts the frequencies with ρ=1. The functions h, χ and v live on time points, and r, Y₁ and C on frequencies. A normal is a nonzero time point n, and F(n)=Σ_{a∈C}(−1)^{a·n}.

## Results

| k | top before | new |
|---:|---|---|
| 3 | 912, with D=408 and c=94 | 912 excluded. At 904 only D=404, c=98 is left |
| 2 | 880, with D=392 and c=94 | 880 excluded. At 872 only D=388, c=98 is left |

More generally c=94 is impossible at k=3 whenever D≥404, and at k=2 whenever D≥384. With w≤904 for k=4 from [upper712.md](upper712.md#a-stronger-odd-bound-at-rank-eight) and w≤888 for k=5 from [top9_odd.md](top9_odd.md), every odd spectrum has **w≤904**.

## The slack of the first comparison

The first comparison of [upper712.md](upper712.md#odd-spectrum-localizing-both-correlations) is a pointwise inequality on each of the 15 frequency states (ρ,s) and on each of the 192 spectral states (t,j), with t≡1 modulo 4, |t|≤127 and j in {−1,0,1}. Its rows for k=3 and k=2, multiplied by 32 and 16, read

    5152D + 4224c ≤ 2514944,     112D + 96c ≤ 52992.

In these units every state has a nonnegative integer slack, and the slacks of the 2048 frequencies and the 2048 time points add up to exactly

    Λ = 2514944 − 5152D − 4224c,   respectively   Λ = 52992 − 112D − 96c.

We call Λ the total slack. At k=3 the spectral slack is

    4(t−1)(29t+31),   116(t−1)(t−5),   4(t+3)(29t+91)

for j=0, 1 and −1. The free spectral states, those with slack zero, are (1,0), (1,1), (5,1) and (−3,−1) at k=3, and at k=2 also (−3,0) and (−7,−1). So a free state has |t|≤5 at k=3 and |t|≤7 at k=2. A frequency with ρ=1 costs at least 5632 at k=3 and 128 at k=2. The [checker](check_top9_odd2.py) recomputes all of this from the rows of upper712.md over the full domains.

## Nine-flats

Let Q be an affine nine-flat of frequencies, Q={a : a·n₁=ε₁, a·n₂=ε₂} for independent normals n₁,n₂. Put N=⟨n₁,n₂⟩ and extend ε linearly to N. For a time point y put

    RT_Q(r)(y) = Σ_{a∈Q} r(a)(−1)^{a·y},     S(y) = Σ_{λ∈N} (−1)^{ε(λ)} h(y+λ).

**Lemma 1.** RT_Q(r)=4S. The value |S| is constant on each of the 512 classes y+N, and the sum of S² over the classes is 16384. On every class the product of the four values of χ is (−1)^{Ξ(n₁,n₂)}.

*Proof.* Write the indicator of Q as (1/4)Σ_{λ∈N}(−1)^{a·λ+ε(λ)} and use hat r=16h. Moving y by λ in N multiplies RT_Q(r)(y) by (−1)^{ε(λ)}. Parseval on the nine-flat says that the squares of RT_Q(r) over the 512 classes add up to 512², and 512²/16=16384. The last statement is the second difference of the quadratic form of χ along n₁ and n₂. ∎

**Lemma 2 (price of an empty nine-flat).** Let Q be disjoint from C, with fewer than eight frequencies of ρ=1 in Q. Then the time points in the classes with S≠0 carry spectral slack at least 176128 at k=3, and at least 1024 at k=2.

*Proof.* By the rule for empty nine-flats in [upper712.md](upper712.md#empty-sections), every Walsh coefficient of r on Q is a multiple of 128. We recall the argument. Since Q misses C, r≡Y₁ modulo 8 on Q, so the integer coefficients of r of orders four and five on every affine restriction in Q are divisible by four and eight. If the cubic part of q on Q is nonzero, this forces q to depend on at most six coordinates of Q up to an affine term. If it is zero, q is quadratic on Q, and a rank of six or more would give at least eight frequencies with ρ=1 in Q. So in all cases q=φ(x₁,…,x₆)+ℓ on Q with ℓ affine. One of the eight parallel six-flats with x₇,x₈,x₉ fixed has no frequency with ρ=1. There ρ is −7 or 9, so r−Y₁=±8r, and the Walsh coefficients of r on that six-flat are multiples of 16, because those of Y₁ are 16 times signed sums of 32 values of v. The restrictions of r to the eight six-flats agree up to a constant sign, so each coefficient on Q is 0 or 8 times one on the six-flat.

Hence S=RT_Q(r)/4 is a multiple of 32. Write S=32m on each class. Then Σm²=16 over the classes and |m|≤4. On a class, S is a signed sum of the four values of t, with signs (−1)^{ε(λ)}χ(y+λ). Let f(m) be the least total slack of four spectral states whose values of t have a signed sum 32m, over all signs. The checker computes f exactly, by a dynamic program over the signed sums and again by brute force over all 128⁴ signed four-tuples.

| k | f(1) | f(2) | f(3) | f(4) |
|---:|---:|---:|---:|---:|
| 3 | 11008 | 77568 | 203520 | 388864 |
| 2 | 64 | 960 | 2880 | 5824 |

Thus f(m)≥11008m² at k=3 and f(m)≥64m² at k=2. Summing over the classes gives at least 16·11008=176128 and 16·64=1024. ∎

Free states alone reach only |S|≤20 at k=3 and |S|≤28 at k=2, so each class with S≠0 contains a state that is not free. The divisibility by 128 matters: if S were only known to be a multiple of 16, then t=(5,5,−3,−3) with signs (+,+,−,−) would give S=16 at no cost.

**Corollary.** If Λ is less than eight times the price of ρ=1, and less than 176128 at k=3 or 1024 at k=2, then C meets every affine nine-flat.

Indeed z₁≤7, so Lemma 2 applies to every nine-flat disjoint from C.

## Hyperplanes

**Lemma 3.** If C meets every affine nine-flat, then every affine hyperplane contains at least 22 points of C, and in fact at least 38.

*Proof.* Let P be a hyperplane and S=C∩P. If S lay in a hyperplane of P, the other half of P would be an empty nine-flat. So the eleven affine evaluation vectors on S, the constant and the ten linear coordinates of P, are independent. Let E be the span in F₂^S of the evaluation vectors of all polynomials of degree at most two on P. For p affine and p' of degree at most two, Σ_{x∈S}p(x)p'(x) is the coefficient of the top monomial of Cpp' on P. It vanishes since C has degree at most six and 6+1+2<10. So the affine evaluations lie in E∩E^⊥, and |S|=dim E+dim E^⊥≥11+11.

For the second bound, the argument of [upper712.md](upper712.md#finding-an-empty-nine-flat) uses only that C has degree at most six. It shows that a hyperplane with at most 36 points of C contains an affine nine-flat disjoint from C. Hyperplane weights are even, so every hyperplane has at least 38 points. ∎

By the theorem of Kasami and Tokura every word of RM(6,10) of weight below 32 lies in a proper affine subspace, which gives the intermediate bound 32. Theorem 4 needs 22 at k=3 and 34 at k=2.

## The value c=94

**Theorem 4.** Let k be 2 or 3 and c=94, and suppose that C meets every affine nine-flat. This is impossible.

*Proof.* By Parseval Σ_n F(n)²=2048c=192512, the sum including F(0)=c. Every F(n) is congruent to c modulo four, since hyperplane weights are even. The following two facts are proved in [upper712.md](upper712.md#lower-bounds-for-the-odd-comparison) for every k>0.

* If n∉U, each side of the hyperplane of n carries at least 40 points of C, by the nine-flat bound of [cubic.md](../spectral/cubic.md#stronger-obstruction-from-the-third-divided-power) for n and a normal u with Ξ(n,u)=1. So |F(n)|≤c−80=14.
* If n∉U and |F(n)|>c−88=6, the lighter side has at most 42 points, and the local implication of [upper968.md](upper968.md#the-remaining-rank-two) makes Δ_h q constant on it, with h=Ξn. For each nonzero h in V at most three normals do this. So at most 3(4^k−1) normals outside U have |F(n)|>6.

For n in U∖0, Lemma 3 gives |F(n)|≤c−44=50, and |F(n)|≤c−76=18. Using the first at k=3 and the second at k=2,

    k=3:   192512 ≤ 94² + 31·50² + 189·14² + 1827·6² = 189152,
    k=2:   192512 ≤ 94² + 127·18² + 45·14² + 1875·6² = 126304.

Both are false. ∎

With the old radical bound |F(n)|≤62 of [upper712.md](upper712.md#lower-bounds-for-the-odd-comparison) the count at k=3 reaches 200576 even without exceptional normals, which is why c≥98 was open there. At k=2 the bound 32 gives 199456, so the 36-point argument is needed. At c=98 the same count gives 268544 at k=3 and 273152 at k=2, both above 2048·98, so it says nothing there.

## Consequences

**k=3.** At c=94 we have Λ=2117888−5152D. For D≥404 this is at most 36480, so z₁≤6 and Λ<176128. The corollary and Theorem 4 exclude c=94 for every D≥404.

* At w=912, [top9_odd.md](top9_odd.md#consequences) forces D=408 and c=94. So **k=3 at 912 is impossible**.
* At w=904 the first comparison allows (D,c)=(404,94), (408,94), (404,98) and (404,102). The first two are excluded. At (404,102) the total slack is 2688. On W a state costs 512|x|, a frequency with ρ=1 costs at least 5632, and the spectral slacks below 2688 are 896, 1792 and 1920. The checker verifies that 2688 is not 512L1 plus a sum of these spectral slacks unless L1=0. So x=0 on W and X=0, and by Lemma 1 of [top9_odd.md](top9_odd.md#the-fibre-identity) every T'=128+32J' is a multiple of 32. This is class (a) of that note, where the certificate k3a gives D+0.857143c≤481.853, so D≤394.43 at c=102. Only **D=404, c=98** is left at 904.
* At w=896 the case c=94 is left only with D=400, where z₁ may reach ten and Lemma 2 does not apply.

**k=2.** At c=94 we have Λ=43968−112D. For D≥384 this is at most 960, so z₁≤7 and Λ<1024, and c=94 is excluded.

* At w=880, Proposition 3 of [top9_odd.md](top9_odd.md#the-case-k2-at-880) forces D=392 and c=94. So **k=2 at 880 is impossible**.
* At w=872 the first comparison allows (388,94), (392,94) and (388,98). Only **D=388, c=98** is left, with Λ=128.
* At w=864 the pairs (384,98), (388,98) and (384,102) are left.

## What remains (scratch)

Every case left at the top of the odd spectra has c≥98: k=3 at 904 with D=404 and c=98 (Λ=19584, so L1≤38 and z₁≤3), k=4 at 904 with c in {98, 102}, and k=2 at 872 with D=388 and c=98 (Λ=128). C still meets every nine-flat in all of them, so every hyperplane carries at least 38 points of C. This bounds the radical magnitudes by |F(n)|≤c−76 but does not close the Parseval count, since at c=98 the nonexceptional magnitudes may be 10.

The natural next step is to treat |F(n)|=10 at c=98, where the lighter side has 44 points. The local implication then fails only if, for h=Ξn, the derivative Δ_h C on that side is the indicator of a five-flat, and every nine-flat section transverse to h has exactly 20 and 24 points. If this case were excluded, the count would read 98²+31·22²+189·18²+1827·6²=142012<200704, closing c=98 at k=3 and, with 45 in place of 189, at k=2.

## Verification

Run `python3 -B check_top9_odd2.py` in this directory to reproduce the [transcript](top9_odd2_checks.txt). It takes a few seconds and imports nothing from the repository.

* Part A tests Lemma 1 exactly on random cubics with odd spectrum and rank Ξ four or six, on six random nine-flats each, including the sign product over every class and the sum of squares. As a control, a wrong sign in the class sum breaks the formula.
* Part B recomputes the first comparison at k=2 and k=3 from the rows of upper712.md over the 15 frequency states and 192 spectral states, the total-slack constants, the closed forms of the spectral slack, the free states and the price of ρ=1. As a control, the coefficient of c cannot be raised by one unit.
* Part C computes f(m) for m=1,…,4 by the dynamic program and by brute force over all 128⁴ signed four-tuples, and checks that free states reach |S|≤20 and |S|≤28. As a control, S=16 costs nothing at k=3.
* Part D does the Parseval counts of Theorem 4. As controls, the bound 20 at k=3, the old radical bound 62, dropping the count of exceptional normals, and the bound 32 at k=2 all fail to give a contradiction, and so does c=98.
* Part E lists all pairs (D,c) allowed by the first comparison at 912, 904 and 896 for k=3 and at 880, 872 and 864 for k=2, applies the corollary and Theorem 4, and checks that the criterion holds for c=94 exactly when D≥404, respectively D≥384. It also checks the slack decomposition at (404,102) and the bound from the stored certificate k3a.
