# Excluding the four minimum-192 classes at 656

Take V1–V4 from the [classification](pencil656lo.md), with T=zP+uQ+zuL, P=ab+cd, coordinates z,u,a,…,i from the low bit and labels i=z+2u. Use the [degree-nine notation](phase576.md) for q,B,C,b,c,j,z₀,z₁ and e=3c+4z₁. Write Zᵢ and Pᵢ for the residue and phase polars on the four labels, Gᵢ=Γ(Pᵢ), A for the weight of B on label 0, β=b−A, and dᵢ for the C weights. By the [four-section argument](planes448.md), as used in [the 608 proof](nine608fg.md), the eight sections are quartic or lower with fourth parts

    K+Γ(Zᵢ),    K+Gᵢ

for B and C respectively, with a common K. **Each of the four classes fails the phase conditions.** Together with [the minimum-128 note](small656lo.md) this excludes every T of weight 656 with a hyperplane section of weight 128 or 192.

The arguments are those of the [608](nine608fg.md) and [640](medium640.md) cases with all constants recomputed. No step beyond them is needed for V1, V3, and V4. The six surviving phases of V2 need one further observation.

## Phase cover and the zero nine-flat

As in [the minimum-128 note](small656lo.md),

    d₀=287+3b/4+j/2+z₀ ≥ 288+3b/4,    d₁=e/4,
    144 ≤ e ≤ S(1024+d₀/2)/32−128−4d₀,

with d₀ even and z₀≥1. The [generator](phase656lo_gen.cpp) is the [two-stage orbit enumeration](phase608.md) in the form used for [T=zP+uQ at 640](nine640high.md). It takes the derivative symmetries of the actual T and tests the defect inequality at d₀=288, d₁=36. For V1, V3, and V4 it projects first onto the products of two coordinates other than z,u. V2 uses all eleven bits, and the first projection is onto the products of two of b,…,i that are not both among b,c,d. In every run the generator checks that each selected map preserves the kernel of the projection. The [driver](check_medium656lo.py) scans even d₀ from 288 to 698 with b≤4(d₀−288)/3 and the spectral bound on e.

Each class has exactly one zero nine-flat, z=u=0. Apply the [joint section costs](phase576.md) there. They give, for every A, a lower bound on e. Keep a record if for some d₀ an allowed A≤b meets the bound on e.

| Class | Cover | Generator | Defect | Nine-flat |
|:---|---:|---:|---:|---:|
|V1|16531|15322|15322|44|
|V2|560146|559263|559263|6|
|V3|1970584|1909084|1909084|975|
|V4|1145607|1100419|1100419|558|

The columns count records in the cover, records passing the generator's test, records with a nonempty budget, and records passing the section costs. Counts refer to a cover, so equivalent phases can repeat.

The driver verifies the following for **every surviving record of V1, V3, and V4**.

* The spectrum has exactly 1024 magnitudes 64 and 1024 zeros. Hence d₀+d₁≤480 and

      3(A+β+c)+4z₁ ≤ 768,    A+β+c ≤ 256.

* There are no pairs on free coordinates, and the single free coordinate h satisfies Δₕq=z or Δₕq=u. So h lies in the radical of every Pᵢ, and T ignores h.
* The four phase half-ranks are all three, or two are three and two are four.
* Every difference D=Gᵢ+Gₖ, i≠k, has exterior multiplication rank a₁≥7 on linear forms. With a₂ its rank on quadratic forms, every label has a partner with 1+a₁+a₂≥38.

The six survivors of V2 are treated at the end.

## The coupled direction

Fix a survivor of V1, V3, or V4 and write λ for the slope z or u. Let j be the nonzero label with λ(j)=0, so j=2 for λ=z and j=1 for λ=u. The contraction of Γ(Zᵢ) and Gᵢ along h vanishes. So all eight fourth parts have the same contraction along h, that of K.

### Zero contraction

Suppose the contraction vanishes. The h derivatives of the eight sections are quadratic or lower on the eight-bit quotient. Their polars Eᵢ for B and Fᵢ for C satisfy the [coupled-direction identities](nine544five.md)

    Eᵢ+Fᵢ=L+λ(i)Pᵢ,    Σ Fᵢ=Zⱼ.

In detail, let 𝒟 be the integer difference along h. Since T ignores h and the sign r=1−2q changes by −2λ(1−2q),

    𝒟Y₀ ≡ 4ΔₕB,    𝒟Y₁+2λ−4λq ≡ 4ΔₕC    (mod 8).

The fourth-order coefficients of Y₀ and Y₁ are divisible by four and agree modulo eight, and the fifth-order coefficients vanish modulo eight. So the quadratic coefficients of 𝒟(Y₀+Y₁)/4 on a label are the same modulo two on all labels. This gives the first identity. The nonconstant coefficients of Y₁ are even since Y₁≡r modulo four. So the quadratic coefficients of 𝒟Y₁ summed over the four labels vanish modulo eight, and Σ Fᵢ is the sum of Pᵢ over the two labels with λ=1. That sum is Zⱼ since Pᵢ=P₀+Zᵢ.

Let R=(0,64,96,112,120). A section whose derivative has half-rank k weighs at least R(k).

**A=0.** Then K=0 and each dᵢ≥64, at least 92 on a label of rank eight, by the [individual comparison](planes448.md). Some Fᵢ is nonzero since Zⱼ≠0. A rank-six section varying along h weighs at least 88 by [rigidity](last448.md). So c≥88+3·64=280, contrary to c≤256.

**A>0.** Let s and rᵢ be the half-ranks of E₀ and Fᵢ. Then Σ rᵢ is at least the half-rank of Zⱼ. Follow the [608 scan](nine608fg.md). Let nᵢ be the number of inactive points of label i on the quotient and wᵢ the half-rank of Zᵢ.

| Class | n₁,n₂,n₃ | w₁,w₂,w₃ |
|:---|:---|:---|
|V1|160, 160, 120|2, 2, 4|
|V3, V4|160, 144, 136|2, 3, 4|

If Eᵢ and Eᵢ+Zᵢ both have half-rank at least v>0, then label i carries at least

    Uᵢ(v)=nᵢ/2−64/2^v−64/2^max(v,wᵢ−v)

inactive ones of B. Indeed the number of quotient points with derivative one and Tᵢ=0 is nᵢ/2 minus a quarter of the two sign sums, of absolute values at most 256/2^x and 256/2^y for the two half-ranks x,y. Here x,y≥v and x+y≥wᵢ. Each such point costs one inactive one of B. Put Uᵢ(v)=0 for v≤0.

Let p(i,k) be the smaller of rᵢ+rₖ and the sum on the complementary pair. For the two labels i with λ(i)=1,

    Eᵢ=E₀+F₀+Fᵢ+Pᵢ.

Replacing F₀+Fᵢ by the complementary pair adds Zⱼ, and Pᵢ, Pᵢ+Zᵢ, Pᵢ+Zⱼ, Pᵢ+Zᵢ+Zⱼ are all phase polars, of half-rank at least three. So Eᵢ and Eᵢ+Zᵢ have half-rank at least 3−s−p(i,0). If Eⱼ is 0 or Zⱼ, the same computation from Eᵢ=Eⱼ+Fⱼ+Fᵢ+Pᵢ gives 3−p(i,j) as well. Otherwise label j costs Uⱼ(1). So

    β ≥ min( Uⱼ(1)+Σᵢ Uᵢ(3−s−p(i,0)),  Σᵢ Uᵢ(3−min(s+p(i,0),p(i,j))) ),

summing over the two labels with λ(i)=1. Charge the weights as follows.

* No C section vanishes. Then A≥max(32,R(s)) and dᵢ≥max(32,R(rᵢ)).
* One C section vanishes, at a label with rᵢ=0. Two cannot vanish since the Gᵢ are distinct. Now K=Gᵢ, so A≥max(64,R(s)), and A≥88 if s>0 by rigidity or by the rank-eight minimum 92. The other sections weigh at least max(32,R(rₖ)). The zero costs z₁≥8 by the [zero charge](phase576.md) at half-rank three or four.

The checker runs over all s and rᵢ from 0 to 4. The least values of 3(A+β+c)+4z₁ are as follows.

| Class | j | No zero | One zero |
|:---|---:|---:|---:|
|V1|1 or 2|900|848|
|V1|3|960|980|
|V3, V4|1|900|848|
|V3, V4|2|960|968|
|V3, V4|3|960|992|

All exceed 768. Only j=1,2 occur. So the contraction of K along h is nonzero.

### Nonzero contraction

Now A and all dᵢ are positive, and no section is invariant along h. On the quotient the derivatives of B on the three nonzero labels are cubic with the same nonzero cubic part. As in the [common cubic calculation](nine608fg.md), for each pair of nonzero labels stack the evaluation matrices on the two inactive sets, with 56 shared cubic columns and two blocks of 37 lower columns. The ranks are 128, and 72 without the shared columns, for every pair in all three classes. So two such derivatives cannot both vanish on their inactive sets. Each nonzero product of a derivative with 1+Tᵢ has degree at most five on eight bits and weight at least eight. Hence **β≥16** and A+c≤240.

The following restrictions hold. Here hᵢ is the half-rank of Pᵢ and (a₁,a₂) are the ranks of D=Gᵢ+Gₖ.

1. If hᵢ=4 then A+dᵢ≥124. The [rank-eight comparison](planes448.md) allows a smaller sum only for three pairs of weights, in which both words are invariant along the radical.
2. If hᵢ=3 then A+dᵢ−Adᵢ/256≥64 by the [mean comparison](planes448.md).
3. If hᵢ=3, one of A,dᵢ is 32, and the other is at most 60, both words would be invariant along h by the [invariance test](class0.md).
4. If hᵢ=3 then A=dᵢ=48 is impossible. By the [factor-plane argument](phase608.md) the two fourth parts would have disjoint factor planes inside the image of Pᵢ, and all four factors would divide the common nonzero cubic contraction.
5. The mean dᵢ+dₖ−dᵢdₖ/256 is at least 2(1+a₁+a₂), rounded up to an allowed weight, by the [pair test](phase576.md).
6. Two weights dᵢ=dₖ=32 are impossible. The two volumes would share the three factors of the common contraction, so D would be zero or a volume, of rank a₁≤5.
7. If dᵢ=32 then dₖ≥2(1+a₁+a₂) for every other label, by [projection onto a factor detecting h](nine544mixed.md). Modulo that factor the fourth part of Cₖ is D, which retains ranks a₁−1 and a₂−a₁+1 on eight bits, and each level costs at least 2a₁+(a₂−a₁+1). The checker uses this only up to 64.

The checker enumerates all allowed weights A and d₀,…,d₃ with A+16+Σdᵢ≤256, for each of the 81 combinations of half-ranks and pair ranks that occur. **None satisfies 1–7.** In outline, A=32 forces every dᵢ≥64. A=48 forces every dᵢ≥56. A=56 or 60 forces every dᵢ≥48. Each contradicts c≤240−A. For A≥64 we need c≤176, so the weights are 32,48,48,48 with A=64. But every label has a partner with 2(1+a₁+a₂)≥76, which cannot weigh 48 beside a 32.

This excludes V1, V3, and V4.

## The six phases of V2

V2 has no free coordinate. Its six surviving records have 16 spectral magnitudes 128 and 960 magnitudes 64, all four phase ranks six, and the same budget. The only rows of the scan that pass the section costs are

    d₀=312:  b≤32, e≤608,        d₀=314:  b≤34, e≤600.

At A=0 the section costs require e≥768. So A=32 and c≤202. Now B on label 0 is the indicator of an affine five-flat and K is a volume. Let F be its four-dimensional space of factors and Wᵢ the six-dimensional image of Pᵢ.

By the mean comparison each dᵢ≥48. **If dᵢ<64 then F lies in Wᵢ.** Otherwise take a factor n of K outside Wᵢ. On each level of n the fourth part of Cᵢ is Gᵢ modulo n, the divided square of a form that still has rank six. Each level then costs at least 32, as in [the rank comparison](class0.md).

Two weights of at least 64 would give c≥224. So at least three dᵢ are below 64 and F lies in the intersection of three of the Wᵢ. The checker computes the four triple intersections for each record.

* In four records every triple intersection has dimension at most three. These are excluded.
* In the other two records exactly one triple intersection has dimension four. Then K is the volume of that space. For this K the [pairing bound](phase576.md) 2(1+r₁+r₂) from the multiplication ranks of K+Gᵢ gives dᵢ≥64 on all four labels.

This excludes V2.

## Controls

* With the weight-640 inputs the generator reproduces the recorded cover and spectral counts 546575, 396950 and 537414, 390598 of [U19 and U19b](nine640high.md).
* With the charges of the earlier notes the stationary scan reproduces the recorded minima of A+β+c, namely 304, 288 and 320, 304 [at 608](nine608fg.md) and the same values [at 640](nine640high.md).
* The enumeration for the nonzero contraction accepts a planted case whose pair differences are volumes, and a case with all pair ranks (7,16). With the allowance b+c≤264 of weight 640 it accepts 14 of the 22 rank patterns of V1, 19 of 31 for V3, and 19 of 28 for V4. So the exclusion depends on the budget at 656 and on the computed ranks.
* For V1 a second selection of stabilizer products gives a cover of 20125 records with the same 655 invariants and, up to label shifts, the same 22 survivor patterns.
* For each class the checker draws 300 random quadratic differences on all eleven bits and, when there is a free bit, 300 more in which the free bit is coupled to z, u, z+u, or a random covector. It computes the spectrum and the four section half-ranks directly from the phase and finds them in the cover, up to the label shifts explained in [the minimum-128 note](small656lo.md).
* The cost library checks the generator's half-ranks against its own computation on every record.

## Reproduction

Run with GNU C++17, Python 3.10 or later, NumPy 2 and assertions enabled, in the degree11 folder.

    mkdir -p /tmp/medium656lo
    g++ -O3 -march=native -std=c++17 phase656lo_gen.cpp -o /tmp/medium656lo/gen
    g++ -O3 -march=native -std=c++17 -shared -fPIC phase576bounds.cpp -o /tmp/medium656lo/lib.so
    python3 check_medium656lo.py /tmp/medium656lo/gen /tmp/medium656lo/lib.so /tmp/medium656lo

The run takes about six minutes and writes 170 MB of cover files to the last folder. The [verification script](verify_656lo.sh) runs all checks for minimum 128 and 192 in a temporary folder. Its output is [recorded](656lo_checks.txt).
