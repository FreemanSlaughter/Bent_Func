# Exclusion at 544 when J ignores the radical

Assume w=544 and Δ_z J=0 in the [rank-ten normalization](ten.md). Then **all three parity weights t=992,1024,1056 are impossible**. We use the [three ten-bit quartic models](form272.md). This proof concerns only J invariant along z.

## Biased T

Use the [biased proof at 536](biased536.md), in which L denotes Δ_z F. The two allowances b(496), b(528) become 69760 and 74112 respectively. The [scan](check_biased544.cpp) checks all corrections through the discrete caps 129,137. For the nine-bit scans the block permutations of the augmented even-subset coordinates apply in classes 1 and 3, with exchange of the two negative two-bit blocks in class 3. In class 2 use ordinary permutations of the first six variables and the interchange of bits seven and nine. Here one can use floor(wt x/2) as the tested quadratic since its polar is unchanged.

For L=0 the following minima of the discrete expression exceed the allowances. The two entries per column are in order n=496,528.

| Class | Ten-bit corrections | Minimum h | Minimum expression |
|---|---:|---:|---:|
|1|192,6328|86,90|73488,75840|
|2|86,3472|94,110|74592,81408|
|3|62,6604|94,82|73744,75904|

For L=1 use the [general proof](genone.md). For nonconstant L the remainders of the earlier proof become 21888,18816,26752,23680 in order. A nonzero D′ costs at least 192(128+232−272)/2=8448. Once this is deducted the two necessary inequalities in that proof fail immediately for n=496. For n=528 the nine-bit comparison gives the following figures.

| Class | Restrictions | Corrections | Minimum excesses at p=256,272 |
|---|---:|---:|---:|
|1|45|34316|1216,4992|
|2|249|123788|1728,3840|
|3|51|35094|1216,4736|

Thus D′ vanishes. The cost 29056 excludes D nonzero on L=0 as before. For K on T+L=0 the ten-bit caps are 119 and 105, with the entries below in order n′=496,528.

| Class | Corrections | Basic comparisons | Requiring the odd test |
|---|---:|---:|---:|
|1|24,2|30690,2046|2014,0|
|2|32,0|34782,0|256,0|
|3|6,2|12276,4092|18,0|

No odd test leaves a survivor.

## Balanced T

Use the [balanced proof](bal10.md), with T=q+z and the shear giving J=B(x), F=D(x)=B(x)+U(x), U quadratic or lower. The same first comparison makes v≡2 and l≡0 modulo sixteen. Here and below the symbol P from the three models is the cubic product in class 2, and zero in the other two. Set

    r₀=(−1)^m,    q₀=m mod 2,    d₀=2m−3,    d=d₀−4P,
    E=(r₀(1−4B)−d)/8 mod 2,    V=(r₀ c₀−d)/8 mod 2.

The divisions are exact by the identity for d₀ in the classification. In the lift of 4P every term of order five or more is divisible by sixteen by expanding the three affine factors. This preserves the required order-five divisibility of d, so V has degree at most four. The active parity π in the balanced proof satisfies

    π = E + V + BU + q₀U + Γ(pol U)     modulo cubics.                (1)

The same [degree-eight moment calculation](b536.md) gives wt π even and at least twelve.

The [integer verifier](check_fixed544.py) uses [multipliers](fixed544.json) for the balanced channel inequalities. In classes 1 and 3 the unnormalized Walsh absolute sum of d is 7168. In class 2 separate the Z states according to the triple (B,r₀d,r₀d₀) and impose their exact counts. For either f=d or d₀, impose |Σ r₀ f c|≤Σ|hat f|, valid by the spectrum of (−1)^q c since r₀(−1)^q is a character up to sign. The absolute sums are respectively 8192 and 6144. The [six-flat test](check_fixed544.cpp) checks all 53743987 directions in each model via the [usual transform method](r10flats.md). Every six-flat meets B in at most 52 points. Thus if wt V=64, at least twelve of those points of V are outside B. The weight gap excludes intermediate weights between 64 and 96.

| Class | Upper bound on wt π at V=0 | At wt V=64 | At wt V≥96 |
|---|---:|---:|---:|
|1 and 3|29|9|7|
|2|18|22|15|

## A common syndrome for every quartic V in class 2

Here wt π≤22. Split the ten bits into six and four by the invertible change in the checker with seed 11. In each of the sixteen sections on six bits, use the syndrome of 22 binary moments through degree two, as in [the balanced calculation](bal10.md). These moments vanish on cubics, and the breadth-first distance table gives the minimum weight realizing each syndrome.

The restriction of V has the same fourth part in every section. Its syndrome is therefore a single common vector δ with zero constant and linear moments. We may allow arbitrary such δ. For each possible six-bit polar g of U, the checker computes the 128 possible syndromes in each section of the right side of (1) before adding V, allowing independent affine terms of U. The contribution from Γ is computed from g by naturality modulo cubics.

At least five sections must have weight at most one since twelve sections of weight at least two would cost 24. For each precomputed syndrome x there is at most one δ making its distance at most one. If x has even parity the target must be zero, so all linear moments must already vanish and δ=x. Otherwise the six linear moments determine the unique possible point, and δ is x plus the point syndrome. List these possibilities, counting each δ only once per section. Over all 32768 choices of g, precisely 376 pairs (g,δ) occur on at least five sections. For each, summing the sixteen minimum distances after adding δ gives more than 22. This excludes class 2, including every quartic V.

## Classes 1 and 3

Now V=0 and wt π≤28. Apply the same [six-variable projection and order-three Gram tests](bal10.md) as for weight 536. The first seed is 3 in class 1 and 12 in class 3. The other projections arise by permuting the ordinary coordinates within each block. The first three systems have ranks 37 and 34 respectively, and the solver tries all remaining binary choices by Gaussian elimination. The results are as follows.

| Class | First restricted polars | Full polars after 30 tests | Candidates after Gram |
|---|---:|---:|---:|
|1|8|4|4|
|3|6|8|4|

The code uses the earlier polar and affine masks. For each candidate majority decoding determines the only possible π of weight at most 28 in its coset modulo cubics. The [final integer checks](check_fixed544.py) include the exact weight of D and the correlation inequalities of the balanced proof. The last column is strictly smaller in every case.

| Class | Polar | Affine | wt D | wt π required | Upper bound |
|---|---:|---:|---:|---:|---:|
|1|0|0|272|24|17|
|1|134217728|1216|260|28|16|
|1|134250495|1279|288|16|10|
|1|17592320262144|960|272|24|17|
|3|0|0|272|24|17|
|3|17592320262144|960|272|24|17|
|3|17592186060800|816|272|24|17|
|3|17592186044479|783|276|20|17|

All three models are excluded. Compile check_form272.cpp, check_biased544.cpp and check_fixed544.cpp individually with GNU C++17, optimization and assertions. Run check_fixed544.py with NumPy and the included integer certificate file.
