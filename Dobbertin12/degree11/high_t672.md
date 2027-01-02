# Large disjoint-triples models at weight 672

**Result.** All seven [disjoint-triples representatives](triples672.md) using ten or eleven essential bits are excluded. Of 10,601,880 quadratic mask records, 18,641 require the second pass. Only seven require a volume enumeration without a derivative constraint. We use the notation and all individual, pair, derivative and incidence bounds from [the phase comparison at 656](high656hi.md) and [the common cubic derivative](finish656.md). The budget below is specific to 672.

| Model | Masks | After spectrum | After incidence | After pairs | Direct | Derivative | Dual | Stationary | Two volumes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|1969751|1811599|1226158|3598|2870|399|325|2|2|
|9|685703|631511|402254|1983|534|1286|104|57|2|
|10|3868226|3623209|2372346|12349|2587|8619|832|311|0|
|16|1113325|1112382|1034221|136|124|0|9|0|3|
|21|1577758|1463390|693683|141|135|0|6|0|0|
|22|1158642|1051038|762162|365|342|22|1|0|0|
|23|228475|216150|129870|69|68|1|0|0|0|

Columns from Direct onward partition the masks left after the pair test. Direct uses the strengthened incidence inequalities, Derivative uses the first four coupled-cut bounds, and Dual uses nonnegative integer multipliers. The last two columns count exclusions by the longer stationary test or the two-volume test below.

## Phase cover

The [driver](verify_t672.sh) takes model indices as optional arguments. The [preparation](prepare_t672.py) uses the Walsh automorphisms of [the earlier search](boundary640.md). The [generator](gen_t672.cpp) adapts gen656hi.cpp, printing the entire mask before any spectral test. The position i(i−1)/2+j, i>j, records the coefficient of the product of coordinates i and j in the quadratic correction to T.

On a ten-bit core an extra variable is either unused or coupled to a nonzero slope. Enumerate the slopes up to core automorphisms, including zero. On an eleven-bit core there is no extra variable. Remove the quadratic masks given by contractions of the common cubic by translating the odd half. Also remove multiples of the slope by shearing the extra variable, exactly as in the [phase cover at 576](phase576.md). An automorphism preserving the coupling acts on this quotient. Only checked automorphisms are used and a subgroup suffices.

To split the orbit calculation into two blocks, for models 4, 9, 10, 16, 21, 22 take masks 67, 73, 73, 73, 75, 73 respectively. Project to the quadratic coefficients on coordinates outside the stated mask. For model 23 project to products involving at least one z bit but excluding u. The generator chooses independent positions after eliminating the relations above and checks that the kernel is preserved by all generators used. If the same projected vector is reached in two ways the corresponding transformations differ by a stabilizer. On the fibre of a projected representative the resulting maps are affine. Enumerating the orbits of their action gives a cover, allowing repetitions. No orbit count is treated as a count of inequivalent phases.

## Individual and pair bounds

The [basic defect calculation](nine624e.md) gives d₀≥295+3b/4 from 7·672/16=294 and the required balanced zero. For every even d₀≥296 take the upper allowances

    b ≤ floor(4(d₀−295)/3),      144 ≤ e ≤ floor(S(1024+d₀/2)/32)−128−4d₀,

where S sums the largest absolute phase Walsh coefficients. As usual the upper allowance on e decreases and is below 144 by d₀=1000. In the unused-coordinate quotient-bent case use instead the [pair moment](cubicfactor.md), scanning even b with

    e ≤ 740−3b,       30b+9e ≤ 17368−40·294 = 5608.

For 4, 9, 10 and 16 we have a z pair. The two triples and the pair with u give the only contribution to the third divided power. Its dual has rank two. The [Gram argument](upper968.md) gives b≥4 and [the nine-flat bound](../spectral/cubic.md) gives c≥80. Thus one can start at d₀=298 and require e≥240. Even in these models the quotient-bent scan conservatively starts at b=0.

Use every inactive eight-flat given by three core normals from [the cuts helper](cuts_t672.cpp). The [screen](screen_t672.cpp) computes the full phase transform, the individual floors on all cuts, and tests the largest allowed e passing the two elementary incidence inequalities against the pair bound on every cut. For the individual test, if no tabulated weight is allowed, using zero for the floor only weakens the test. The screen retains the phase mask, largest such e and pair lower bound.

## Retesting budgets

The [second pass](check_high_t672.py) recomputes every spectrum still needed, and restores every budget pair within the retained interval. Reapply the individual and incidence tests with the rank-six and coupled-direction improvements. The [partner counter](extra_t672.cpp) is the analogue of counts in check_last624e.py. It tests all subsets with at least six labels by summing their polar radicals and, in dimension four, checking the restriction of every polar. The [derivative helper](finish_t672.cpp) uses the first four bounds from finish656.cpp on a coupled cut. This is legitimate at any cap, since the four cases there are exhaustive. At ten bits the only possible common free direction is the last basis direction. It is a radical direction on cuts containing its coupling slope in the span of their normals.

Where used, integer incidence multipliers are checked as in high656hi.md. On models 4, 9 and 10 we also use the stationary enumeration from finish656.md. Each of the last two tests acts at the **largest** remaining e per mask.

## Seven masks with e below 552

The two-volume test in finish_t672.cpp shortens the all-volumes test in finish656.md. On a cut let Gᵢ be the divided square of the phase polar, so the eight odd sections have fourth parts K+Gᵢ for the same unknown K. Try K=Gᵢ for every i to handle any zero word. If all words are nonzero, two have weight 16, since otherwise the least possible charge is 3(16+7·24)=552. Their fourth parts are four-volumes.

For a first such index i enumerate K=Gᵢ+V with V any of the 200,787 volumes. Some later j must give another volume V+Gᵢ+Gⱼ. Hence the exterior multiplication rank of Gᵢ+Gⱼ on two-forms is at most twelve by subadditivity. Test this necessary condition and actual volume membership, allowing equal Gᵢ and Gⱼ. If an earlier index has the same Gᵢ all candidates have already been tried. For each possible K sum the individual cost floors from finish656.md. The whole sum always exceeds the cap on at least one cut.

| Model | Mask | Cut (zero based) | Cap |
|---|---:|---:|---:|
|4|316797864116224|8|543|
|4|2568597812019200|8|543|
|9|281613492027392|1|528|
|9|281613626245120|1|528|
|16|70644042039296|8|550|
|16|70661221384256|8|543|
|16|70650336116736|7|543|

## Verification

The scripts require NumPy 2, GNU C++17 and assertions enabled. To check a selected model from this directory, for example, run

    bash verify_t672.sh 21
