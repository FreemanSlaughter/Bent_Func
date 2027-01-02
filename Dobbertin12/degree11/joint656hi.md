# A joint comparison of the eight sections at weight 656

Continue with the [phase calculations at 656](high656hi.md). They leave 728 phase records of the four disjoint-triples classes, with 1231 budget steps. We compare all eight parallel sections of a cut through their common fourth part.

**Status. A gap was found and the result below is not established.** Each listed step b:e of the earlier note stands for a run of consecutive budget steps with equal floor vectors. It records the largest b and the smallest cap on e of the run. The comparison below uses this e as the cap. So it covers the last step of each run, and not the earlier steps, whose caps on e are larger. The repair is in progress. Until this paragraph is removed, read every statement that a step, a record, or a class is excluded as a statement about the last step of each run only, and do not use the consequence for weight 656. The [transcript](656hi_checks.txt) is the one of an earlier version.

**Result.** All 728 records are excluded. So the classes t0, t1, t2, and t3 are excluded. The class b0 is excluded in the previous note. Hence no word of the [classification](class656hi.md) survives.

| Model | Records | Steps | Joint floor | Period | Multiplier | Left |
|---|---:|---:|---:|---:|---:|---:|
|t0|16|16|16|0|0|0|
|t1|6|6|6|0|0|0|
|t2|564|1057|1056|0|1|0|
|t3|142|152|150|2|0|0|

The three middle columns count the budget steps settled by the three arguments below.

**Consequence.** Let T be the residue word of the degree-nine reduction, with wt T=656 and least hyperplane weight m. By the classification, m is 128 or 192, or T is equivalent to one of b0, t0, t1, t2, t3. These five words are excluded. The cases m=128 and m=192 are treated in [another note](progress656lo.md), which reports that they are excluded. That note is not checked here. Granting it, the weight 656 is impossible, and the [list after 648](nine648.md) becomes

    wt T ∈ {664,672,…,1016}.

## One cut

Fix a phase record and a cut, as in the [640 calculation](high640.md). The even word B on the inactive eight-flat has weight a≤b and fourth part K. The odd word C on section i has weight dᵢ and fourth part K+Gᵢ, where Gᵢ=Γ(Pᵢ) is the divided square of the phase polar. Its cost is 3dᵢ+4zᵢ, and the eight costs sum to e. We use the following facts of the [pair comparison](high640.md).

* **Weights.** An eight-bit word of degree at most four has weight 0, 16, 24, 28, 30, or at least 32. By Kasami–Tokura its fourth part is a volume abcd at weight 16, and ab(cd+ef) at weight 24. At weight 28 it is ab(cd+ef+gh) or a(bcd+efg), and at weight 30 it is abcd+efgh. The letters are independent linear forms. A word with zero fourth part is cubic or lower. It vanishes or has weight at least 32.
* **Ranks.** Let R₁,R₂ be the ranks of exterior multiplication by a fourth form F on linear and on quadratic forms. A word with fourth part F≠0 has weight at least 2+2R₁+R₂ by the [support pairing bound](nine624e.md). The five forms above have (R₁,R₂) equal to (4,6), (6,10), (6,14), (7,12), (8,12). Let w(F) be the least weight in the list that is at least 2+2R₁+R₂ and whose forms, below 32, can have second rank R₂. The ceilings are 6, 10, 14, 12 at the weights 16, 24, 28, 30. Put w(0)=0.
* **Costs.** By the [charges for zᵢ](nine624e.md) a vanishing section of rank six costs at least 16, and a section of rank eight and weight 0, 16, 24, 28 costs at least 40, 68, 84, 92. Otherwise use 3dᵢ. The least cost at weights from a given value on includes the dip to 90 at weight 30 in rank eight.

## Linear factors

Fourth parts multiply as in the exterior algebra on the eight coordinates. If a linear form ℓ divides F, then ℓF=0, because ℓℓ=0.

**Lemma 1.** Let F+F′=D. If ℓ divides F and ℓ′ divides F′, then Dℓℓ′=0.

*Proof.* Dℓℓ′=(Fℓ)ℓ′+(F′ℓ′)ℓ=0. ∎

For a fourth form D and a linear form ℓ let N_D(ℓ) be the space of all linear forms ℓ′ with Dℓℓ′=0. It contains ℓ.

## The candidates for the common fourth part

**Lemma 2.** Suppose the cost of the cut is at most E, where E≤611. Then one of the following holds.

* (a) K=Gᵢ for some i.
* (b) There are sections i<j for which K+Gᵢ and K+Gⱼ are volumes.
* (c) E≥552. Exactly one section has weight below 24. Its weight is 16, so K=Gᵢ+V with a volume V. At least 7−⌊(E−552)/12⌋ of the other sections have weight exactly 24.
* (d) E≥576. Every section has weight at least 24. At least 8, 7, 6 of them have weight exactly 24 when E≤587, E≤599, E≤611.

*Proof.* A section of weight 16 costs at least 48, one of weight 24 at least 72, and one of larger weight at least 84. If a section vanishes, then (a) holds. Assume none does. If two sections have weight 16, then (b) holds. If exactly one has, and s of the other seven have weight above 24, the cost is at least 48+7·72+12s. This is (c). If none has, and s sections have weight above 24, the cost is at least 576+12s. This is (d). ∎

The [helper](joint656hi.cpp) lists forms K, and every K allowed by the lemma is among them. There are 200787 volumes and 10795 planes of linear forms.

* For (a) it takes the eight forms Gᵢ.
* For (b) put D=Gᵢ+Gⱼ. If D=0 it takes K=Gᵢ+V for every volume V. Otherwise it takes K=Gᵢ+V for the volumes V such that D+V is a volume. Then R₂(D)≤12 by subadditivity, and other pairs are skipped.
* For (c) fix i and a volume V with factors v₁,…,v₄. A section j of weight 24 has fourth part V+D with D=Gᵢ+Gⱼ, and this form has two independent linear factors. So D≠0, since a volume is not a fourth part of weight 24. By Lemma 1 the intersection of the four spaces N_D(vₖ) contains both factors and has dimension at least two. The helper takes K=Gᵢ+V when at least 7−⌊(E−552)/12⌋ sections j pass this test.
* For (d) let t be 8, 7, or 6 as in the lemma. One of the first 9−t sections has weight 24. Call it the pivot i. Then K=Gᵢ+abω for a plane ⟨a,b⟩ of linear forms and a two-form ω of rank four modulo a,b. Let j be another section of weight 24 and D=Gᵢ+Gⱼ. Then D=0, or N_D(a)∩N_D(b) has dimension at least two by Lemma 1. The helper uses a plane only if at least t sections pass, the pivot included. For the forms abω with ω of rank two or four it takes K=Gᵢ+abω, unless more than 8−t of the other sections have w(K+Gⱼ)>24 or K=Gⱼ. Such sections cannot have weight 24. Rank two gives volumes, which are not needed and do no harm.

## The joint floor

For a listed K let fⱼ=w(K+Gⱼ). In (c) and (d) every section other than the light one has weight at least 24. There the helper raises fⱼ to 24, and to 32 when K=Gⱼ. Let t(K) be the sum over the eight sections of the least cost at weights from fⱼ on. In each case it is a lower bound for the cost of the cut. The helper returns the distinct signatures (w(K),f₁,…,f₈,t(K)) with t(K)≤E.

For a record let E be its largest cap on e that is at most 611. The joint floor of a cut is the least t(K), or E+1 if no signature is returned. By Lemma 2 the cost of the cut is at least its joint floor. A budget step whose cap on e is below the joint floor of some cut is excluded. The [checker](check_joint656hi.py) takes the cuts in the order of decreasing number of sections of rank six, and stops when a floor exceeds E.

Of the 1231 steps, 1091 have a cap on e up to 551, four have a cap from 552 to 575, and 134 have a cap from 576 to 603. The joint floor excludes all of these except one. The other two steps have caps above 611.

## Two steps with b below 16

The steps 5:674 and 0:688 belong to two records of t3. Let b<16 at a step. Then a=0 and K=0 on every cut, and section i has fourth part Gᵢ. A section of rank six has weight at least 32, [as at 624](last624e.md), and costs at least 96. A section of rank four has a volume as fourth part and costs at least 48. On a cut without rank eight let t₀ be the sum of these amounts. If t₀ exceeds the cap on e, the step is excluded. If the cap exceeds t₀ by less than 36, every section of rank six on this cut has weight below 44. It is then invariant along the radical of its polar, by [rigidity](last448.md) with a dummy bit.

For every such cut and every section of rank six on it, join each point of the section with its translates along the radical. The word C is constant on the resulting classes of the eleven-bit space. If every point lies in the class of its translate by t, then t is a period of C. Let R be the binary sum of the products of all unordered pairs of distinct monomials of q. The coefficients of C in degrees five and higher are those of R, as shown [at 640](high640.md). So the derivative of R along a period has degree at most three. The checker joins the points with the routine of the [640 checker](check_high640.py), tries all 2047 translations, and excludes the step when some period has a derivative of degree at least four.

Both steps are excluded in this way. In a separate run, on each of the two records 42 of the 55 cuts have six sections of rank six and two of rank four, with t₀=672. There are 40 classes and 31 periods, and every derivative has degree four or five.

## The last step

The step 64:576 of the t2 record with g=2252418305759488 passes the joint floor. Each of its 49 cuts has a signature of cost at most 576. Here the signatures bound the inactive weight.

Fix a cut, a cap e, and a signature with t(K)≤e. Let a be a weight in the list with a≥w(K), and with a=0 or a≥32 when K=0. For each section take the least cost over the weights d≥fⱼ that pass the [individual comparison](nine576j.md) with a. If the eight minima sum to more than e, this a is impossible for the signature. Otherwise call a admissible. Weights through 98 are tried, for a and for d. This loses nothing. A weight 98 passes every comparison, a section of larger weight costs more than one of weight 98, and at a=98 the sum is t(K), so an admissible weight exists. The least admissible weight, minimized over the signatures of the cut, is a lower bound for a. The checker takes the larger of it and the floor of the [earlier tests](high656hi.md) at the same cap. It then applies the two incidence tests and the multiplier test of the earlier note to the vector y of these bounds.

Recall the multiplier test. Let A be the incidence matrix of the cuts on the 512 points of the core. The counts x of inactive ones of B above the points satisfy Ax≥y, 0≤x≤4, and Σx≤b. For a nonnegative integer row p,

    p·y ≤ pAx ≤ 100000 Σx + 4 Σ max(0,(pA)ᵢ−100000),

so p·y − 4 Σ max(0,(pA)ᵢ−100000) > 100000 b is impossible.

The [stored row](joint656hi.json) has the entry 12500 on 24 cuts. The checker verifies the strict inequality in integers for b=64. It also finds that the row certifies every bound up to 67 and fails at 68. In a separate run the floors were as follows. The joint bounds are 24 on 24 cuts and 0 on the other 25. The earlier floors are 28 on 12 cuts and 16 on the other 37. No point of the core lies in more than eight of the 24 cuts of the row, and the combined bounds on them sum to 544. So 8b≥544 and b≥68, contrary to b≤64. On the same cuts the earlier floors sum to 480 and the joint bounds to 384, which give only 60 and 48.

## Controls

* The 200787 volumes of the helper agree with an independent enumeration, which expands the product of four linear forms for every echelon basis.
* The divided squares and both multiplication ranks of the helper agree with the definitions on 300 random pairs of polars. The five fourth parts of weight below 32 get the ranks and weights stated above.
* For eight equal polars of rank six the answer is known. The candidates are G and G+V, with all sections zero at cost 128 or all of weight 16 at cost 384. The checker confirms this for the list and for 300 random volumes. It also checks eight equal polars of rank four.
* Fifteen cuts are planted around a random K, with sections of prescribed types. The types are one volume with seven forms ab(cd+ef), eight such forms, and seven or six such forms with one or two forms of weight 28 of either kind among the first two sections. The helper must return the planted signature, at costs 552, 576, 588, and 600. This tests (c), (d), and the choice of the pivot.
* On six cuts of actual records with eight distinct divided squares, the list for (a) and (b) at cost 551 agrees with a direct enumeration in Python. Three have signatures within the cap and three have none.
* On two cuts of actual records the helper runs (d) with t=6 on every 64th plane without the plane test. It aborts if a plane that gives a candidate fails the test, or if a section with nonzero fourth part and w at most 24 fails it.
* The multiplier test is run on the two small systems of the earlier note. At the certified step the stored row must fail for the earlier floors alone and for the joint bounds alone, and must fail from some bound above b on. It fails from 68 on.
* The checker fails if a record is left, if the recomputed list differs from the [stored list](joint656hi_survivors.txt), which is empty, or if the recomputed rows differ from the stored ones. A stored row that certifies nothing is therefore refused.
* The joint floor alone leaves three steps, and a first version with costs up to 551 left 140. So the tests can fail.

## Verification

Run with NumPy 2, GNU C++17, and assertions enabled. The script **bash verify_656hi.sh** runs this check after the classification and the phase calculations. The joint comparison takes about 14 minutes on one core, and the whole script about 20 minutes. The flag **--generate** recomputes the list and the row with SciPy and verifies the inequality in integers before writing them.
