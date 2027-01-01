# The minimum-192 model at 624

Use [class D](nine624.md) and the notation of [the minimum-192 argument at 608](nine608fg.md), including A for the weight of B at label zero. The residue polars Zᵢ are 0, ab+cd, ef+gh and their sum in the order i=z+2u. The weights are 0,192,192,240.

## Reduction to five phase records

The [phase generator](nine624d_gen.cpp) uses the [two-stage enumeration at 608](phase608.md) with core coordinates z,u,a,b,c,d,e,f,g,h. Include the symmetry exchanging the two five-bit blocks with their labels. The projection now keeps the sixteen cross products between abcd and efgh. The code checks invariance of the projection kernel on the quotient for the chosen generators. Quotienting by contractions and coupling shears, then taking stabilizer orbits on the fibers, gives a cover.

The [section checker](check_nine624d.py) applies the [624 defect inequality](phase624.md). For an unused coordinate and 1024 Walsh magnitudes of 64 it also imposes the [pair moment](typeii512.md) with 40·49 deducted from 8408. Thus e≤min(824−3b,(6448−30b)/9) in that case. For the four nine-bit sections and the 120 eight-flat tests use exactly the incidence calculations at 608. The two rank-four forms use separate sets of four coordinates, and the point multiplicities there are checked afresh.

| Phase cover | Generator test | Four sections | Incidence |
|---:|---:|---:|---:|
|8520|8130|81|5|

All five records have the spectrum above, so 3b+e≤824 gives b+c≤274. Each uses the remaining bit h′ coupled to z. All four phase polars Pᵢ have rank six. The pair differences of Gᵢ=Γ(Pᵢ) have exterior multiplication ranks 9 and at least 22 on linear and quadratic forms. If A>0 the incidence calculation gives c≤210.

## The derivative in h′

All four C sections and the primary B section have the same fourth-part contraction along h′. Suppose it vanishes. Use the [coupled-direction identities](nine544five.md) with Eᵢ,Fᵢ the derivative polars of B,C. Their equations are

    Eᵢ+Fᵢ=L+[i=1 or 3]Pᵢ,      Σ Fᵢ=Z₂.

If A=0 every C weight reaches 64. Two nonzero Fᵢ force at least 2·88+2·64=304 by [rigidity](last448.md). A single nonzero Fᵢ costs at least 96 by its rank, giving 288. Both exceed 274.

For A>0 repeat the stationary comparison in [the 608 proof](nine608fg.md) with j=2. Use half-ranks s for E₀ and rᵢ for Fᵢ, so Σrᵢ≥2. The only changed derivative cost is U₃ since the inactive quotient size there is 136. Take U₃(t)=0 for t≤0 and 68−128/2ᵗ for t≥2. For t=1 use 28 because the two half-ranks are positive with sum at least four. Their two sign sums can reduce 68 by at most 32+8. The checker tries s,rᵢ from zero through four and applies both pair bounds there. With no C section zero the minimum for b+c is 304, and with a zero it is 288. Two zeros are impossible since all Gᵢ are distinct.

Thus the common contraction is nonzero and all five weights are positive. By the last low-weight comparisons of the same proof, a C weight of 32 forces each partner to weigh at least 2(1+9+22)=64, giving c≥224. Without a 32, two weights of 48 would have intersecting factor planes by the common contraction, contrary to multiplication rank nine of their difference. Hence c≥48+3·56=216. Both bounds contradict c≤210.
