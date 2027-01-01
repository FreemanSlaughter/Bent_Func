# Weight 640 with nine-bit section weights 0,192,192,256

Take U0–U13, U5b, U11b and U12b from the [classification](pencil640.md). Use the [notation for B and C](phase576.md), with A the B weight on label 0, β=b−A and dᵢ the C weights on the four labels i=z+2u. Write Zᵢ and Pᵢ for the residue and phase polars on these labels. As in [the 608 argument](nine608fg.md) the fourth forms of the B,C restrictions are

    K+Γ(Zᵢ),    K+Gᵢ,    Gᵢ=Γ(Pᵢ).

## Phase cover and section bounds

The [driver](check_medium640.py) uses the [576 phase generator](check_phase576.cpp) in dimensions at most nine, with derivative symmetries computed from the actual T. For U0 and U2 use the [two-stage generator](medium640gen.cpp) as in [the 624 calculation](nine624d.md). U0 also uses exchange of the two four-spaces abcd and efgh together with z,u. Project first onto products crossing those four-spaces, together with products of i with either space. For U2 use all products on b,c,d,e,f,g,h. As before, check preservation of the projection kernel on the reduced quotient. The preliminary spectral tests use d₀=254 and 274 respectively.

Use the [640 budget](small640.md), scanning even d₀ from 282 to 698. With 1024 Walsh magnitudes 64 and all others zero we have 3b+e≤796 and b+c≤264. In this spectral case if an unused coordinate remains we can scan even b directly using

    144 ≤ e ≤ min(796−3b,(6168−30b)/9).

This uses the [unused-direction moment](typeii512.md), reducing 8408 by 40·56 for the change in the basic defect.

Use [the joint section costs](phase576.md) on every listed nine-flat of zeros, bounding b below by the largest resulting floor and the sum divided by maximum incidence. Then impose [the 120 eight-flat comparisons](nine608fg.md) on labels 1 and 2 using a cap of the largest even integer at most e/3. The four covectors on each label form a basis of its polar image. Check the same incidence counts 15 and 24 and test each possible A as there. Impose the joint section cost of that A on the primary cut z=u=0, using 124 if A is larger since all individual lower bounds have become vacuous by then. For each A retain an upper bound on e. All records surviving these tests have exactly the spectral pattern above.

## Excluding stationary directions

Send U12b and records without a free direction coupled to a nonzero linear function of z,u directly to the [last comparison](hard640.md). For each other record take any such direction h. Write λ for the slope and j for the nonzero label with λ(j)=0. The checker confirms all four phase polars have the same half-rank t=3 or 4. The linear multiplication rank of each Dᵢₖ=Gᵢ+Gₖ is at least seven, except possibly five on opposite pairs with i+k=3 in binary addition, only when t=3 and Z₃ has half-rank w=1.

Suppose the contraction of K along h vanishes. The [coupled-direction argument](nine608fg.md) gives derivative polars Eᵢ,Fᵢ for B,C on the eight-bit quotient satisfying

    Eᵢ+Fᵢ=L+λ(i)Pᵢ,     Σ Fᵢ=Zⱼ.

If A=0 then t=4 costs at least 4·92 in c, and t=3 costs at least 88+3·64 by [rigidity](last448.md), since Zⱼ≠0 forces some C section to vary. Both exceed 264.

For A>0 use s and rᵢ for the half-ranks of E₀ and Fᵢ. Scan these from 0 to 4 with Σrᵢ at least the half-rank of Zⱼ. Use R=(0,64,96,112,120). If all dᵢ are positive, charge A≥max(32,R(s)) and dᵢ≥max(32,R(rᵢ)). At most one dᵢ can vanish by distinct Gᵢ. For one zero require its rᵢ zero. Charge A≥max(64,R(s)), increasing 64 to 88 when t=3 and s>0 by rigidity since K=Gᵢ. Charge dₖ≥max(48,R(rₖ)) for every other label, subtracting 16 from the total if w=1. Indeed weight 32 gives a volume and hence linear multiplication rank five, possible for at most one partner in that case. A zero also costs 32 in e beyond 3c for t=3 and 80 for t=4.

Apply both derivative pair bounds of [the 608 proof](nine608fg.md), replacing phase half-rank 3 by t. For a lower bound v>0 on the half-ranks of both Eᵢ and Eᵢ+Zᵢ use

    U₁(v)=U₂(v)=80−128/2ᵛ,
    U₃(v)=64−64/2ᵛ−64/2^max(v,w−v).

For v≤0 use zero. The inactive counts on the quotient are 160,160,128 and on label 3 the two half-ranks sum to at least w. These are therefore valid by expanding the two indicators as before. For every occurring triple t,w,λ the resulting minimum of 3(A+β)+e exceeds 796, ruling out stationarity.

## Nonzero contraction

Now all four dᵢ and A are positive. Each coupled h gives the same nonzero cubic part for all the section derivatives of B and C. For each subset of two or three nonzero labels compute the rank contribution of shared cubic columns above separate quadratic and lower columns on their inactive sets, exactly as in [the 608 proof](nine608fg.md). The contribution 56 rules out simultaneous vanishing there. If all pairs give 56 charge β≥16, else if the triple gives 56 charge β≥8. Every nonzero product with the inactive indicator costs at least eight by degree five in eight bits.

Apply the following weight comparisons from the [same low-weight argument](nine608fg.md). Here a₁,a₂ denote exterior multiplication ranks of Dᵢₖ on linear and quadratic forms.

* A=32 forces all dᵢ≥64 by the [rank-six invariance test](typeii512.md) or the individual rank-eight bound. This violates b+c≤264.
* If t=4, two weights 32 would share three volume factors by their common contraction, impossible since a₁≥7. Thus e≥128+3·168.
* For t=3 truncate each dᵢ at 64. If A<64 no dᵢ can be 32, by invariance. For A=48 or 60 none can be 48. For A=56 none can be 48 with two independent slopes. With one slope, two 48s at A=56 cannot have a₁=8.
* A weight 32 requires its partner to reach min(64,2(1+a₁+a₂)) by projection along a detecting factor. Two weights 32 require a₁≤5. With two independent slopes a 32 requires its partner to reach 56 when a₁≥7 and 64 when a₁≥8.
* Two 48s require a₁≤8, strengthened to seven for two independent slopes.

Minimize over the truncated weights and compare the resulting e floor with both the incidence cap and 796−3(A+β). In particular in every coupled record reaching the last comparison this argument still requires nonzero contraction, unless it was sent there directly as U12b.

## Reproduction

Run in the degree11 directory with assertions enabled and NumPy 2. The final column is passed to the [last comparison](hard640.md).

    mkdir -p /tmp/medium640
    g++ -O3 -march=native -std=c++17 check_phase576.cpp -o /tmp/medium640/gen
    g++ -O3 -march=native -std=c++17 medium640gen.cpp -o /tmp/medium640/big
    g++ -O3 -march=native -std=c++17 -shared -fPIC phase576bounds.cpp -o /tmp/medium640/lib.so
    python3 check_medium640.py /tmp/medium640/gen /tmp/medium640/big /tmp/medium640/lib.so /tmp/medium640

| Class | Cover | Generator | Defect | Nine-flat | Incidence | Last |
|:---|---:|---:|---:|---:|---:|---:|
|U0|5155|5099|5073|0|0|0|
|U1|64114|54007|51219|599|236|0|
|U2|239071|218846|215470|1490|119|0|
|U3|220620|181294|174918|2653|972|0|
|U4|22696|17187|16429|395|176|0|
|U5|28369|23286|22104|592|168|0|
|U5b|1280670|937824|905986|20774|3334|49|
|U6|82622|59305|57276|1639|539|18|
|U7|26054|17940|17907|262|153|0|
|U8|88700|64237|63596|1441|659|18|
|U9|10151|6558|6518|155|46|20|
|U10|5656|3683|3660|239|68|24|
|U11|25866|17894|17624|1355|298|141|
|U11b|62048|43342|43342|1100|620|5|
|U12|4577|2977|2977|19|4|1|
|U12b|538|312|311|25|11|11|
|U13|14533|9783|9768|735|222|89|
