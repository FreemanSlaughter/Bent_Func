# Five coupled phases at 544

Use the [notation and list](nine544.md) after [removing the unused case](nine544unused.md). For all five phases the spectrum has magnitudes zero and 64, so

    b+c+2j/3 ≤ 321⅓,     β≥8.

We show that all mₙ≥56, and on cuts containing rank eight, mₙ≥64. Thus 176≤c≤214 for g=244977920 and 176≤c≤206 for the other four, each having four cuts containing rank eight. These are necessary bounds only.

## Direction coupled to u

On a cut write m=mₙ and X for the volume of the two remaining x coordinates. The four T polars are Z=(X,0,X+Y,Y). The free direction h coupled to u lies in every restricted phase radical. If contraction of K by h is zero, the derivatives of B and C along h on the four sections are quadratic or lower on eight bits. For B the extra δY term is independent of h. As in the [common radical argument](class0.md) their polars Eᵢ,Fᵢ satisfy

    Eᵢ+Fᵢ=L+uPᵢ,       Σ Fᵢ=X.

Here L is common. Indeed 2T is independent of h, and the terms of degree three involving h from the two lifted words after division by four differ by coefficients independent of the two labels. Summing the four C derivatives kills the lifted contributions by divisibility in degree five. The sign contribution sums to P₂+P₃=X. The same formula holds for another coupled common radical direction with u replaced by its label slope throughout, including inside the polar sum.

For 0<m<64, E₁=0 by the quadratic minimum. Let dᵢ be the four C weights, rᵢ upper bounds for the half-ranks of Fᵢ obtained using thresholds 64,96,112,120. Require Σ rᵢ≥1. For i=0,2,3 the half-rank of Eᵢ modulo Zᵢ (minimum after adding zero or Zᵢ) is at least that of uPᵢ modulo Zᵢ minus rᵢ+r₁. Also use that of uPᵢ+X modulo Zᵢ minus the two complementary r bounds.

For such a lower bound t the respective inactive B weights cost at least

    max(0, Aᵢ−128/2ᵗ),    (A₀,A₂,A₃)=(96,72,80).

Indeed count derivative ones on the inactive part of the quotient by expanding the two indicators. The inactive counts are twice Aᵢ and each of the derivative and derivative plus T has sign sum bounded by 256/2ᵗ. Count the last two costs at least eight in total. The [checker](check_nine544five.py) tries each m=32,48,56,60 taking the smallest allowed dᵢ at each rank threshold and at zero by the [individual comparison](planes448.md). These minima suffice because reducing d within its threshold preserves the derivative test. With the budget 321 it leaves only m=32 with every dᵢ≥64.

## The two smallest inactive weights

For m=32, a dᵢ below 64 forces contraction of K by h to vanish by the [invariance test](class0.md) for rank six. For rank eight the individual comparison already forces dᵢ≥80. Thus m=32 implies c≥256. For m=0 all fourth parts are divided squares, so c≥280 by [rigidity](last448.md) and Σ Fᵢ=X, or c≥312 for mixed cuts by two weights at least 92.

Suppose c≥256. Then b₀≤57. If all mₙ are positive they must equal 32 since their sum is 4b₀≤228. Then b₀=56 and c=256 by evenness. Each nonzero x carries eight B ones by inversion of these seven plane sums (or sum the four planes containing that x). On each plane B is a minimum quartic, hence an affine five-flat over the four x labels. Consequently each fiber is a coset of the same three-space since every pair of nonzero x lies on one plane. Its offset modulo that space varies affinely on every such plane. This offset extends affinely to the full triple. Indeed its value at zero must be the sum on any three nonzero points of a two-dimensional linear subspace, and these sums coincide since the symmetric difference of two such triples is a plane avoiding zero. Thus B₀ differs from the indicator of an affine six-flat only at x=0, where the difference is affine by degree four. On the active seven-flat x=0,u=0 correlate Y₀ against this affine sign. The absolute correlation is at most 512 by restriction, but at least 6·128−8j−12·8 by the eight exceptions, so j≥20, impossible.

If any mₙ vanishes then c≥280 and b₀≤33, so all positive mₙ equal 32. In a phase with mixed cuts each such cut gives c≥288 even with mₙ=32, hence b₀<32 and all cuts vanish. In the uniform phase one of n=1,2,3 must vanish since each point of B₀ with x≠0 lies on at most two of these planes. In both cases some vanishing cut has all ranks six and a free direction coupled to n·x. Add it to h to obtain a direction with polar sum X+Y of rank six. By rigidity and the quadratic weight thresholds one varying section alone costs at least 112 and two varying sections cost at least 88 each. Thus c≥304 and all mₙ vanish. Now B₀=δ times an affine word and the same correlation gives j≥32, again impossible.

## Excluding 48

For 48≤m<64 the contraction of K by h is nonzero. No dᵢ can vanish by the individual comparison, and none can be 32 by the same invariance test or rank-eight bound. At m=56 or 60 a mixed cut therefore costs at least 2·48+2·64=224. But b₀≥7·48/4=84 gives c≤228.

Suppose m=48. By Kasami–Tokura, K has two independent factors a,b. Every dᵢ below 60 has a fourth part with at least one factor. On a rank-six section let Wᵢ be the image of Pᵢ. Then all factors of both K and K+Γ(Pᵢ) belong to Wᵢ whenever both have factors. Indeed if one factor lies outside Wᵢ, project modulo it, preserving Wᵢ. The other form becomes Γ(Pᵢ), impossible since this divided square has no linear factor. This last fact follows by restricting the rank-six polar modulo one covector, leaving rank at least four. The two factor spaces meet trivially. As h annihilates Wᵢ, all factors divide the common nonzero contraction of degree three, so the other form has at most one independent factor. In particular no rank-six section can cost 48 and all cost at least 56. Mixed cuts at m=48 would cost at least 2·56+2·76, already impossible.

Thus if any mₙ=48 we have c≥224 and b₀≤89. The four mixed cuts when present each require mₙ≥56, giving 4b₀≥4·56+3·48>356. In the uniform phase some n among 4,5,6,7 has mₙ=48 by the same count. On that cut at least three dᵢ equal 56, since two weights of 60 would give c≥232.

Choose those three indices. Their respective factors belong to a common coset l+⟨a,b⟩ by the common contraction, a nonzero multiple of abl. Hence a,b,l lie in the intersection of the three Wᵢ. The checker tries each plane ⟨a,b⟩ there and each possible l outside that plane, chosen as the first of the three factors. Choose a vector v annihilating a,b with l(v)=1. Project Γ(Pᵢ) for that first index to the covectors annihilating v by replacing l by zero. The result K′ equals the projection of K, so has factors a,b. Moreover K+K′ is divisible by abl. Consequently K′+Γ(Pⱼ) still has a factor in the stated coset for each of the three indices. The checker finds no such choice.

Thus every mₙ≥56, giving c≤214 by summation, β≥8 and even c. Now every mixed cut requires mₙ≥64 by the cost of 224 above. Summing again gives c≤206 for the four phases with mixed cuts. Run with Python 3.10 or newer and NumPy, assertions enabled.

    python3 check_nine544five.py
