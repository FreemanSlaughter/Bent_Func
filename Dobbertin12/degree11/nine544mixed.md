# Only one possible phase at 544

Continue [the five-phase argument](nine544five.md). We prove c≥208. This excludes the four mixed phases entirely, leaving only g=244977920 with c in 208,210,212,214.

The [checker](check_nine544mixed.py) confirms the following on each of the five records. All Pᵢ have ranks at least six and on every cut the four Γ(Pᵢ) are distinct. The masks n with the following property span all three x covectors. For every pair i,j in opposite u levels, the exterior multiplication ranks of D=Γ(Pᵢ)+Γ(Pⱼ) in degrees one and two are nine and at least 26, respectively. Call these masks good.

Suppose c<208 and consider a good cut. We claim contraction of K by h is zero. Otherwise the four C fourth parts have the same nonzero contraction, and all four weights are positive.

* If one weighs 32 its volume has a factor nonzero on h. Restrict to each level of this factor. The fourth part of either C word across from it is then D projected modulo that factor, of multiplication ranks eight and at least 18 on eight variables. Indeed D ignores h, so adjoining the factor as ninth variable increases its ranks by one and eight. Each level costs at least 36. To see this, evaluations of constants, linears and quadratics on the support span at least 1+8+18 by pairing successively with degrees four, three and two to read out the fourth part. The constants and linears give nine independent vectors orthogonal to this span by degree. Thus both opposite words cost at least 72 each, giving c≥208.
* Otherwise at least three words weigh 48, so two occur at opposite u levels. Each of their fourth parts has the form abQ for independent factors a,b and a rank-four Q modulo them. When h is detected by the factor plane, take a(h)=1, b(h)=0. The contraction is b times a rank-four form modulo b, with unique factor b. This follows by taking the other basis covectors to vanish on h and writing Q without a,b. If h annihilates both factors, the contraction is instead a decomposable triple containing both. Thus equal nonzero contractions force a common factor in the two fourth parts, since in the decomposable case their factor planes in a three-space intersect. This contradicts the first multiplication rank of D.

Consequently the contraction by h of the fourth part of B₀ on ten bits vanishes modulo each good mask. It is a cubic exterior form divisible by three independent x masks, hence zero or the x volume. It therefore vanishes modulo every x mask.

The earlier derivative test now gives mₙ≥64 on all cuts, so b₀≥112, β≤321−112−176=33 and c≤201. Choose a cut with mₙ≤4b₀/7≤4·137/7<96. Then E₁ has half-rank at most one. At least one of E₂,E₃ is zero modulo its respective Zᵢ. Indeed otherwise the inactive cost at label 3 is at least 16 and that at label 2 is at least 24. For the latter, E₂ and E₂+Z₂ both have half-rank at least one, with one at least two since Z₂ has rank six. Thus the two sign sums cost at most 128 and 64 in the indicator expansion, giving 72−(128+64)/4=24.

Choose i in {2,3} with Eᵢ zero modulo Zᵢ. Then F₁+Fᵢ=Pᵢ+Eᵢ+E₁ has half-rank at least two, as Pᵢ+Eᵢ is one of the four polars. The complementary pair has the same bound by adding X. In each pair either both weights are at least 64 or one is at least 96. The first possibility gives c≥128+96, impossible. Thus each pair contributes a word of weight at least 96. Both other words must vanish since c≤201, contradicting distinct divided squares.

Run with Python 3.10 or newer and NumPy, assertions enabled.

    python3 check_nine544mixed.py
