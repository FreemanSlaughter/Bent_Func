# Weight 1152, one mixed direction through zero on both sides

Use [the triple coordinates](simple.md), γ identically zero and mixed matrices taking values zero and a single rank-one matrix. Normalize the nonzero mixed term as v₁u₁. The two maps can take their values on opposite index halves. We allow either alignment.

Call the halves zero and A for each polynomial. On the F side let n inactive cells occur on the zero half and m=28−n on A. The pair is (12,16) or (16,12). On each half T has rank four. The two available forms up to affine equivalence are a sum of two paired products plus one for twelve inactive, or the sum plus a fifth linear bit for sixteen inactive. Put W=(L₂,L₃) and write e=(1,0). The restrictions of every scalar label to all four halves have the same polar on their common five-dimensional direction.

All costs in this proof are multiplied by 56. The budget becomes 1444. The [exact check](check_line6.py) uses only small integer tables. In each active cell add six whenever H differs from a common K by the quartic argument of [the mixed comparison](mixed6.md).

## The finite reduction

Let I=(i₁,i₂,i₃) be the three half-ranks of H₁,H₂,H₁+H₂ on the common direction. Let R,S be the maximum half-ranks among components of L,W respectively, including all linear combinations. Put c=(0,8,12) indexed by half-rank, and B=(c(i₁)+c(i₂)+c(i₃))/2.

On J the two half baselines are 224 and 448. The following are lower bounds on their excesses.

* On zero use max(84,7B+14Y), with Y=max(B,c(R)), raised to at least 14 if R>S>0. Each H departure costs 21, a nonzero L with H=0 costs at least 14. At least B have H≠0 by summing component weights. If R>S>0 then two independent scalar labels have half-ranks two and one, and their sum at least one, giving at least fourteen in their union. With no departures the quartic restriction gives two constant errors costing 42 each.
* On A use max(56,7(max(B,c(S))+c(i₂))). Each H≠e costs at least seven, plus seven if H₂≠0, and W≠0 at H=e costs fourteen. Even without departures the constant error counts at least twice at 28 each, since the optimum constant is L₁. When B=0 and S=1 or 2 increase the lower bound to 112 or 168, respectively. In fact if H=e throughout, W gives the required losses. A nonzero H₂ would already cost at least 224. If H₁ differs from one on exactly sixteen points then the rank-four case still incurs at least four W departures on the other half since a hyperplane restriction has rank at least two. If H₁ is identically zero there is also enough cost.

Take also the [triple lower bound](z2.md) of 924 in all. Call the resulting bound J. On F use the baseline 7n+14m. For a given half write a_h,b_h for its inactive and active counts with H=h. For the labels L on zero, W on A write x,y for their nonzero counts on the two parts. With b the total active count on that half, these are the additional costs to use.

    Zero   21(n−a₀)+5b₀+6(b−b_K)+14(x−(n−a₀))₊+18(b₀−y)₊
    A      7a₀+14(a₂+a₃)+5b₀+6(b−b_K)+14(x−(m−a_e))₊+14(b_e−y)₊

Here u₁ is bit one of a two-bit mask, so 2,3 have second bit nonzero. These inequalities use the same weights and peaks as in [the constant class proof](fixed6.md). In zero cells with active H=0, the zero-frequency cost of 5 rises to 23 if L=0.

The script enumerates scalar profiles of inactive and active counts on each half. For half-ranks zero and one it lists affine functions and affine corrections of all products of linear forms. For half-rank two it uses all even counts summing to 12,16,20. Both counts are even by degree after multiplication by T. Summing the three scalar profiles for H and halving gives its nonzero counts. Subtracting the appropriate scalar counts recovers the four multiplicities. For the d-bit labels L,W and any tested slope a, use

    4y−ax ≤ (2^d−1)/2^(d−1) · max(4q−ap),

where the maximum is over scalar profiles (p,q) of half-rank up to R or S. This follows by summing all scalar combinations. The two F minima can be taken independently.

The remaining rows all have I=(i,0,i), with H₂ identically zero on the F zero half. The paragraphs below state the other outputs as used, checked by assertions in the script.

## Case i=0

Only two rows survive. For R=S=1 we have n=16, K=e, with six inactive and ten active points having H=e on the zero half. Only six units remain above the terms independent of L there. Thus on the four-flat H=0 every L component must vanish at its ten inactive points, with L nonzero at every one of its six active points. This is impossible. T on the four-flat has rank four by its weight. The only quadratic vanishing on its zero set is zero or T. To see the rank-four assertion when the support of T has size six, note that any nonzero quadratic supported there must weigh four or six. Weight four would require an affine plane in the six-point set. This set contains no affine plane, since in paired coordinates the support of the sum of two products is the union of two triples whose six points form an affine circuit (their sum is zero, so any four summing to zero would force the other two equal). Thus only T can be nonzero, whereas R=1.

For R=2,S=0 the zero half has n=16 and H identically zero. The remaining allowance there is 24 above the base frequency and P charges. Each L component therefore vanishes on all inactive points by evenness. On this balanced five-flat it is zero or T by the graph argument of [the balanced rank-four proof](h1.md). Hence all sixteen active labels are identical. The common-peak bound in place of the zero-frequency baseline adds at least 2(11·16−32√16)>24.

## Case i=1

Here K=e, H₂ vanishes also on the F A half, and the F excesses on the zero and A halves are at least 108 and 64 respectively. This requires J's actual cost to be at most 972 (using the sharper zero bound 128 for n=16). In particular on the J zero half H₂ vanishes and H₁ has weight eight. On the J A half H₂ vanishes and the discrepancy 1+H₁ has weight eight or sixteen. Indeed a nonzero affine second component costs at least 336 on zero or at least 224 on A, and the first component has minimum eight in the relevant discrepancy. The two excesses are at least 168 and 56, leaving at most 76 combined above them.

All W components have polar in the span of H₁. Otherwise such a component is nonzero in at least four positions outside the H₁ support on the J zero half, by summing its weight and the weight after adding H₁, each at least eight. This costs 56. On A the weight-sixteen discrepancy would itself cost an additional 56, while for weight eight the same component argument outside the discrepancy also adds at least 56. Both are impossible.

The following refinements use all degree-two scalar labels h of half-rank one on five bits. On an F half take h=H₁. An affine vector of d bits has a support in the list obtained by adjoining d arbitrary affine supports by union, starting with the empty set.

* On A, W restricts to an affine vector on h=1 by the polar result. Thus with S' an affine two-bit vector support the excess is bounded below by

      7·|h=0,T=0| + 11·|h=0,T=1| + 14·|h=1,[S']≠T|.

  Here [S'] is the indicator. The minimum is at least 128 when m=16, and at least 64 for m=12. This excludes n=12 since 924+7·12+14·16+108+128>1444.
* For n=16 the zero excess can be at most 176. If every L component has polar in the span of H₁, on h=0 it agrees with an affine vector with support S' on the five bits. The following lower bound for that excess is then at least 184 by enumeration over three-bit affine supports.

      c + 14·|h=0,T=0,[S']=1| + 18·|h=0,T=1,[S']=0|,
      c=21·|h=1,T=0| + 11·|h=0,T=1|.

* Thus L₁ must have polar outside the span. The extra cost 56 on the J zero half raises the bound for J to 952, leaving at most 148 on the F zero half. The extra count there on the J side must be exactly four, since this count outside the H₁ support is even and a count of six would exceed the allowance 76. In detail the two scalar weights giving four must both be eight. Hence both L₁ and L₁+H₁ have half-rank one throughout. The check gives |h=1,T=0|=4 and |h=1,T=1|=12 whenever c≤148. In particular c=128. On h=0 any nonzero affine restriction of an L₂ or L₃ has at least two inactive ones (at least six before discarding the four with h=1), impossible with twenty units left. Thus only L₁ matters. For every scalar R' of half-rank one with R'+h also of half-rank one, the last two charges in the preceding display with S' the support of R' total at least 56. This is the required contradiction.

## Case i=2

Here K=e, and H₁ on the F zero half differs from T in fewer than eight places, hence equals T by minimum distance. The bound on J is at least 1008 and the A excess on F at least 84. Thus at most 44 units for n=12 or 72 for n=16 remain for any further losses. On the J zero half H₁ has weight twelve and H₂ vanishes, since sixteen or more nonzero H would add 84 beyond the 252 charged there.

Let r be the dimension of the span of the L components on J's zero half modulo the span of H₁ on that half, as functions. If r>0 each nonzero combination in this quotient is active at least twice outside H₁, by summing two weights at least eight and subtracting twelve before halving. Its cost is fourteen per occurrence. If r≥2 the union has at least four such points. Indeed the count three would require two independent components and their sum to be active twice each there. For each the component and its sum with H₁ have weight eight, so their rank-two polar planes lie in the rank-four polar image of H₁ by rank additivity. Their functions are constant along its radical, as is H₁ by its weight. The union cannot then have size three.

For n=12 this forces r≤1. For n=16 and r≥2, at least 56 units are used. Every L component on the F zero half must vanish throughout the inactive set by evenness, and is therefore zero or T by the same balanced graph argument. The active peak is then common on sixteen cells, impossible.

Finally r≤1 leaves at most two distinct labels on the active part of the F zero half. Indeed a relation modulo H₁ on J gives the same relation up to an affine function on F. A nonzero affine function would cost at least four inactive positions for n=12 or six for n=16. Thus all such relations hold there. When r=0 the peak is common, exceeding the allowance. When r=1, at least 28 units went to the J zero half, and the common-frequency bound on at most two groups, summed by Cauchy, gives at least

    2(13.5s−32√(2s)),    s=32−n.

This exceeds both remaining allowances. The comparisons exhaust the mixed line through zero.
