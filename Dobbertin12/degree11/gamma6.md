# Weight 1152, a nonzero coefficient on the two spare bits

Retain [the triple notation](simple.md) and [the class types](fixed6.md). Assume the class maps are nonconstant and γ is not identically zero in at least one map. Write f for the charged lower bound on the F side including the active defect and the available ρ slack, so j+f≤361/14. We use the peak and P bounds of simple.md.

In type B each active cell costs at least 1/16 since P has odd weight. After completing the u product and centering δ, let W be the remaining linear label in v on that one cell. The sign at zero has magnitude 3/8 when W=0 and 1/8 otherwise. Thus an active cell costs at least 1/16 plus 4.5/28 if W=0, by charging at once 3/56 per P point and the zero-frequency estimate. On the inactive side it costs at least 5/16 plus 1/8 if W≠0.

## Constant γ

If γ_F=1 throughout, f≥28·5/16+36/16=11. Variation on the J side forces j≥16.5 since it has a mixed polar and γ_J=0, or j≥20 when γ_J=1. Thus assume γ_J=1 throughout and γ_F=0. Now j≥20, allowing f≤81/14. This requires some type-zero cells on F. Let d be the dimension of the mixed image of F. Its type-zero flat has at most 16,10,6 inactive cells for d=1,2,3 respectively, and at most four for larger d. Indeed the hyperplane counts are 12,16. The codimension-two counts are 4,8,8,8 or 6,6,6,10. On the four-space of restriction the rank is two or four. In rank two, three restrictions are balanced by varying the two radical derivatives and the total fixes the fourth. In rank four the counts are six or ten. The codimension-three counts are as in [the matrix proof](vary1152.md).

Each inactive nonzero type costs at least 1/4, so d≥3 fails. For d=2 the only possibility is ten inactive zeros and all remaining matrices type A (a type C would occur at least four times on the inactive side). Then f≥5.75 and the slack is below 0.04. On inactive cells H_F has to equal zero for class 0, or the nonzero row of N for class A to attain their minima. On active cells H_F is constant by the P comparison from simple.md, since each discrepancy costs at least 3/28. For clarity the quartics of P with the three v factors still have the same formula. In the expansion a product of δ with a mixed term vanishes, and two mixed terms do not contain three v factors. By the quadratic vanishing property H_F is now also constant on the inactive side, impossible.

For d=1 a nonzero class of type C already costs too much. The F matrices must be zero and α(v)u₁. If the fixed H_F target from P is zero, all active cells cost at least 5/56. Indeed at H_F=0 each has zero-frequency magnitude at least 1/4, and at a mismatch it pays 3/28. Otherwise project H_F by a linear functional equal to one on that target and on (1,0), obtaining a quadratic R. Write n₀,n₁ for the inactive index counts on the two halves and i₀,i₁,q for the counts of R on those two inactive parts and on all active indices. Then

    f ≥ n₀/8+n₁/4+3i₀/8+(n₁−i₁)/8+3(36−q)/28.

On the two five-flats R has the same polar rank. The [five-bit comparison](check_gamma6.py) gives f≥44/7, impossible.

## Varying γ

Both γ are now nonconstant. On F write n₀,n₁ for the inactive counts on γ_F=0,1 respectively. One is twelve and the other sixteen. The baseline

    f ≥ n₀/8 + 5n₁/16 + (32−n₁)/16

is 7.25 when n₀=16 and 7.75 otherwise. Let d be the common dimension of variation of N on a half γ fixed.

If d≥3 the mixed zero set on the γ=0 half has at most four inactive points on F. Thus f≥7.25+12/8 or f≥7.75+8/8. On J the B half costs ten and the other half at least 32/4−4/8=7.5. This suffices.

If d=2 the F zero set contains at most six inactive indices, giving f≥8.5. On J the baseline is 10+7=17. If any class of γ_J=0 has type C or the zero class is absent, this improves by at least one. Thus the four classes there must be 0AAA. We give a surcharge of at least 1/2.

On this J half choose affine coordinates t₁,t₂ for the classes with zero at zero. Either all nonzero classes share the same v factor or all share the same u factor. The minimizing H is respectively (t₁,t₂) in a suitable basis, or (t₁+t₂+t₁t₂,0). Any difference costs at least 8/8 since H is quadratic or lower on five bits. In the first case L must be a multiple of the fixed v factor or it adds at least 8/4. Then the optimal constant bit is this multiplier, with any mismatch costing at least 1/4 even on the zero class. The quartic C on this five-flat has nonzero restriction, giving at least two mismatches. In the second case take v factor t₁v₁+t₂v₂. The third component of L must vanish. The discrepancy t₁L₂+t₂L₁ must vanish by the cubic minimum four, since each occurrence adds 1/4. On nonzero classes the optimal constant then equals L₁+(1+t₁)L₂. This has degree at most three and again mismatches cost at least 1/4 even on the zero class. This proves the surcharge. The same calculation in dimension one, classes 0A with fixed factors, gives a surcharge of at least one. In that case a nonzero L on the zero class occurs at least four times by degree on four bits, and otherwise each of at least two constant mismatches costs at least 1/2.

Suppose d=1. On J the γ=0 classes either attain zero and have other type A, or the baseline is already 18. The extra cost on F from nonzero classes is at least 6/8 for n₀=16, or 2/8 for n₀=12, by the bound ten on inactive zeros. Thus j<18. The J classes are 0A on this half, so j≥10+6+1=17. The images of N on the two γ=0 halves are parallel with the same direction. If F attains zero its classes are also 0A. If it misses zero, every inactive cell on this half costs at least 1/4 and f≥9. Thus F must have classes 0A too.

On J normalize the mixed term on both halves to t v₁u₁ with t affine in x. This is possible by a fixed linear shear of u by v, using the u product on γ=1 to align the mixed classes with those on γ=0 and translating v affinely in x to restore δ. On γ=0, H₂=0 throughout, since otherwise at least eight occurrences cost at least 1/4 extra each and J costs at least 18. Thus H₂ is affine on γ=1. There complete the u product in a cell, giving the residual label

    W=L+t H₂ e₁.

It is quadratic or lower on that half. If nonzero, it adds at least 8/8 over the type-B baseline, so j≥18. Otherwise B_J+H₁H₂ still has a nonzero quartic on this half, giving two or more mismatches at cost 3/8 each. Hence j≥17.75. The allowance above f=8 is below 0.04. Thus the P comparison on non-B cells forces H_F constant on the active part of γ_F=0 and equal to (t',0) on the inactive part for a nonconstant affine t' there. This is impossible since T has rank four on that half. Its product with any affine form having the linear part of t' has a genuine cubic term.

## Variation in γ alone

Now d=0. A constant nonzero mixed class on the J zero half gives J at least 19. Type C gives 22 and type A adds at least one above 18 by the optimal-label and constant comparison on five bits. Thus it must be zero. By a fixed shear and translation as above put N=0 on both J halves. Write L,H for these normalized J labels.

On γ_J=0 nonzero L costs at least two beyond baseline, nonzero H at least three, and when both vanish the quartic constant adds at least 1.5. On the other half a nonzero L costs at least one. These facts give j≥17 if either H or L has nonzero polar on the common five-space. Indeed for L nonzero polar both halves contribute. A component of rank four gives j≥18.5 by weight twelve on both halves for L, or by the zero half alone for H. If both have zero polar then j≥16.25. Indeed L,H on the zero half either vanish or cost at least four, and on the B half either L costs at least two or the constant after completing the u product has a nonzero quartic and costs at least 3/4.

If F has constant nonzero mixed class on its zero half, f≥9, hence j<17 and the J labels are affine on both halves. F's labels also have this property even if F uses a different shear to normalize its own B half. To check this, before any further shear the common normalized quadratic parts of L,H on the five-space are zero, since class matrices on each half are constant and all changes on individual halves are constant linear or affine substitutions of internal bits. A separate constant shear or translation on that F half preserves affineness. On the F B half a vector W of affine labels has active nonzero count at most three times its inactive count, by summing scalar counts. Therefore the extra 1/8 on inactive nonzeros and 4.5/28 on active zeros add at least (32−n₁)/24≥2/3, impossible.

Both F and J now have zero classes on their γ=0 halves. The same shear can normalize both B halves to N=0 since the class images agree. The polar parts on the common five-space of the two sets of labels agree. The following details complete the count.

* If any polar has rank four then j≥18.5, leaving only n₀=16 with less than 0.04 extra. Inactive labels on the F zero half vanish. A scalar quadratic vanishing on the zero set of this balanced rank-four restriction equals zero or that restriction. Indeed write it in four paired variables and one linear radical bit and eliminate the latter on the graph, as in [the balanced rank-four proof](h1.md). The active labels are therefore constant and a shared peak of 3/4 on sixteen cells costs more than the allowance.
* If there is a nonzero polar but no rank four then j≥17. On the F zero half the inactive increment from H_F is 3/8 per nonzero occurrence and active cells with H_F=0 cost at least 5/56. The active nonzero count of H_F is at most three times the inactive count plus zero if n₀=16 or twelve if n₀=12, by the five-bit scalar comparison and summing the three components. This adds at least 16·5/56 or 8·5/56 respectively. On the B half the active nonzero count for L_F is at most three times its inactive count plus eight if n₁=12, or plus zero if n₁=16. For the first assertion, a linear space of alternating forms on five bits of rank at most two can have several independent members. Here j<18.54 by the budget, and if L has two independent polar components then it is nonzero at least twelve times on each J half, giving j≥18.5. The latter case can be excluded by the same constant-label argument as in the first bullet. Thus at most one L polar remains, and only half of the scalar masks can incur the additional eight. This gives an extra at least 12/24 or 16/24 on the B half. Together these exceed the budget.
* Finally all polar parts vanish. On the F B half the affine comparison gives an extra at least (32−n₁)/24. On the zero half let R count the inactive positions where any of L_F,H_F is nonzero. Each costs at least 1/4 extra, and at least 32−n₀−3R active cells have both zero, each costing 11.5/28. Hence the increment is at least (32−n₀)/12. If n₀=16, the active to inactive ratio for affine forms is at most 10/6, improving this to 16·6/40. Along with j≥16.25 and the baseline 7.25 or 7.75 this gives a contradiction in either case.

This excludes all cases involving a nonzero γ.
