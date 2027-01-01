# Rank eight, weight 960, the common varying line

We finish the 0A/0A case of [the varying matrix comparison](mv8.md). Use its units, with ceiling 2992. Both matrices take the form t uv for three internal bits u,v,w and a nonconstant index bit t, possibly complemented between the two maps. The zero half is t=0, the A half is t=1 for the relevant polynomial. Denote by n=56 or 64 the active count on the F zero half and m=120−n the count on its A half. Write Q for the polar on the common seven-dimensional direction and use L_u,L_v,L_w for the three labels with subscripts F,J understood. The scalar λ on A is L_w. Set D=B+L_u L_v. On A, with λ=0, the wrong constant is detected by D and costs fourteen extra. We refer to the 25 rows printed by [the check](check_mv8.py) for d=1, r=3, h=0 and both images containing zero.

## Additional tests

Use the following conventions for the table.

* When the price for an affine λ in F was computed, the minimum of five per active cell on the A half uses λ=0. The other possibilities are costlier. With K from the parity comparison constant within each class, a nonconstant affine λ on A has p≥24 inactive ones and q≤40 active ones. The cost is at least 7p+5m+q or 7p+11(m−q) according to K. Using p+q=64 gives at least 112 beyond 5m (when m=56 the sharper p≥32 holds). If K varies on the residual space, add at least 6·24 on the zero half and on A still use 7p+5(m−q), losing at most 32 compared to 5m. For λ=1 the increase over 5m is at least 7(128−m)−5m = 128 or 224. For λ=0 any nonzero P parity on the A half would cost at least 144 in addition. In these statements the zero-half charge of 14 per μ≠T remains available.
* When λ_F has polar Q, an affine departure of λ_F from T costs at least 64·5 on A. This uses the inactive price seven and active price five. The basic comparison for this case charged nothing on A above the inactive matrix baseline.
* On A use the constant tests from [the preceding proof](mv8.md). The residual quartic of D equals that of C plus the product of the two label polars. If their span includes Q, or has dimension at most one, this product is Q∧R for some R, so the quartic is nonzero. In this case when λ_J has polar Q the additional J charge is at least 28 from (1+λ_J)D. When λ_J is affine the total above matrix baseline on the half is at least 112, increasing to 224 if the product vanishes. The 224 has already been charged when the polar dimension is one. Any nonzero affine λ_J costs at least 448 on the half. When one of the two polars has rank two, the product is either zero or has a linear factor. This cannot equal the restricted C either, as its restriction to any hyperplane in the six paired variables of Q has nonzero degree four.
* An additional F comparison applies on A when λ_F is 0 or T and the product of the two label polars is Q∧R. Suppose the parity of P is zero throughout the active part of A. The coefficient of uv in P (set w=0) has the form D+H with H of degree at most two in the seven residual variables. Indeed expanding twice the sign gives B+L_uL_v+L_u+L_v up to a constant and the contribution from the uv coefficient of X after subtracting its fixed residue and dividing by eight. The latter is quadratic or lower by higher-order divisibility. Thus D+TH has nonzero quartic by the same Q∧R test. Its weight is at least eight and at least two of these points are inactive, by applying the degree-six test to (1+T)D. An active one costs at least twelve by the parity charge since P has even weight and is nonzero. An inactive one costs fourteen. This gives at least 100 above the frequency and baseline charges. A nonzero affine parity on active A would already give at least 144 by support size.
* For a nonzero internal frequency b write U_b for the normalized internal coefficient of X, and V_b for that of Z. Then

      ∑(U_b²+V_b²)=16384.

  This uses the 256 x frequencies with squared coefficient sum 1/4 per pair. Both U_b,V_b are integer-valued. In fact an internal coefficient on j variables in X or Z is divisible by 2^j, using the internal degree bound two modulo eight, linear divisibility by two and quadratic divisibility by four. Taking an internal Fourier coefficient of a monomial divides by 2^j up to sign, or gives zero. In residual order k≥1 the resulting integer coefficients are divisible by 2^(k−1) by Walsh expansion. For X+Z these divisibilities improve by a factor of two. Consequently U_b,V_b have affine parities with the same linear part. Wherever U_b is even on a whole half, U_b/2 modulo two has degree at most two there. The statements on U_b alone also hold at b=0.

## Residual polar dimension two

We first remove all twenty rows in this dimension.

**λ of polar Q.** All rows with price 2968 fail by the further 28 on J. The price-2856 row has n=56. The additional J price leaves 108. Thus λ_F=T on A and the parity test on F there costs at least 100 by the additional comparison. Choose the internal basis so the residual polars of L_u,L_v,L_w are a rank-two form, zero, Q respectively. This uses a change on u,v and addition of multiples of L_w by shearing w, allowed by the projected pairs (1,2),(2,1),(3,0). On the F zero half, at most (168+8)/14 inactive positions can have a nonzero label. Hence L_v=0 and L_w=T since any nonzero affine difference has at least 32 inactive ones. The rank-two L_u has weight 32, since weight at least 64 gives at least 28 inactive ones by the scalar counts at pair (1,2). It has at least twelve inactive ones, so on at least 36 active positions the label is precisely w. The frequency w then has magnitude one on those 36 and magnitude 1/2 on all 64 active positions of A. The common peak comparison with weights equal to the magnitudes gives

    18·52−128√52 > 8.

This uses the frequency terms only and exceeds the remaining allowance.

**Affine λ with nonzero quartic on J's A half.** All rows of price at least 2884 fail since the new J charge of 112 suffices. In the rows 2784 and 2856, the two-dimensional polar span includes Q. The increase of 112 for affine λ_J leaves at most 96. Thus λ_F=0 on A by the first test. The additional constant and parity test adds at least 100, impossible.

**Affine λ with vanishing quartic on J's A half.** Every row with a rank-two polar in the span has already been handled, since a basis containing it gives the same exterior product. The only remaining profiles have the three nonzero polar pairs all (2,1). Here n=56 or 64, with prices 2952 or 2912 respectively. The J zero-half price 1008 assumes the minimum union of 72 for L. The F zero-half price is 280 or 224. Both affine λ on A must vanish by the allowances 40 or 80. On the J zero half L_w vanishes, since its being nonzero affine would give a union of at least (6·48+64)/4=88. On the F zero half it also vanishes since 24 inactive departures cost 336. For F write the three nontrivial labels on u,v as R₁,R₂,R₃=R₁+R₂. Then

    # discrepancies μ≠T = (∑ wt(T+Rᵢ) − n)/2.

Each of the three weights must be 32 since the next weight is 64. Hence T has the form α+β+γ on this half, where α,β,γ are products on three independent pairs of affine coordinates by equality of ranks. In particular n=56, with allowance 40.

On the J zero half each nonzero projection has weight 48, since any increase by 16 would add at least 8·14. These three projections are therefore α'+β', β'+γ', α'+γ', using independent affine shifts of the same pairs. Indeed minimum-weight rank-four functions depend only on their two pairs, with unique shifts of the linear terms to give the minimum. The relation among the three forces agreement on each common pair. Write s for the residual radical bit. Now D_J vanishes on A by the degree-four minimum weight eight and the allowance. Its restriction on the zero half is thus of degree at most three. Its difference along s there has quadratic top

    Q + c₁ polar(L_u) + c₂ polar(L_v)

for two scalars. To see this, differentiate D first in the class bit and then in s. The contribution of C is Q since s pairs with the class bit. The product of labels contributes the stated combination since both residual polars kill s. On the set where α'=β'=γ' this difference is consequently their common value plus an affine function. It cannot vanish everywhere there. The points with all three products zero span the six-space, and there is also a point with all products one. At a nonzero difference we have a J constant error costing 28 on the zero half since the label is zero. Only 12 units remain.

On the F zero half the label vanishes at exactly two active indices, where all three products are one, and is nonzero at eighteen inactive indices. P has even weight on every active cell of the zero half since otherwise the affine parity would incur at least 6·24. Thus U₀ is even on the whole half, by the ideal even coefficient for an affine internal sign, the parity comparison and the affine parity of U₀. On active points U₀/2 modulo two is the indicator of a zero label unless some gX is intermediate between the extremes 18 and −14. Indeed at the extremes X=18g modulo 32 and an intermediate value costs at least seven units of active defect, or at least six beyond the frequency comparison if P=1. For gX=2 the residual cost after keeping the frequency term is 8, from (324−4−4·16)/32. At most two such points are affordable. On the inactive zero-label positions F must vanish since a wrong constant costs 28. There U₀/2 is zero modulo two if all X are ±16. Each departure costs at least 192/32 except for the already charged origin, so at most three cells can deviate. Thus U₀/2 modulo two has weight at most 2+18+2+3<32. Being quadratic or lower it vanishes. Both active zero-label positions now need intermediate values. Each costs at least eight extra, since a point with P=1 needs a second P point in its cell. This is impossible.

## Residual polar dimension one

The 2968 row with affine λ fails since a nonzero affine λ_F on A exceeds the allowance and otherwise the two inactive constant errors there cost 28. In the other four rows the nonzero residual polar is Q. We will use one additional energy inequality. In an active cell let U denote the actual coefficient at a fixed internal frequency and u the ideal coefficient from 18g. If e is the sum of 324−X² in the cell divided by 32, then

    u²−U² ≤ 32e.

Indeed |u−U|≤e by the pointwise inequality and |u|≤18. For |u−U|≥4 the loss is at most 32|u−U| by the difference of squares. Otherwise it is at most 128 and every positive e is at least four.

### λ of polar Q

The two rows have allowances 472 or 416 for n=56 or 64. Add multiples of u,v to w so the other two labels have zero residual polar. On the J zero half any nonzero affine component there would raise the union to at least (64+56+56)/2=88 and add 448 beyond the price 784. This and the mandatory 28 extra on A are impossible. The labels there thus reduce to the w component. The extra J price on the zero half is at least 56 since (1+L_w)B has at least two ones.

On the F zero half L_u,L_v,L_w+T must vanish. Any affine departure would already cost 14·32 or 14·24 in the respective two rows, too much with the J increases. This gives at least 56 extra on the F zero half by the inactive constant comparison. On A, λ_F=T is now forced since an affine discrepancy adds 320 and the frequency w already gives an extra 18n−128√n>50 on the zero half.

Thus L_u,L_v in F are both t times affine forms, so their product has degree at most three. The constant discrepancy D retains the full quartic. On the inactive set it has at least ten ones, costing fourteen each and a further fourteen on at least two on the zero half. Including the 84 extra from J, the remaining allowance is now 220 or 164. The frequency w has magnitudes one and 1/2 on the two active parts, so setting M=n+m/4 gives the charge 18M−128√M. This excludes n=64 and exceeds 209 for n=56.

For n=56 the latter bound leaves at most one P point on the entire active set. Thus U_w has parity zero on the active zero half and parity one on the active A half except possibly one index. Indeed whenever P vanishes the actual coefficient differs from the ideal one by an even number. These parities hold on both whole halves since an affine difference has at least 24 active ones if present. Thus V_w also has nonconstant parity and contributes at least 128 to the common energy 16384. On the active indices alone the ideal squared sum of the w coefficients is 324·72=23328, but the actual sum is at most 16384−128. The energy inequality now requires (23328−16384+128)/32=221 units, exceeding 220.

### Affine λ

Change bases in u,v so just the u label has polar Q. At n=56 or 64 the allowances are 320 or 304. On the J zero half the other labels vanish by the union estimate just used. Similarly on the F zero half the only label is L_u=T. This gives extra constant prices of 56 on each zero half. On the J A half the affine λ must vanish since otherwise it costs 448 instead of 224. Thus L_w in J vanishes globally and in F is affine and zero on t=0. It is constant on t=1.

Suppose first this constant is zero. As before the F constant correction on the inactive set costs at least 168, since the v label is t times an affine form and the product L_uL_v has degree at most four. To justify the quartic top here, first clear the v label by shifting u by this affine form. The new B is B+ℓ L_u, where L_v=tℓ. It has top C and equals D on A. On the zero half its inactive values also coincide with B because L_u=T there. The affine shift preserves internal Fourier magnitudes.

There are two simultaneous frequency estimates. Use frequency u with weight one on the active zero half and 1/3 on the active A half. The magnitudes are one and 1/2 respectively. On the latter cells use frequency zero with weight 2/3. The two weights on any cell total one so the mean inequality applies by convexity. This gives at least

    18n+3m−128√(n+m/9) + (6−4·4/9)m.

The zero-frequency term uses 8√(l·4m/9)−4l≤4·4m/9. The bound exceeds 450 in both rows. It replaces the earlier 5m price, while at most 416 is available including that price after the mandatory 56+168 on J and F. This is a contradiction.

Finally let the constant be one. The increase over 5m is 128 or 224, so only n=56 remains. Retaining the 56 additional constant units on each zero half gives at most 80 units for active defect and any further losses.

Let U be the u Fourier coefficient of X on t=0. It is even there. Indeed on active points it has ideal parity zero unless P is nonzero, and a nonzero affine parity would require at least 24 P points, each costing six. The quadratic or lower function U/2 modulo two equals T on this half. To see this, any intermediate active value of gX costs at least seven, and at the two extremes X=18g modulo 32 so U/2 is odd. At inactive positions with F=0 the coefficient U/2 is even if all X equal ±16. Departures cost at least six except for the retained origin. Finally there are at most four positions with F=1 here since two are already counted and any others cost 28 each. Thus the discrepancy has weight at most 4+1+⌊80/6⌋<32 and vanishes.

The 128 normalized Fourier coefficients of U in the seven residual coordinates are in {0,±1/2,±1}, by adding the two corresponding x coefficients. The positions with magnitude 1/2 form a set S. Since U is even, S has even size and xor zero, by taking the constant and linear coefficients in its integer Walsh expansion. The Gram matrix on S of the seven coordinates has rank six, as its off-diagonal entries give the quadratic coefficients of U/2 modulo two and its diagonal vanishes. Hence |S|≥8 as the constant vector is nonzero in the radical of the affine evaluation space. By the energy inequality,

    ∑ U² ≥ 324·56−32·80 = 15584.

But the full possible energy is 16384, and each half coefficient loses 96 while a zero loses 128. Therefore |S|=8 and every other coefficient has magnitude one.

On the parallel half t=1 the corresponding u coefficient U' has spectrum exactly ±1/2 on S and zero elsewhere. This follows by taking differences of the same pairs. It is even since at all active positions the ideal u coefficient is zero (the sign uses w), and again an affine parity departure is impossible. Thus U'/2 modulo two is a quadratic with the same rank-six polar as U/2. There are 64 active points on this half. The energy concentration already proved leaves less than four defect units for this half, since (324·56−15616)/32=79. Hence U' is zero on all its active points. The quadratic U'/2 modulo two must equal 1+T since its sum with T is affine and constant on the active set, which spans the seven-space. Its energy is exactly 128·8/4=256. All 64 inactive values of U' must consequently have magnitude two.

Yet S has eight points and affinely spans a space of dimension at least six by its Gram rank. The evaluations of affine functions on S therefore span the full seven-dimensional even-weight space, since S has even size and xor zero. The signs of the eight half coefficients of U' have an even number of negatives by evenness of U'(0). Thus they agree on S with some affine character up to sign. Evaluating U' at the corresponding argument gives magnitude four, the final contradiction.
