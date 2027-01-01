# A global paired coefficient at balanced weight

Consider [the balanced varying case](balvar8.md) with both uv coefficients zero. Instead of fixing a matrix class, use all nine bits y=(x,z) and write

    F=A+P u+R v,       J=B+L₁u+L₂v.

The scalar projections P,R,P+R are quadratic or lower on nine bits and have the same polars as their counterparts in J. For each projection let i,k denote its half-rank and that after adding T=q+z.

**Claim.** It is impossible to have i≥2 and i+k≥5 for all three projections. Consequently in variation dimension two at least one global projection must have rank two. Indeed every projection there has a nonconstant coefficient of z. Eliminating z with its partner shows i,k equal one plus the two half-ranks restricted to the corresponding direction hyperplane of x. Their sum is at least five since q restricted there has rank six. In particular the two free residual polars cannot be independent.

## Numerical comparison

Use scalar rows ik.p.n with inactive and active counts p,n. The normalized biases of a projection and its sum with T are (256−p−n)/256 and (n−p)/256. Each is zero or has magnitude 2 to the negative corresponding half-rank. When i+k=4 at least one bias vanishes, by rank additivity and the balance of T. On any triple summing to zero enforce the count triangles and perimeters on the two parts and the rank triangles after adding T to zero or two entries. In each rank equality, two nonzero biases of the summands with disjoint polar images multiply to the bias of the sum.

Use the [parallel-plane test](plane1088.md) on these nine variables. In detail let M₀,M₁,M₂,M₃ be 0,P,R,P+R. On the active set the uv coefficient of π=(X−2g)/8 modulo two, for g=(−1)^F, is PR+U with U quadratic or lower. Its counterpart Y from the integer uv coefficient of Z divided by eight has the same polar as U. This uses the [coefficient divisibilities](const960.md), as both F and J are affine on u,v.

Set Wᵢ=U+P+R+Mᵢ. Group i=0 is the zero label, and i>0 is the nonzero label where Mᵢ=0. The active weights of 1+W₀,W₁,W₂,W₃ are the group sizes with a common set of t=wt_{T=1}(PR+U) points toggled. Require each resulting weight difference to equal t minus twice a feasible intersection size. On the inactive side, if Δᵢ is the difference between the weights of Wᵢ and Mᵢ, the number of W₀ ones in group zero is e=ΣΔᵢ/4. In group i>0 it is e minus half the sum of Δ terms other than 0,i. Require all these counts to be feasible.

Write m(i)=256−256/2^i. The base j floor J₀ is the sum of m over the three M half-ranks divided by eight, by counting each nonzero label twice. Use the following further charges.

* Include a quarter of the inactive nonzero-label count and H'(s)/56 for the active zero group of size s. As in [the class comparison](balzero6.md), H' uses the chord bound on the mean absolute transform instead of √s in H. The signed set has xor zero since it is defined on nine bits by three quadratic conditions. Equivalently its eight-bit graph indicator has degree at most six.
* Add 3/14 per active toggle and per inactive W₀ one in group zero. Each forces at least one parity error, or in the latter case an entire inactive F error cell.
* Let m' be the sum of m over the four W half-ranks. Add (3/14) max(0,m'/4−2J₀). Indeed if l counts nonzero J labels then j=l/4+wt_{L=0}(B)/2. The average weight in Y+span(L₁,L₂), counting multiplicities, is l/2 plus the number of Y ones at zero labels. Thus at least m'/4−2j such ones occur with J identically zero, each forcing a parity error of (Z−r)/8. The total including j increases with j.

Enumerate sorted M rows and all compatible W rows, comparing to the ceiling 3128/28 in units of 1/504. The [check](check_balzero9.cpp) has one surviving assignment.

    c++ -std=c++17 -O3 check_balzero9.cpp -o zero9
    ./zero9

    M₁,M₂,M₃     23.80.112  23.80.112  41.56.184
    W₀,W₁,W₂,W₃  41.56.184  23.80.112  23.80.112  04.0.0

## The last assignment

We have U=0. The quadratic bits P,R have weight 192 each and disjoint four-dimensional polar images by rank additivity. They depend on separate four-bit blocks and are minimum words there, each a translated sum of two pairs. The rank-two bit W=T+P+R has weight 128. The active group P=R=1 has size 20, forcing at least 20 parity errors. Charge these directly at 1/4 each by 324−X²≥224π. With J₀=78 and inactive charge 27, this leaves at most 12/7.

Modulo sixteen write the integer u coefficient of X as 4P+8D. Then D has degree at most four with top the volume on the P block. Indeed in the integer lift of P the degree-four contribution modulo four is twice its divided square, while the u coefficient of X has degree at most three modulo sixteen. The integer uv coefficient is zero modulo sixteen by U=0.

The word (1+P)D has degree at most five since its possible degree-six term vanishes. Each one costs at least 3/14 from the remaining allowance. On an active cell the u derivative of π is one, and on an inactive cell a setting of v makes F=0 and forces a parity error in X/8, unless F=1 throughout, which costs more. The minimum nonzero weight is sixteen, so D vanishes wherever P=0.

Consequently D restricted to P=1 is a function of the P block plus an affine bit of the remaining coordinates. Indeed differences of two rows in the P block have degree at most two and vanish on the ten zeros of P, so are zero or P. This last fact follows by testing the origin, four coordinate vectors, cross-pair sums and all-ones vector in paired coordinates. The coefficient multiplying P can have degree at most one in the other variables since the only quartic is the volume on the P block. Each row has odd weight on the six ones of P, again by that volume coefficient.

On the 92 active indices with P=1,R=0 test the u frequency against the sign of 1+D. This signed indicator has normalized Fourier absolute sum at most

    (3/2)(5/2)(3/2) = 45/8.

Indeed the group is P=1,R=0,W=0. The signed six-set on the P block has Walsh magnitudes zero or four by odd sign parity and xor zero, hence mean 3/2 by Parseval. The ten-set on the R block has mean absolute transform 5/2 by the rank-four spectrum. The indicator W=0 has normalized absolute sum 3/2 since W is a minimum rank-two word. Use convolution and remove the affine modulation.

The absolute correlation sum over y with the normalized u coefficient of X is therefore at most 256·45/8=1440. If the test sign differs from the actual active sign on b indices, the deficit from 18·92 is at least 216−36b. Each mismatch also forces two π errors, since the u derivative there is D+1+A. By the disjoint group estimate 324−X²≥192π+4(18−gX), the remaining charge is at least

    3b/7 + max(0,216−36b)/56 ≥ 18/7.

This exceeds 12/7, proving the claim.

## The other extreme in variation dimension two

When all three global free projections have rank two the case is also impossible. Consequently in variation dimension two the global free polars must include **both a rank-two form and a form of rank at least four**.

By [the rank-six exclusion](balzero6.md) it suffices to handle residual rank four. The three decomposable global free polars have a common linear factor, since the sum of the first two is decomposable. This factor must involve z. Otherwise all coefficients coupled to z would be proportional. After replacing z by z plus a linear form we may therefore write

    (P,R) = (za+U, zb+V)

with a,b independent affine coordinates on x and U,V affine on x. Use the same description for L₁,L₂ in J, possibly with different offsets of a,b. All these changes preserve the polar of q on x, and preserve the quartic top of the constants at fixed internal bits.

Use the four classes (a,b), with six residual variables. The restricted polar Q of q has rank four. On its two-dimensional radical, the four linear parts of q are all distinct. Indeed the pairing with the two class directions maps this radical isomorphically onto the dual of their span by nonsingularity on x. Thus three restrictions are balanced and one has weights 24 and 40 for its level sets.

First j≥72. On a nonzero class the radical label is bU+aV, here using J's own forms and class offsets. Each such class costs at least 18, from 16 and half the weight of a quartic with nonzero top, unless the radical label is nonzero, in which case it costs at least 24. If one of the two residual slopes of U,V is nonzero, at least two nonzero classes have nonconstant radical label and the zero class costs at least 16 from an affine label. Otherwise all free labels are constant on each class at each z. A constant nonzero pair on class zero costs 32 there. A constant-one radical label costs 32 on its class, enough with two other classes costing 18 each and the zero class at least four. If none occur, the free labels have form z(a,b) up to shifting z by a constant. Indeed a two-by-two linear map preserving all three lines is scalar. Writing the remaining constant and z label as B,L gives j≥48+46/2+4/2=73 by the global and residual quartic bounds.

Now count F. Write s,t for the total inactive and active zero-label counts. In addition to the active π charges use

    (256−s)/4 + H(t)/56,       H(t)=max(0,16t−128√t).

For the original matrix class zero the two counts agree. On any nonzero class their sum is the zero count of bU+aV. The possibilities depend on the dimension of the residual slopes of U,V.

* **Dimension two.** At class zero the zero count is 16. On each nonzero class bU+aV is nonconstant affine. On its zero hyperplane the other projection on the inactive graph is a quadratic of rank at least two, giving at most 24 zeros. Thus s≤88, already sufficient.
* **Dimension one.** Change free basis so U has zero residual slope and V has nonzero residual slope D. If class 00 contributes no zeros then s≤40+24+24, sufficient. If class 01 contributes no zeros the bound is even smaller. Otherwise U vanishes on both classes and can be removed by a constant shift of z. We have s≤32+40+24+24, and in fact s≤112. To attain more, class 01 must contribute 40 and both classes with a=1 must contribute more than 16. The first condition requires q on 01 to have slope D on the radical, since the relevant quadratic is q+V. On a=1 we need q=0,V=0 simultaneously. More than 16 solutions requires the slope of q on the radical to be in the span of D there. Three distinct slopes in this span are impossible. Therefore s≤112 and t=192−s, since the four sums of the two counts are 64,64,32,32.

   The active paired coefficient is PR+U' for some quadratic or lower U' on the nine bits. After graph substitution the residual cubic top of U' is common to all classes. For PR the residual cubic part is zero at a=0 and QD at a=1. The latter is nonzero since Q has rank four. At least two classes therefore have a nonzero cubic part, each forcing at least eight π errors. Thus j+f≥72+36+H(80)/56+16·3/14>3128/28.
* **Dimension zero.** On each nonzero class the counts either both vanish or are the two level sizes of q in some order. In the latter case call the class occupied. If class 00 has no zeros, at most two occupied classes give s≤72, while three give s≤104 and t≥88. Both suffice. Otherwise the map (a,b)↦(U,V) is linear. With at most one occupied class s≤104 and t≥88 when there is one, and s=64 when there are none. With all three occupied, s≤168 and t≥152. The map is scalar and a constant shift gives U=V=0. Summing the four active paired coefficients over the class bits leaves a word with polar Q, since PR contributes 1+q on class 11 only and the other term has total degree at most three. Thus at least 24 π errors occur and 72+22+H(152)/56+24·3/14>3128/28.

   With exactly two occupied classes, s≤136 and t≥120. The linear map has two distinct eigenlines. Taking a left eigenvector gives a projection of the form (z+c)ℓ(a,b) with c constant and ℓ linear nonzero. Its support is a seven-flat, on which T has rank six. In that free direction the active derivative of π, for either setting of the other free bit, is A plus a cubic or lower on this flat. Indeed the possible quartic in the lifted derivative is the divided square of the rank-two polar and vanishes. Multiplying by T gives a nonzero degree-six top, so at least two active derivative errors occur on each setting. Therefore j+f≥72+30+H(120)/56+4·3/14>3128/28.
