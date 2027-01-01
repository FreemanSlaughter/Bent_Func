# A line through zero with radical polar Q and polar span at most two

We exclude the eight projected profiles with J attaining zero, F radical type 30 and h≤2. We use the [line calculation](detline1088.md) including its price convention, parity transfer to the paired half and graph bound. The [checker](check_line30.py) reads the output of check_detproducts.cpp and expands the surviving rows of check_detline1088.cpp before minimization over paired counts and global ranks.

## Data and first reductions

Call the two classes affine and paired, with t=0 and 1 for F and using the separate origin in J. Write U,V,W for the u,v,w labels, respectively. We use the same letters for the J labels when discussing J. By a linear change on u,v, the F affine label V is identically zero. Indeed the checker verifies a zero label among the projections in directions u,v,u+v. This change preserves the uv term up to affine corrections to the labels. Every row has W=T on the F paired half.

Here f is the cost of F **before** paired discrepancies, affine constant errors or parity points. It includes the indicated frequency gain. The J column is the pre-parity lower bound j. The final column is the allowance 3264−f−j. Types and the two weights in the next columns use the earlier notation.

| n₀ | W on affine F | U on affine F | U+W | W global type | f | gain | j | allowance |
|---:|---|---|---|---|---:|---:|---:|---:|
|64|30.0.64|03.0.0|30.0.64|40|722|330|2296|246|
|64|30.0.64|03.28.36|30.28.28|40|815|31|2296|153|
|64|30.0.64|12.16.16|21.16.48|40|768|152|2352|144|
|64|30.0.64|12.24.40|21.24.24|40|798|70|2352|114|
|64|30.0.64|13.12.20|31.12.44|40|670|110|2380|214|
|64|30.0.64|22.16.32|22.16.32|40|616|0|2436|212|
|64|30.28.28|03.28.36|30.0.64|31|784|0|2156|324|
|72|30.0.72|12.12.20|21.12.52|40|788|172|2352|124|
|72|30.0.72|13.8.24|31.8.48|40|690|130|2380|194|
|72|30.0.72|22.12.36|22.12.36|40|628|12|2436|200|
|72|30.24.32|03.24.40|30.0.72|41|784|0|2156|324|

On all active cells the parity over the three internal variables is 1+K, since W=T on the paired half. A nonzero affine 1+K meets the active set in at least 64 points, giving 384 units. Thus K=1. The two parallel mixed coefficients of the active parity π agree. On t=0 the two parallel coefficients of X divided by eight modulo two agree as well, by the affine triple coefficient and the spanning property of the active points.

Write R for the residual polar of U, Q for that of W, and S for the quadratic or lower correction Xᵤᵥ/8 modulo two on t=0. Since V=0 there, S is also the π mixed coefficient on active cells. Outside the p inactive points with U=1, an S one costs twelve, from both slices on active cells or both on correct inactive cells. A wrong inactive constant costs 28 and covers this price. Indeed on inactive F cells we always have W=0 or W=U, by the table.

On paired F put D=A+UV and

    E = D+TH,     pol(H) = R+pol(S),

using the [paired transfer](detline1088.md). This is the same mixed active parity bit on both w slices and the inactive discrepancy on the complement. Here and below pol on a class denotes the residual polar. Its fourth part is C+Q pol(H), since V there is affine. It has at least eight ones, of which at least two are inactive, by the six-volume after multiplying by Q. Thus charge at least 100. More generally for weight b take 12b+4, or 14b if no paired frequency estimate is used, by [the seven-unit parity bound](guide8.md).

For global type 40, S vanishes. Otherwise its weight is at least 32, and 12(32−p)+100 exceeds each allowance except possibly p=28. There a minimum S is a five-flat on which Q has rank at least two, so it covers at most 24 inactive points. Larger S has weight at least 48. Either way its contribution is at least 96, enough. In particular at R=0 we have E of top C and weight at least 16. This excludes the 153 allowance. At allowance 246 the inactive affine class has all its labels zero. The graph bound forces four wrong constants there, giving 112 more, again impossible.

## Linking graph restrictions

Use six core coordinates and the radical direction z of Q. The full index polar is Q+tz. Write c,d for the two weights of W in J, first affine then paired. Each is 56,64 or 72. For W global half-rank four their sum is 120 or 136. The common polar condition makes this true also for J. We shall use the following facts.

* A projection of polar Q and weight 64 has zeros forming a graph z=Q+affine, with Q denoting also its usual quadratic word. For a word of top C, whose z difference has quadratic part K₀, the fourth part on this graph is C+QK₀. Its weight is at least four, or at least eight if K₀=0 or Q. On the zeros of a biased projection of polar Q the weight is at least two. These are the earlier graph bounds.
* In J, when the V label vanishes on the affine half, extend the affine V label on the paired half by the same affine function V₁ of the residual variables. On both halves set D=B+V₁U. On the affine half D=B wherever U=0. In F define D=A+V₁U the same way, using its own V₁. All four D words have top C. The quadratic parts of their z differences agree modulo the span of Q. Indeed the class difference from Γ(Q+tz) contributes Q, and the residual cubic parts of A and B agree up to the class offset. The residual slopes of V₁ agree because they are the shared changes of the V slope, and the polar of U is common. Denote the common quadratic part modulo Q by K₀.
* If on the paired J half d=56 and the number e of D errors on W=0 is at most five, K₀=0 modulo Q. Otherwise the z difference has a polar distinct from 0,Q. On the six core bits this word and its sum with W have combined weight at least 16+24 by the rank triangle. Since W has weight 28 there, at least six difference ones lie off W, each requiring a D error.

## The two cases with W different from T

Here the affine labels are U=L, W=T+L for a nonconstant affine L. The J affine labels U,V vanish. Otherwise one nonzero affine label together with W has union size at least (64+56+56)/2=88 and the paired part costs at least 896+7·56+28. This exceeds 3264−784−100.

All three affine F mixed coefficients vanish. The argument is as for S, since the product of any two labels is zero on the active part. Each nonzero coefficient costs at least 96 as in the five-flat argument, using p≤28. For a polar 0 or Q it costs at least 12(56−28), impossible. Otherwise use also the corresponding mixed coefficient of Z on the J affine half at the third bit zero. It has the same polar. The other slice differs by at most a constant, since the triple coefficient divided by eight has the same linear part as for X by order-four divisibility. For either slice the mixed word and its sum with W have combined weight at least 32+48. Thus on W=0 at least (80−c)/2 ones occur per slice. Let a be the number of B errors there. Including the two mixed tests and the graph bounds, J costs at least

    896+14c+7d+28a+14e + 12 max(0,(80−c)/2−a),

with a,e at least two each, increased to four for a balanced corresponding weight. The minimum at c=d=56 is 2276. Even 784+96+112+2276 exceeds 3264, using no frequency gain.

Now E has weight at least sixteen, giving 224. On the affine half let Y be the w linear coefficient of X after subtracting 4W and dividing by eight modulo two. It has top Γ(Q)=C by the [integer lift](gram8.md). On W=0 each Y one costs at least 24. Indeed the mixed coefficients vanish, so all four w differences are one for active π or for inactive X/8 when the constant is correct. A wrong constant would already cost 28. Thus this adds at least 48 by the graph bounds. For n₀=72 the full rank forces c+d≥120, so the J bound even without the mixed tests is at least 2240, impossible.

For n₀=64, W has no z term on either half of F, so neither does the change of W between the two J classes. Thus both J weights are balanced or both biased. The same estimates force c=d=56. Here L contains z. On L=0 at least one wrong inactive constant occurs, by multiplying A by 1+W on this six-space of full rank. On L=1 at least one active W=0 point has Y=1 for the same reason. Together these add 52. Since 784+224+52+2156=3216, we have e≤5, and at most two wrong inactive constants. By the preceding argument K₀=0 modulo Q.

The 36 active points W=0,U=1 correspond by z translation to the inactive W=0,U=0 points. On the active set the sign exponent A equals D+V₁. As the z difference of D is affine there (Q is affine on W=0), this sign agrees with an affine sign up to at most two errors. The set lies in the six-flat L=1 and is the 36-point zero set of a hyperbolic quadratic. Its indicator has Walsh magnitudes 36 once and 4 elsewhere on six bits. Its normalized absolute sum is 4.5, unchanged by affine modulation and extension from the flat. Flipping up to two signs cannot increase this norm. Indeed each entry changes by at most four, with no crossing of zero. The signs of the original transform are those of the quadratic sign transform. By inversion the change per flipped point is −2/8 in normalized absolute sum.

Use the u frequency on this set alone. The cost is at least 18·36−128·4.5=72 above the parity charges, exceeding 48. This leaves the paired parity rate of seven intact.

## The two-dimensional span

Now W=T on both halves, R has type 12,13 or 22 and S=0. The top of E is C+QR. The [product table](check_detproducts.cpp) gives minima 8,16,12 respectively using the sorted type triple of Q,R,Q+R. The bound 196 therefore excludes type 13 for n₀=72. For type 22 drop the gain of 12 at n₀=72, giving f=616 at both sizes, and use the rate fourteen on E.

Write m,m′ for the minimum seven-bit weights at the two half-ranks of R. On J affine the union of W,U has size at least c+b where b=(m+m′−c)/2. A nonzero affine V alone adds at least (64+56−c)/2 to c. Thus V vanishes on J affine in every case. Indeed with c=56 the latter bound gives 32 instead of at most 20, and with c=64 it gives 28 instead of at most 16. With c=72 it gives 24. Even taking the least compatible d, two paired errors and the displayed F and E bounds exceeds the ceiling in each case.

On J paired use 896+7d+14e, and on J affine 14(c+b) plus 28 per wrong constant at label zero. If c=64 and R ignores z, at least one of U and U+W has weight 64 since their z slopes differ. This increases b by at least (64−max(m,m′))/2. If d=64 then e≥4. Otherwise e≥2. For clarity, before any affine constant errors, the minimum J prices are

| Type | c=56,d=64 | c=64,d=56 | c=72,d=64 | c=64,d=72 |
| --- | ---: | ---: | ---: | ---: |
|12|2352|2436|2464|2548|
|13|2408|2380|2520|2492|
|22|2464|2436|2576|2548|

In the first row R ignores z by rank additivity with Q. In the other rows the c=64 entries omit the possible increase in b. When R ignores z, increase these by at least 56 at type 13 and 112 at type 22.

### If R ignores z

For type 12 even 2436 exceeds the available J budget, which is at most 3264−768−100=2396. For type 13 the budget is at most 3264−670−196=2398. At type 22 it is at most 3264−616−168=2480. Thus only c=56,d=64 needs consideration and only at types 12 and 22.

The z difference of E is quadratic or lower, since C+QR ignores z. At type 12 we have 12 wt(E)+4≤144, while at type 22 we have 14 wt(E)≤212. Thus E weighs less than sixteen. Its z difference vanishes by the six-bit quadratic minimum. From E=D+TH it follows that K₀ is zero modulo Q when n₀=64 and R modulo Q when n₀=72, since T on the paired half has z coefficient zero and one respectively.

At n₀=64 the J paired graph therefore has top C and e≥8. This adds 56, excluding both types. At n₀=72 and type 22 its top C+QR has six-bit dual rank four. Indeed it is Γ(R)+Γ(R+Q), a sum of volumes on two four-spaces meeting in a two-space. Hence the dual is the sum of two independent pairs and e≥6 by the [six-bit Gram bound](balzero6.md). This yields j≥2492, again impossible.

It remains to exclude type 12 at n₀=72. We have 12 wt(E)+4≤124, so wt(E)≤10. Its independence of z and its top equal to the four-volume complementary to the R pair imply wt(E)=8. Indeed a six-bit degree-four word has even weight, so the duplicated weight is a multiple of four. Exactly four E errors are active on the T=1 graph. Take frequency w, at the 52 active affine points U=0 and the 64 active paired points. The actual sign exponent at the latter is D, of magnitude one half in the normalized internal coefficient. Test instead with the sign of H, losing 18 for each of the four exceptions.

Let α,β be the seven-bit transforms of these signed sets, using the actual signs at the 52 points. On the 64-point graph the two z frequency slices of β use polar R and R+Q, hence β has four magnitudes 32, sixteen magnitudes 16, and all others zero. The full transform has normalized absolute sum equal to the average of max(|α|,|β|). If β is selected on l frequencies, bound the unnormalized sum by the largest l magnitudes of β plus √(128·52·(128−l)) by Parseval. This is largest at l=20, since the decrease of the square root per step to 20 is less than sixteen. The resulting gain is at least

    18·52 + 9·64 − 18·4 − 384 − √(128·52·108) > 208.

This replaces the earlier 172. Even 2352+(788−172)+208+100 exceeds 3264.

### If R involves z

This concerns only types 13 and 22. Write the polar as R=xz+P in a suitable basis, where x is a core covector, and P is zero for type 13 and a pair for type 22. More precisely write

    Q=xy+P+G,   R=xz+P,   Q+R=x(z+y)+G.

For type 13, R is a pair containing the core factor x, which can be included in a symplectic basis for Q. Absorb the core part of the other factor into z. For type 22, the two rank-four factor spaces together contain the image of Q and one further covector, so they meet in one line. This line is spanned by x, the contraction with the radical direction of Q. Split off xz from R and xz′ from R+Q using that direction. The remaining factors annihilate the direction, so they are core covectors and we may take y=z+z′. These changes preserve the radical direction.

Now C+QR is Γ(R)+Γ(Q+R). In type 22 this sum of two volumes sharing exactly the factor x has multiplication kernel on linear forms precisely the span of x. Hence the seven-bit exterior bound gives weight at least 14 and costs at least 196. At type 13 the 196 floor already holds. At type 22, simultaneous minimal weights for U and U+T on affine F are impossible at n₀=72. Indeed the minimum quadratics on the two four-spaces are sums of their two pair products with affine shifts of the individual factors. This follows by completing the pairs and using the positive sign of the bias. If the shifts of x agree, their sum has positive bias, and if they disagree the sum is balanced by the z coefficient. This leaves n₀=64 at both types.

The J budgets are now 2398 and 2452 respectively. The table forces c=64,d=56 with e≤3. We have K₀=0 modulo Q. Also no inactive wrong affine F constant at label zero is possible, since at most 18 or 16 units remain.

The labels U and U+T on affine F are minimum in both cases. On the level of x where the first pair in U vanishes, U reduces to a shifted P, or to zero for type 13. Select precisely the points on this level with U=0. For each core setting selected, the two z values give one inactive and one active point. The inactive constant vanishes, and on these points A=D since U=0. Hence the sign on the active part is affine there, by the z difference of D with polar zero or Q and the graph relation T=1.

At type 13 this gives 32 points. Up to a change of affine coordinates the support is a free bit times the graph of two pairs. The normalized Fourier absolute sum is (1+4)/2 by expanding the graph indicator. At type 22 it gives 24 points, a free bit times the three zeros of a shifted pair times the graph of one pair. Indeed on these three zeros P is affine. The normalized absolute sum is (3/2)·(1+2)/2=9/4. Affine modulation and extension from a flat preserve these norms. At frequency w, using only the affine half, we obtain gains

    18·32 − 128·5/2 = 256,      18·24 − 128·9/4 = 144.

These replace 110 and 0 respectively. Since only the affine half is tested, the paired rate of seven used at type 22 is unchanged. Both budgets fail, completing the exclusion.
