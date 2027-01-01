# Weight 1152, a varying left factor and a fixed right factor

Use [the triple notation](simple.md), with γ=0 on both sides. In this note the mixed term is (a·v)u₁ where a is affine on x with linear rank d. We treat d=3 and the d=2 cases with exactly one image containing zero. In particular both sides have the **same** right factor. For d≥2 this follows from the common direction, since two independent left factors occur there and the two-dimensional affine translate of left factors always has at least two nonzero members with distinct left factors.

Call the nonzero cells A. For either function take H=(b,c). In units of a cell the minima on types 0,A are 1/8,1/4. On type 0 any H≠0 adds 3/8 and if H=0 any nonzero L adds at least 1/4. On A any c≠0 adds 1/4, H=0 adds at least 1/8, and H=(1,0) adds 1/4 if L lies outside the span of a. When H=(1,0) and L=ma, the optimal constant is m and a wrong choice costs an extra 1/2. All of these follow by summing over u first. Use j for J and f for the charged F cost, with j+f≤361/14. With z inactive zeros of a_F the F baseline is 7−z/8. On J we have the [triple bound](z2.md) j≥17 for images containing zero and the [all-A bound](mixed6.md) j≥18.75 otherwise.

## Preliminary restrictions

In these cases c_J and c_F both vanish. A nonzero c_J costs at least four above the respective J baselines 15,14,16. If affine and nonzero it costs at least eight. If of rank six it costs at least seven. In rank two or four, c_F has the same polar and at least four inactive ones, adding at least one. This last fact follows from the [quadric bounds](vary1152.md), or by writing the count as (56−W_c(0)−W_(c+T)(0))/4 and using rank subadditivity. These bounds suffice since z≤6 for d=3, z=0 for J of type 0AAA, and z≤10 for J all A. With c_J=0 a nonzero affine c_F would cost at least 12/4.

In the [active parity test](mixed6.md) the target for H_F must be (1,0), and all other quartic targets zero. Otherwise every active cell costs at least 5/56, using the zero-frequency charge when H_F=0 and the mismatch charge otherwise. This already exceeds the largest margin 71/28. Put R=1+b_F, let Y be the number of active ones of R, and U the number of inactive zero matrices with R=0. Where R=1 on the active side both charges apply, for a total of 11/56 per point. Hence

    f ≥ 7−z/8 + (wt(R)−z)/8 + U/2 + Y/14.                (1)

Indeed there are wt(R)−Y−z+U inactive A cells with R=1. A nonzero quadratic or lower R has weight at least 16. It has Y≥6 unless R=1+T, as follows by the [active restriction test](vary1152.md) (a four-flat has at least six active points).

When R is identically zero we also use the vector

    Eᵢⱼ = aᵢLⱼ + aⱼLᵢ + T(aᵢaⱼ + Kᵢⱼ),

where labels here are those of F and K is affine. A nonzero E adds at least 1/4. On inactive cells it forces an off-span label on type A. On active cells it detects a degree-three coefficient of P on vᵢvⱼu₁. As in [the common-factor calculation](vary1152.md), the product of two mixed terms contributes aᵢaⱼ. The term δ(v) times u₁ contributes one, absorbed in K, and the products of δ with terms containing v vanish. The quartic part of P vanishes by the target just determined. Each pair of independent class forms gives a scalar with nonzero quartic top q times their exterior product.

## Two class bits

If J is 0AAA, F is all A. The margin above j+7 is at most 25/14, so (1) forces R=0. Take a=(1,a₁,a₂), indexing the components from zero. Either E₀ᵢ is zero or it has degree at most three and costs at least 8/4. Thus both vanish. Comparing cubic terms gives

    aᵢ ∧ L₀⁽²⁾ = q ∧ K₀ᵢ⁽¹⁾,

where aᵢ on the left denotes its linear part and superscripts denote homogeneous parts. Restricting to its kernel shows K₀ᵢ⁽¹⁾ is a multiple of that form, since q restricts to rank four and wedging a rank-four form with a linear form is injective. The two multiples agree, since otherwise q would vanish on the common kernel, where its rank is at least two. Thus on all active cells Lᵢ+aᵢL₀ equals a single fixed vector plus a common scalar times aᵢ. There is a single v frequency at which the shifted L is parallel to a on every active cell, with u frequency zero. Its magnitude is 1/2 throughout. The [common-frequency charge](vary1152.md) is at least (9·36−32·6)/28, too large.

If J is all A and F is 0AAA, R=0 would add 3z/8 above baseline and z≥4, impossible. By (1) and the possible z=4,6,8,10, only z=10, wt(R)=16, Y=6, U=0 are possible. Indeed weight at least 24 fails even omitting Y, and at weight 16 the margin forces Y≤7, hence six by evenness. The four-flat supporting R contains all ten inactive points in the F zero class and thus equals that class. On J we must have j≤361/14−5.75−6/8−6/14<19. By the all-A argument in mixed6.md, 1+b_J is supported on a four-flat with the same direction, hence one class. On any other class the off-span label test is quadratic on four bits. A single nonzero test therefore adds at least one above the baseline 16+16/8=18. Otherwise the multiplier equals the component L₀ in coordinates a_J=(1,a₁',a₂'). Then B_J+L₀ is one at least three times off the exceptional class by [the support bound](radical6.md), costing at least 3/2. Both alternatives fail.

## Three class bits

Both images contain all eight vectors. If R=0 then b_J is affine, so j≥18. Indeed b_J=1 pays three on the zero class, and otherwise at least 24 A cells have b_J=0. The three components of E have independent quartic parts, since any nonzero combination of pairs on a three-space is decomposable and q has rank at least two on the kernel of its two factors. Summing the seven scalar minimum weights gives at least seven exceptional cells. Thus j+f≥18+7+z/4+7/4.

If R has weight at least 24, (1) gives a contradiction using z≤6 and Y≥6, with weight 28 sufficient on its own for the exception R=1+T. Thus wt(R)=16. Now

    j ≤ 361/14 − (7−6/8) − (16−6)/8 − 6/14 < 17.54.

The function R'=1+b_J has the same rank-two polar. Let m count its ones on the J zero class. Then

    j ≥ 15 + 3(8−m)/8 + (wt(R')−m)/8.

We need wt(R')=16 and m>4. Thus its four-flat contains the entire zero class, and consists of that class and one further class a=a*. The last lower bound is now 16.

For every linear functional λ with λa*=1, the five-flat λa=0 avoids the exceptional class. There every point with λL_J=1 costs at least an extra quarter, including on the zero class. A nonzero quadratic restriction costs at least 8/4, impossible. These four λ span the dual space. For a outside {0,a*}, the two of them annihilating a span its annihilator. Hence L_J=0 on the zero class and L_J is parallel to a on each of the six ordinary A classes. Moreover each of the four projections λL_J is divisible by λa with affine quotient, since it vanishes on its zero hyperplane. Consequently L_J is affine in the three residual coordinates within each class.

Interpolate the multiplier of a on the six ordinary classes by a polynomial M of degree at most three, setting M=0 on the zero class. Indeed each residual slope on seven class values extends to a quadratic on three class bits by choosing its eighth value for even weight. Interpolate the constant freely. Then B_J+M still has top C. Its support spans the six-space and has xor zero, so at least four points lie outside the exceptional three-flat. In the three-dimensional quotient the nonzero images must span and sum to zero. Each such point costs at least 1/2 extra, even on the zero class. This gives j≥18, the final contradiction.
