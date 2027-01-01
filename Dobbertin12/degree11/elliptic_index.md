# The odd parity bit cannot depend only on the four indices

Use the notation of [elliptic4.md](elliptic4.md) for weight 1280. Write the seven remaining variables as internal bits. We rule out J depending only on the four index bits x. In particular this eliminates the entire minimum-weight case, since a quartic of weight 128 is an affine flat indicator and its top term fixes the span of the four defining forms.

## Budgets and normal form

As in [minimum11.md](minimum11.md), write

    D = {T=0,F=1},   h=|D|,    φ=T(−1)^F,   r₀=(−1)^T,
    P = (X−2T−4F)/8+TF mod 2,        R=(Z−r₀−4J)/8 mod 2,
    a = wt(P off D),   b=wt(R off the support of J).

Let d₀,d₁ denote the mean values of 256−(X−2φ)² and 256−(Z−r₀)². Then

    128d₀ ≥ 7h+12a+16,                 128d₁ ≥ 7 wt(J)+12b.          (1)

The same lower bounds hold in sum if one instead uses 256+68T−X² in the first mean. That sum, scaled by 128, is at most 5824 by Parseval, since ρ=E[r₀Z]≤2. For the shifted sum use S(m), the sum of the m largest unnormalized absolute Fourier coefficients of φ, linearly interpolated. The spectral supports of X,Z are complementary with coefficient magnitudes 1/2, so

    128(d₀+d₁) ≤ S(M)/8 +128(2ρ−7/2),     M=1024+4(d₁+1−2ρ).

Here M counts the nonzero coefficients of X. The slopes of S at m≥1012 are at most 52 by Parseval, since the sum of squares is 2048·1280. The right side increases with ρ, and after subtracting 128d₁ it decreases with d₁. Thus for any lower bound D₁ for 128d₁ also valid in the unshifted budget,

    7h+12a+16+D₁ ≤ min(5824, 64+S(1012+D₁/32)/8).                (2)

As U=F+J is quadratic, completing the internal hyperbolic pairs gives, up to affine terms,

    F(x,u,v) = J(x)+Q(x)+q_k(u)+v·Bx,

where Q is homogeneous quadratic, q_k consists of k pairs, v has 7−2k bits, and B has rank r≤min(4,7−2k). Put V=ker B. For each coset of V take the absolute signed sum of (−1)^(J+Q) against each of the sixteen linear characters on x, summing only on A₁ in that coset. Each resulting number z contributes a coefficient magnitude (128/2^k)z with multiplicity 4^k to S. The sum over v selects a coset, and each character on the 2k paired bits gives the same magnitude. All other coefficients vanish. Affine additions only permute the magnitudes. Taking the largest analogous absolute sum z₀ on A₀ gives

    h ≥ m=384−(64/2^k)z₀,

allowing any affine sign on the inactive set.

## At least three occupied index cells

The number j of occupied J cells is odd by the quartic term. For j≥3 the following simpler bounds suffice. For each coset let n count its active indices. Its mean absolute character sum on A₁ is at most β(n)=t+(n−t²)/(2t+2), where t is the largest nonnegative integer with t²≤n and t≡n mod 2. This follows by averaging (z−t)(z−t−2)≥0 and using mean square n. Consequently (2) is bounded above by

    min(5824,64+256·2^k ∑ β(n)),

and one can replace z₀ by the maximum inactive count in a coset.

For k≥2 use a+b≥8 min(10,16−j). On a fixed cell the degree-four parts contributed by X/8 and Z/8 agree, since the order-four integer coefficients of X+Z are divisible by sixteen. This common part is independent of x, since order five and higher in X,Z is divisible by sixteen. On active cells P is quartic or lower with that top part plus the nonzero divided square of q_k. On unoccupied J cells R has the common top part. Thus one family of cells incurs at least eight per cell by minimum distance. For (k,r,j)=(1,4,3), partition the ten active indices into five pairs. At least two pairs avoid J. On each such pair F is quadratic with rank four including the extra pair from the cross term v·Bx. There P+R has quartic part its nonzero divided square and costs at least sixteen on the eight-bit flat. This gives a+b≥32. The accompanying check tests (2) with these bounds and D₁=7·128j+12b for every V,k,j≥3.

## A single occupied cell

Write J=[x=p]. Then R is quartic or lower, since J and r₀ have integer polynomial lifts in x alone and the higher orders of Z are divisible by sixteen. If b>0 then b≥64, by restriction to a ten-flat through a counted position disjoint from J. If b=0 then R is constant on the cell x=p, since factoring out its four defining indicators leaves degree zero. Thus Z−r₀ on that cell takes values in either {−12,4} or {12,−4}. The conditional mean of Z there has magnitude at most eight by its Fourier bound. At least 24 points must therefore have |Z−r₀|=4, each adding eight to the scaled cost of (1). Use

    D₁=896+12b+192[b=0].

Translate Z by any t and multiply both spectra by the character with exponent ℓ=T(x)+T(x+t), writing t also for the index part. As in [minimum11.md](minimum11.md), D and P off D are unchanged and J and R off J translate. The new quadratic sum U' has the polar form of

    Q(x)+q_k(u)+v·Bx + [x=p]+[x=p+t]+Tℓ.

Internal components of the translation have no effect here. On any of the fifteen index hyperplanes avoiding p+t, the new P+R and P+R+1_D have quartic parts the divided squares of U'+T and U', respectively. Indeed the first is (X'+Z'−1−4U')/8 + TU' mod 2 there, and T restricts to rank at most two. The divided square of T consequently vanishes.

For half-ranks 0 through 5 the ten-bit weight bounds from [minimum11.md](minimum11.md) are W=(0,0,64,128,184,232). Sum W for both forms over the fifteen hyperplanes and all sixteen index translations, calling the result L. With hyperplane direction H the half-rank of either form equals

    k + 3−dim(V∩H) + half-rank of the index part on V∩H,

by completing the additional pairs from B. Each point outside the translated J is counted eight times. Taking the average half-sum of weights over all translations, including internal translations, gives

    (15/16−b/1024)(a+h/2)+b ≥ L/256.                            (3)

Indeed on D the half-sum off the translated J is 1/2. Outside D it is the XOR of P and translated R wherever the translated J vanishes.

Replace h by m and a by a+(h−m)/2 in (2) and (3). This preserves (3) and weakens (2). The adjusted a is integral since h and m are even. For each k,V,p and all 64 homogeneous Q the [verifier](check_elliptic_index.py) groups identical triples (m,L,spectrum). It takes b=0 or 64≤b≤409 by (2), then the least nonnegative integer a allowed by (3). In all cases the left side of (2) exceeds the right side by at least 28, completing the exclusion.
