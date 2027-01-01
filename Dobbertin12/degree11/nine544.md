# Degree nine through weight 584

Assume the [degree-nine hypotheses and earlier exclusions](models.md). Then the cubic residue T on eleven bits has weight w in 544, 576 or [592,1016] in steps of eight. At 544 the word has one possible affine class,

    T=δ(x)+uY(y),    δ(x)=[x=0],     Y=y₁y₂+y₃y₄,

on a triple x, bit u, four bits y, and three further free bits. Six records suffice for the odd phase at this weight, as proved below. None of these necessary conditions establishes existence.

## A fourth-moment gap

Take 512<w≤584, and write N=2048. Every hyperplane meets both levels of T. Let m be the smallest support intersection with an affine hyperplane. Write W for the unnormalized Walsh transform of the sign of T. If m≥256 then every nonzero coefficient satisfies

    |W(a)| ≤ 2w−1024       (a≠0),

by the difference of the two parallel section weights. The autocorrelation R(h) is the sign sum of the derivative in direction h. Its mean M=W(0)²/N and variance satisfy

    (M−256)(512−M)+(N−256)(N−512)/N ≤ Var R ≤ (2w−1024)²(1−M/N).

For the lower bound, each derivative has degree at most two, so no sign sum is strictly between 256 and 512. Average (R−256)(R−512) and retain the term at h=0. For the upper bound use Var R=Σ_{a≠0} W(a)⁴/N² by Fourier inversion. The interval is empty for w=520,528,…,584 by direct substitution. Hence m<256.

The light section has degree three by the nonconstant restriction and the ten-variable quadratic minimum. Its [small-weight classification](cubicfactor.md) gives two possibilities.

* If a bit times a quadratic, take the factor bit and the hyperplane label as two coordinates. One nine-flat carries zero, and the other three carry quadratic or lower words with polar sum zero and weights at least m as in the [weight-512 argument](types512.md). Their weights in increasing order must be one of
  (128,192,224), (128,128,320), (128,192,256), (128,224,224), (192,192,192).
  Indeed m=256−256/2ⁱ with 1≤i≤4. The remaining two weights are 256 or 256±256/2ʲ for half-rank j. A zero polar in this range would require a balanced affine word and the other two polars equal. Such a case gives no total strictly between 512 and 585 by these same weight formulas. The three half-ranks satisfy the triangle inequalities. In the enumeration the other two half-ranks can be taken at least i. For i=1 the rank-zero case has already been handled. For i≥2 a smaller half-rank would require a weight at least 256 by minimality, making the total at least 640. The short enumeration is in the checker.

  Only the first triple gives 544. The polar images in the two smaller sections are disjoint since the third rank is their sum. In coordinates for these images the other polar is their direct sum. Independent translations on the three nonzero labels put the three words in standard paired form, since their weights are below half. These translations extend affinely on the labels and preserve the zero section. This gives the stated model after an affine change on the triple.

* Otherwise the light section on ten bits is the sum of two disjoint triples, i.e. δ(x)+δ(x′) on six bits, with m=224. The other section differs by a quadratic or lower word and has sign sum 1472−2w≥304. Its quadratic on the four unused bits has rank 2k and, after shifting the nonsingular pairs, its remaining radical couples by ℓ independent linear forms to the six bits. Summing first in the four bits bounds the sign sum in magnitude by 1024/2^(k+ℓ), so k+ℓ≤1. A nonzero coupling would give a nonzero frequency on the six coordinates with magnitude equal to the sign sum, since summing over the coupled bit restricts to a hyperplane. But the coefficients at any nonzero six-bit frequency in either section have magnitude at most 2w−4m≤272 by minimality and averaging the full spectrum. A nonsingular pair would leave a sign sum of magnitude at most 512·36/64=288, since a six-bit cubic with top the sum of disjoint triples has both weights at least 14 by the same small-weight classification. Thus all four free coordinates are absent, including linear terms by the positive bias, and w is divisible by 32 by evenness on seven bits. At w=544 the bound 2w−4m equals 192, attained in the first section by all fourteen characters nonzero on exactly one triple. Thus the second section has zero coefficients there since both sums and differences are bounded by 192. On the six active bits its sign sum is 24. Its eight row sums must all equal three by Fourier inversion, impossible in rows of length eight.

This completes the weight and shape claims.

## Phase enumeration at 544

Write q,r,B,C,b,c,d₀,d₁,z₁ as in the [four-section proof](planes448.md). The [minimum exclusion](../spectral/minimum.md) gives c≥48. We have

    d₀ ≥ 239+3b/4,    d₁=3c/4+z₁,    d₀ even,
    d₀+d₁ ≤ S(1024+d₀/2)/128−32,

where S(m) sums the m largest absolute coefficients of r. Here b counts B on T=0. The [phase enumerator](check_nine544.cpp) uses the displayed coordinate order with the first x bit least significant. As for [type II at 512](typeii512.md), on the three free coordinates split off k quadratic pairs and let ℓ remaining coordinates couple to independent linear forms on the first eight. If k=ℓ=0 then Cauchy–Schwarz gives d₀+d₁≤224. All other choices are included.

Enumerate the ℓ-spaces by increasing least coset representatives. Identify spaces under the following changes preserving T. On covectors these use elementary additions on x, additions of u to individual y covectors and symplectic transvections on the four y covectors. Adding u can be implemented by adding 1+u on the primal coordinates. Each symplectic change preserves Y up to a translation since the polar and weight agree. Thus every change lifts to an affine symmetry of T. Only orbit coverage matters.

For each coupling space remove quadratic terms spanned by products of coupling forms with linear forms or contractions of the cubic top, using shears of the free coordinates and independent translations of the odd half respectively. Affine terms of q are immaterial by common modulation. Use binary elimination on the 28 quadratic monomials ordered by increasing high and then low index. The surviving coefficients are coded in their original positions by the integer g. Identify further forms by the same generators when fixing the coupling space setwise, reducing the resulting quadratic each time. The term T is preserved by the full affine change, so the remaining quadratic transforms just by the linear part, up to affine terms.

There are 899 records and 713 meet the spectral inequality at d₀=240, d₁=36. The upper bound on d₁ is decreasing in d₀ since the 1025th largest magnitude is at most 64. The checker confirms its initial value is below 250, so c≤332 and a scan through d₀=648 suffices.

## Seven cuts

For each nonzero x mask n use the labels n·x and u in that order, the first being the low bit. Write mₙ for the weight of B on label 1, where T vanishes. Write b₀ and β for the parts of b at u=0,1. Then Σ mₙ=4b₀. On each section q is quadratic, with polar Pᵢ determined by the record. The four sections of C are quartic or lower with fourth parts K+Γ(Pᵢ), K being the fourth part of B on label 1 and Γ the divided square.

The [Python checker](check_nine544.py) uses the [four-section table](planes448.md) on each cut for each c and z=min(80,z₁). It bounds b₀ below by the maximum individual bound and the ceiling of a quarter of the sum, and b above by the spectral estimate. This retains 183 records.

Additionally consider the two C sections i,j of weights a,d. Summing one with any translate of the other gives a fourth part D=Γ(Pᵢ)+Γ(Pⱼ). If D≠0 we require

    a+d−ad/256 ≥ 2(1+r₁+r₂),

where rₖ is multiplication rank by D on exterior k-forms. Indeed on nine bits the evaluation vectors through degree two on that support are self-orthogonal. They span dimension at least 1+r₁+r₂ by pairing with monomials in degrees 5,4,3 respectively and extracting the complementary fourth coefficients. Average over translations. The [bounds checker](nine544bounds.cpp) tries four section weights subject to all six such inequalities, the earlier individual comparisons against mₙ, and the allowed weights 0,32,48,56,60 or even at least 64. It minimizes their sum, taking the first admissible fourth weight for each triple. To infer a lower bound for mₙ it suffices to try through 124, where the individual comparisons impose no restrictions on the section weights. This comparison may discard the local zero counts since the earlier table still applies separately.

When there is an unused direction and the phase spectrum has only magnitudes 0 and 64, r is bent on the ten remaining coordinates. The [pair moment](typeii512.md) then gives

    30b+27c+36z ≤ 8408−40·14 = 7848,

using the increase of 14 in the basic even defect and dropping the nonnegative right side as there. The joint bounds leave 28 records.

## The cost on the second u section

On ten bits let B₀,B₁ be the two u sections of B. Then B₀ and H=B₁+δY are quartic or lower, with fourth parts differing by Γ(Y)=y₁y₂y₃y₄. This follows by expanding 2(δ xor Y)=2δ+2Y−4δY in integers, including the −4Γ(Y) from lifting the two paired terms of Y. The order-four terms of the two Y₀ slices agree modulo eight. Thus β is the weight of the degree-at-most-seven word

    (1+δ+Y)H+δY,

so is zero or at least eight. Its seventh part is the product of the x volume with the fourth part of H on the seven other coordinates.

Suppose β=0. For Y=0, H vanishes outside x=0 and hence equals δ times the coefficient l of x₁x₂x₃ in H, an affine word in the seven other variables. For Y=1, H at x=0 is one. Therefore H(0,y,free)=Y+(1+Y)l, cubic or lower. The fourth part of B₀ on the seven variables is Γ(Y), so b₀≥7·8=56.

The coefficients in H of monomials of x-degree one or two equal l on Y=0. Subtracting l, they are respectively multiples of Y by an affine word or a constant. Indeed on four variables the ten points Y=0 impose ten independent constraints on quadratics, leaving the span of Y. They span affinely. Cubics vanishing there have dimension five since their values on the other six points must have even parity. The products of Y with affine functions are independent since the six points also span affinely, as one checks directly. Expanding in the free variables gives the same multiplier assertion on seven variables.

Consequently on each cut, writing a,b′ for the two remaining x coordinates, K is among the 2¹⁵ possibilities

    Γ(Y) + Y (a L₁+b′ L₂+e a b′),

for seven-bit linear forms L₁,L₂ and a bit e, using exterior products. The bounds checker tries these forms. It uses 2(1+r₁+r₂) for each nonzero K+Γ(Pᵢ), rounding up through the small weights. For every one of the 28 records some cut forces a sum of these four bounds greater than the maximum c with b≥56. Thus β≥8.

Nine records immediately fail. Another thirteen all require b≤65 and b₀≥56. Each mₙ is even, and b₀ too since each seven-variable slice of B₀ is even. Hence b₀=56 and every mₙ is at its computed minimum.

* Twelve records have c=256 and mₙ=56 for the four masks with n·x*=1 for a fixed nonzero x*, and zero for the three others. Thus all 56 points lie above x*. On any of those four cuts the inactive B section is an indicator of a single x label in two bits times a seven-bit quadratic of weight 56, hence of polar rank six. Write P for its polar. The fourth part of B₀ on the seven remaining variables is zero, because B₀ vanishes on an entire seven-bit section. Thus the seventh part of the β word is the x volume times Γ(Y). Since β≤9 it must be a minimum word. Its support fixes x and y and leaves the three free bits arbitrary, by the seventh part. On the parallel cut at u=1 the term δ vanishes. Multiplying that section of B₁ by 1+Y, the sixth part is the two-bit volume times PY. Since the support is either empty or a full free fiber, PY must be zero or Γ(Y). This forces P to use only y coordinates. Indeed multiplication by Y is injective on y covectors and the terms with two free bits cannot cancel terms with one. Thus P has rank at most four, impossible.
* The other record has c=176 and all mₙ=32. The first cut has half-ranks (3,2,4,3). By the individual pair tests the three sections with half-rank three or four cost at least 48,80,48. The remaining C section vanishes. Its polar consists of the two pairs y₁f₂+y₂f₃, with f₂,f₃ free coordinates. Thus the fourth part of B₀ on seven variables is y₁y₂f₂f₃. The seventh part of the β word is nonzero and not a volume, as the factor y₁y₂(f₂f₃+y₃y₄) has only two independent linear factors. But a weight at most nine for a nonzero degree-seven word on ten bits forces a minimum word, with a volume as seventh part. This is impossible.


## Remaining covering list

All k=0, with the following mask g and coupling bases in decimal. The intervals are necessary outer bounds.

| g | Coupling forms | c |
|---:|---|---:|
|249174272|1,8|160–280|
|244977920|1,2,8|176–312|
|110759936|1,2,8|176–312|
|12783616|1,8,16|176–312|
|176689152|1,8,18|176–312|
|42467328|1,8,18|176–312|

Run with GNU C++17 and Python 3.10 or newer with NumPy, keeping assertions enabled, from the same directory as check_planes448.py.

    g++ -std=c++17 -O3 -march=native check_nine544.cpp -o /tmp/nine544
    g++ -std=c++17 -O3 -march=native -shared -fPIC nine544bounds.cpp -o /tmp/nine544.so
    /tmp/nine544 | python3 check_nine544.py /tmp/nine544.so
