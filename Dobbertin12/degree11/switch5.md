# Switched u=448 with section minimum at least five

In the [switched model](switch544.md) at w=544 take α=0, v nonzero and n=496 or 528. Write s=v·y, complete to six coordinates (s,b), and let M=s+m(e), where m differs from L by an affine bit. Use D′ for D restricted to s=m. Suppose D′ is affine in b for each label, H has degree at most two in y with constant y polar, and the fixed polar G in K+A has [section minimum](m384.md) μ(G)≥5 on Q=0. We exclude this entire branch.

We may normalize m=L+ε with ε constant. Translate the X half in e to remove the linear difference by the nonsingularity of the polar of L. Modulate both halves by the change of q, an affine sign, to maintain the normalization. In the new Z template this simply replaces m by its translate, leaving V unchanged. On X this modulating bit η adds qη to F₀ and Mη to D, using the translated variables. Thus D′ is translated and K is translated up to adding a constant multiple of Q, since the change of L differs from η by a constant. These changes preserve the hypotheses. Permutations of the seven positions of (y, parity y) preserve A,Q. The possible v are therefore represented by masks 1,3,7, using complementary subsets when needed. In each case n determines ε.

## The two budgets

Use c=wt(K on Q=0), d=wt D′, I=wt(D′ on Q=0), j=wt(D′K on Q=0), the last two on s=m. Put

    E=6d+7c+I−8j.

By the [two budgets](pure448.md) and the [transform bound](pure512.md),

    32E+192W+Δ ≤ 26496 or 31360,     E+6 wt V ≤ 1512 or 1704,
    Δ≥1536,                          E+6W ≤ 780 or 932.

On each label a nonzero D′ section has dₑ=16 or 32, with Iₑ≤12 or 20 respectively. Indeed Q on a four-flat retains rank at least two and on a hyperplane has rank four. Thus Eₑ≥7cₑ. Also

    Eₑ=6dₑ+7(cₑ−jₑ)+(Iₑ−jₑ) ≥ 6dₑ+1,

since cₑ is odd and Iₑ even by degree on five bits. Consequently E≥560 and W≤62. A nonzero H polar would cost W≥110 by the [circuit bound](labels_next.md). Hence H is affine on each y section. Also wt V≤190, so V is zero or the indicator of an affine seven-flat by the quartic weight gap.

## The projection of V

If H is nonzero, forgetting z projects this seven-flat injectively onto the support of H. The restriction of z there is affine. As H is affine in y, its support consists either of two whole labels or of four parallel y hyperplanes on a plane of labels.

On a whole label the charge to W is at least 56 off the circuit and 22 on it. Indeed on a circuit label the sign condition J=0 gives the weight of A+Q plus an affine word, using the [six-bit distance](close544.md). On a hyperplane the respective bounds are 26 and six. At most six points of A lie on a hyperplane, and Q restricted there has distance twelve to affine words. Since a plane contains at most three circuit labels, W≥44 in either case.

Each nonzero D′ section costs at least 97, exceeding the minimum 35 by 62, and a constant-one section costs at least 193. Thus at most one section could be nonzero and its slope would have to be nonzero. But each b slope of D′ is quadratic or lower in e, by D+H+δ quadratic and substitution of m. A single occurrence is impossible.

With D′=0, the two-whole-label case contradicts parity on the labels. Indeed the term δ in D′ has odd weight while H has even weight as a word of e and the substituted quadratic has degree at most three. In the four-hyperplane case, the nonzero y slope of H on the plane of labels makes some slope of K+A differ from an affine bit by the plane indicator. This follows from K+A+H quadratic. If μ≥7 the budget is already exceeded. For μ=5 the unique preferred slope is missed on at least four labels by the quadratic minimum. Thus c≥16·5+4·6=104, and 7c+6·44>932. This proves H=0.

## The support of D′

Now D+δ and K+A are quadratic or lower. The b slope of D′ is affine in the labels plus m times a constant vector. If nonzero it occurs on at least six labels. We obtain E≥6·97+10·35=932, so equality must hold, with no further D′ occurrences. On the ten other labels K has the unique minimum five. Its y slope after removing A+G is affine and therefore agrees with the preferred slope everywhere. A complemented label would have cₑ=31, impossible with Eₑ≤97. Thus K is the same word on every label.

The six nonzero slopes of D′ are identical. Indeed every nonzero component has support at least six, so it uses all six. Equality in Eₑ≥6dₑ+1 there requires jₑ=cₑ. Thus one fixed point of K on Q=0 must belong to all six D′ sections, making their constants identical as well. This contradicts the odd weight of D′ at b=0 as a function of e, from the term δ.

Hence D′ is a word in e alone, of odd weight. Three occurrences cost at least 3·193+13·35>932. Let x be the single exceptional label. The bound E≥193+15·7μ forces μ=5 or 7. At μ=5 at most five of the other fifteen labels can miss the optimum, and at μ=7 none can. Thus the affine slope again agrees everywhere. Any nonzero quadratic discrepancy of the constants would complement at least four labels, at least three of them ordinary, exceeding the budget. Consequently K is the unique minimizing word on every label. At μ=7 the exceptional label costs at least 192+16−7=201, giving E≥936. This leaves only μ=5.

We have D=[e=x]+Mλ(e) for an affine λ. Indeed the s coefficient of D is affine in (e,b). Its b part must vanish because substitution of m would give an uncancelled term of degree three involving b. The linear part of λ is determined by the requirement that [e=x]+mλ+δ have degree at most two. The checker verifies uniqueness by trying all sixteen possibilities.

## Checking the switched signs

The [integer checker](check_switch5.cpp) enumerates all 112 minimizing words K at μ=5 and all sixteen choices of x. On the support M=0,Q=1 of U the exponent is K+L+[e=x]. Here are the minima for 32E+Δ.

| v mask | n=496 | n=528 |
|---:|---:|---:|
|1|28896|29376|
|3|28896|29376|
|7|29264|29648|

Thus n=496 is impossible. At n=528 we have W≤10. Since H=0, V ignores z. A nonzero pure y fourth part would cost four per circuit label. Otherwise the twice-counted weight outside A on each noncircuit label is at least the full weight there by the six-bit minimum. Thus W bounds the core weight of V, implying V=0.

## The next digit and the equality case

Write

    Xᵇ=2q+4(−1)^q F₀,   π=(X₀−Xᵇ)/8 mod 2,
    T₀=(1−q)M F₀(1−D).

Except at the 80 points Q=0,K=1 and the 32 points e=x,M=0, the number of discrepancies π≠T₀ is at most ten. Each costs at least 192 in addition to 32E+Δ, by the [pair inequalities](aff528.md). Indeed on M=0 the D bit is zero away from the exceptional label, so active parities agree, and inactive pairs with F₀=0 have common parity. On M=1,q=1,K=0 the active parities also agree and both pay if nonzero. On M=1,q=0 the inactive entry whose F value vanishes has parity π+F₀(1+D) after dividing by eight, directly from X₁−X₀≡4+8D modulo sixteen.

For all 3·112·16·2=10752 choices of v,K,x,λ the checker constructs π* agreeing with T₀ outside these exceptions. It takes the integer coefficients of Xᵇ+Z*₀ of orders at least four, divides by eight and reduces modulo two to obtain a polynomial P. It requires P+π* cubic or lower. For each label other than x try the 32 assignments at its five free entries, requiring this degree condition on y. At x determine π* by even parity of P+π* over labels for each y. Verify the degree condition globally and agreement outside the exceptions. Since X₀+Z₀ has the [required divisibility](linear11.md) and V=0, π+π* is cubic or lower. But its weight is at most 80+32+10=122, so π=π*.

Take X*₀,X*₁ as the centered residues modulo sixteen of Xᵇ+8π* and Xᵇ+8π*+4M+8D. Try either sign for every residue of magnitude eight. The checker finds at most five choices of position, and exactly one sign assignment per record making all normalized Fourier coefficients half-integral. Their absolute sum is nine. It also verifies that every coefficient of X*+Z* of order five or more is divisible by 32.

Now X−X* and Z−Z* are multiples of sixteen below 32 in magnitude. As in the [sparse lift bound](m384.md) the sum of the two mean squared differences is at least 512−(9+7)/2=504. At most 64 differences are zero. The two indicators 1+(X−X*)/16 and 1+(Z−Z*)/16 modulo two have degree at most five by the character expansions. The first is nonzero because X has a zero and |X*|≤8. It must therefore have weight 64 and the second must vanish. But their sum has degree at most four. Indeed the order-five and higher coefficients of X+Z are divisible by 32 by the half-Walsh expansion, just as for X*+Z*. The minimum 128 contradicts weight 64.

Run the checker with GNU C++17 and optimization, alongside channel532.hpp and with assertions enabled.
