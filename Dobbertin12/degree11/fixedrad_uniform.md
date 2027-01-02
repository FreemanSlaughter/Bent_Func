# Fixed radical beyond 584: what is uniform in the weight

> **Update.** The [fixed-radical exclusion](fixedrad_end.md) extends these results to every remaining weight.

Let t=992 or 1056 and let J be constant on the radical. Keep the notation of [the exclusion at 584](biased584f.md): on ten core bits x and the radical bit z

    T=T(x),    J=B(x),    F=A(x)+zL(x),

with A+B quadratic or lower, L affine, n=wt T and w=2β, where β=wt B is a multiple of four. The open weights are β=292,…,324 for n=496 and β=292,…,340 for n=528. Call B+RM(2,10) the coset of B. It consists of the words B+V with V quadratic or lower. Let μ be the least weight of a word in it.

**Theorem.** Suppose such a configuration exists with β≥292. Then

1. L is not the constant one.
2. If L is nonconstant, then D′=0 and D vanishes on L=0, in the notation below.
3. The coset of B contains no word of weight at most 304. That is, μ≥308.
4. If L=0, then μ+β≤632 for n=496 and μ+β≤656 for n=528.

In particular **w=584, 592, 600 and 608 are impossible for t=992 and for t=1056**. At every larger weight the core satisfies wt(B+V)≥308 for all quadratic or lower V.

This is computer-assisted. Parts 1 and 2 use one computation on the minimum coset. Part 3 uses the classifications of all words of weight at most 304 and one scan for each of the resulting 590 classes. None of the scans depends on w. Part 4 is a short argument and excludes nothing in the open range by itself. Its use is described in the section on what remains.

## How the tests depend on w

The [channel allowance](aff528.md) after 112 per one of J and 256 at the zero of X is

    b(n,β) = 136n+63232−224β,    b(496,292)=65280,    b(528,292)=69632.

It drops by 896 for each step of four in β. The three tests of [biased584f.md](biased584f.md) read as follows.

**L=1.** The charges of [genone.md](genone.md) leave 248n−66240−224β, which is negative for β≥292. This is part 1.

**L=0.** With h=wt(A on T=0) and W the transform of T(−1)^A the requirement is

    c(A,T) = 144n+224h−4 Σ (|W|−16)₊ ≤ b(n,β),        c(A,T) ≥ 80n+224h+1024.

**L nonconstant.** With T′=T+L, n′=wt T′, p=(n+n′−512)/2, and the counts k,e,a,d,i and Δ≥0 of [biased552.md](biased552.md),

    224(k+e)+192(a+d−i)+Δ ≤ R(n,n′,β) = R₂₉₂(n,n′)−224(β−292),

where R₂₉₂ is 17408, 14336, 22272, 19200 for (n,n′)=(496,496), (496,528), (528,496), (528,528).

The left sides do not involve β. They depend on B only through the coset of B, since A and K below differ from B by quadratic or lower words. So a configuration (A,T) or (K,T′,L) that violates a requirement at β=292 violates it at every larger β. This is the only monotonicity used.

## Part 2

Let L be nonconstant and β≥292. The largest R is R(528,496,β)=22272−224(β−292).

If d>0 and D′=0, then d≥128 and the price is at least 192·128+224·20=29056. If d≥96 it is at least 192·96+224·20=22912. Both exceed 22272. If D′ is nonzero then 2a=wt D′+wt(B+D′)−β≥360−β. For d=64 the six-flat estimate at 552 gives 19136+192a≥19136+96(360−β), which exceeds the largest R for every β≥292. Hence d=0, and the requirement is 224h+192a+Δ≤R with h=k+e≥66 the weight of K=A+L+D on T′=0.

Let D′ be nonzero. For β≥300 we have 96(360−β)+224·66>22272−224(β−292), so this is impossible. For β=292 or 296 the bound on a gives wt(B+D′)≤2a+β−128<260, so B+D′ is the [minimum model](quartic10.md) and K lies in its coset. On the level of 496 points that coset has least level weight 110, too large. On the level of 528 points it has exactly two corrections within reach, both with h=66. The [checker](check_fixedrad_cosets.cpp) evaluates 224·66+Δ−R₂₉₂ over all 4092 choices of L for the two corrections. The least value is −768. Adding 96(360−β)+224(β−292) gives at least 5760 at β=292 and 6272 at β=296. Both are positive. This proves part 2. The checker asserts each inequality of this section for β=292,296,…,340.

## Part 3: the coset reduction

Now D′=0 and d=0, so D is quadratic or lower and K=A+L+D lies in the coset of B. For L=0 the word A lies in the coset of B. Suppose the coset contains a word B⁰ equivalent to a listed model. Transport everything to the coordinates of the model. The quadratic T′, or T when L=0, has the polar of the model quadratic q. By the translation argument at [552](biased552.md) it may be taken to be q or q+1, at the cost of changing K by T′ times a linear word, which vanishes on the counted level and shifts frequencies on the other, plus a quadratic or lower word. Thus the pairs (K,T′) with K in the coset are covered by K=B⁰+V, with T′ equal to q or q+1 and V quadratic or lower.

For each model the checker runs the [six plus four scan](aff528.md) through the caps at β=292,

    h ≤ 109 on the level of 528 points,    h ≤ 117 on the level of 496 points,

which are ⌊(b(n,292)−80n−1024)/224⌋. For every correction it records the L=0 margin c−b(n,292). For those with h≤99, respectively h≤85, it runs through all nonconstant L and records the affine margin 224h+Δ−R₂₉₂(n,n′). These limits are ⌊22272/224⌋ and ⌊19200/224⌋. A positive margin at 292 stays positive at every larger β. A margin m≤0 becomes positive once 224(β−292)>−m.

The words of weight at most 304 with fourth part Γ(Q) are classified: weights [232, 260, 264, 268](quartic10.md) with one class each ([form10.md](form10.md), [b536.md](b536.md)), then [272](form272.md), [276](form276.md), [280](form280.md), [284](form284.md), [288](form288.md), [292](form292.md), [296](form296.md), [300](form300.md), [304](form304.md) with 3, 2, 3, 5, 16, 26, 61, 135, 335 classes. All weights are multiples of four. The checker first verifies for each of the 590 models that it has the stated weight, degree four, and fourth part equal to the divided square of the nonsingular polar of its quadratic. At the end it prints the following table.

| Weight | Classes | Least h, 528 points | Least h, 496 points | Least L=0 margin | Classes within the affine limit | Least affine margin |
|---:|---:|---:|---:|---:|---:|---:|
|232|1|66|110|3264|1|−768|
|260|1|86|90|6208|1|1728|
|264|1|90|86|6944|1|2496|
|268|1|90|86|6944|1|2496|
|272|3|86|82|6208|3|1728|
|276|2|94|82|6272|2|4320|
|280|3|90|86|6944|2|2496|
|284|5|98|102|8144|1|4352|
|288|16|86|90|6208|2|1728|
|292|26|102|90|6560|0|—|
|296|61|98|94|6560|2|4352|
|300, class 1|1|66|110|3264|1|−768|
|300, other classes|134|86|90|6208|4|1728|
|304|335|98|94|7104|3|4352|

Every L=0 margin is positive. Every affine margin is positive except for the minimum model and for class 1 at weight 300. Their margin −768 becomes positive at β=296.

Class 1 at weight 300 lies in the coset of the minimum model. Indeed the checker finds for it a correction K with h=66 and an affine λ such that K+Tλ has weight 232. By the next section that word lies in a translate of the coset. The checker confirms this directly: it builds the word, counts its weight, and finds a vector u such that the translate by u differs from the representative by a quadratic or lower word. So the coset itself contains a word of weight 232, and [that word is the minimum model](quartic10.md). The two rows agree in every column, as they must.

*Proof of part 3.* Let the coset of B contain a word B⁰ of weight at most 304. If β=292 take B⁰=B, one of the twenty-six classes at 292, all with positive margins. If β≥296 take any such B⁰. Its row has both margins positive at β. Either way the requirement for L=0 and the requirement for nonconstant L fail. ∎

The scan is able to fail. The affine test does not exclude the minimum coset at β=292. The L=0 test does not exclude it at the allowance of w=464: its least cost is 68544 against 78720, as in [tenzero.md](tenzero.md). Both are printed.

## Translations and part 4

For a vector u put ℓ_u(x)=Q(u,x). The derivative of Γ(Q) in direction u is qℓ_u plus a quadratic, for any quadratic q with polar Q. For u=e₁ in a symplectic basis this is the identity used for [Fact 2](form292.md), and both sides are additive in u modulo quadratics. Hence

    B(x+u) ≡ B(x)+q(x)ℓ_u(x)    modulo RM(2,10).

So the cosets B+qℓ+RM(2,10) with ℓ linear are the translates of the coset of B, and each has the same weights as the coset of B. The checker verifies the displayed congruence for each of the 590 models and every u.

Let K lie in the coset of B, let T′ be a quadratic with polar Q and n′=wt T′, let h be the weight of K on T′=0, and let W be the transform of T′(−1)^K. For an affine λ the word K+T′λ has h ones on T′=0 and (n′−W(λ))/2 ones on T′=1. It lies in a translate of the coset, so its weight is at least μ. The same holds for λ+1. Therefore

    |W(λ)| ≤ n′+2h−2μ    for every λ.

Every W(λ) is four modulo eight. This is the [uniform congruence](genzero.md) after a translation that brings T′ to the model quadratic or its complement, which changes W by signs only. The checker also asserts it for every correction it meets. Moreover Σ W(λ)²=1024n′ over the 1024 linear λ. Since n′≥496>20², some |W(λ)| is at least 28. Hence

    h ≥ μ+14−n′/2.                                                    (∗)

*Proof of part 4.* Take K=A and T′=T. The outer inequality of the L=0 requirement gives h≤109−(β−292) for n=496 and h≤117−(β−292) for n=528. With (∗) this reads μ+β≤635, respectively μ+β≤659. Both μ and β are multiples of four. ∎

By part 3, (∗) gives h≥74 on every level of 528 points, for L=0 and for nonconstant L alike. On a level of 496 points it gives nothing beyond h≥66.

The same argument applies to every coset, whether or not it occurs in a configuration. **On the level of 528 points a correction has level weight 66, and then the coset is the minimum coset, or level weight at least 74.** Indeed if h≤70 then some K+T′λ has weight at most 70+(496−28)/2=304, so the coset is one of the 590 classified ones. Among them only the minimum model and class 1 at weight 300 have a correction with h below 86 on that level, and both lie in the minimum coset.

## What remains at each weight

The caps shrink by four for each step of eight in w. After the theorem a surviving configuration has D′=0, μ≥308 and

| | Requirement | Nonempty only for |
|---|---|---|
| L=0, n=496 | 74 ≤ h ≤ 109−(β−292) on 528 points | β ≤ 324 |
| L=0, n=528 | h ≤ 117−(β−292) on 496 points | β ≤ 340 |
| L nonconstant, (n,n′)=(496,496) | 74 ≤ h ≤ 77−(β−292) on 528 points | β ≤ 292 |
| L nonconstant, (496,528) | none | never |
| L nonconstant, (528,496) | 74 ≤ h ≤ 99−(β−292) on 528 points | β ≤ 316 |
| L nonconstant, (528,528) | h ≤ 85−(β−292) on 496 points | β ≤ 308 |

The last column uses h≥66 on 496 points and h≥74 on 528 points. The limit 77 is ⌊17408/224⌋. In particular **for t=992 the difference L vanishes at every open weight**, so F also ignores the radical. For t=1056 it vanishes for w≥640.

**The open fixed-radical weights are now 616, 624, …, 648 for t=992 and 616, 624, …, 680 for t=1056.**

Two ways to continue are visible.

*More classes.* Suppose the classes of weight at most μ₀ are listed and every one has threshold at most its own weight in the checker. Then μ≥μ₀+4 and every β≤μ₀ is closed. By part 4, for t=992 every β>628−μ₀ is closed as well. So μ₀=308 would also close β=324, μ₀=312 would also close β=320 and 324, and μ₀=316 would close t=992 completely. For t=1056 one would need μ₀=328. The numbers of classes at 292, 296, 300, 304 are 26, 61, 135, 335. The enumerations produced 0.2 and 0.6 million records with section cutoff 62, then 3.8 and 11.5 million with cutoff 66, and the run at 304 takes fifteen minutes. A light nonsingular eight-flat of weight at most 66, which the enumeration needs, is proved at [300](form300.md) and [304](form304.md), and below for 308 and 312. We have no such proof at 316.

*A gap for level weights.* In all 590 classified cosets the corrections within the caps have level weight 66, only in the minimum coset on the level of 528 points, and otherwise at least 86 there and at least 82 on the level of 496 points. If these two bounds held for every coset with μ≥308, then t=992 would be closed for w≥632, and t=1056 would be closed for w≥656. What is proved is the bound 74 on the level of 528 points, from (∗), and the [general bound 66](../spectral/zero.md) on the level of 496 points.

## Light eight-flats at 308 and 312

These two arguments are not used above. They are recorded for the continuation. Use the notation and the three facts of [form292.md](form292.md), and suppose that every nonsingular eight-flat has weight at least 70. As at [300](form300.md), no hyperplane weighs 144, a hyperplane of weight 140 is constant along its vector, and for a covector a with such a hyperplane P={a=j} the quotient g of B on P has weight 70, degree at most four, and transform ĝ(b)=(H(b)+εH(a+b))/4, which is two modulo four, for b orthogonal to a and outside {0,a}. Since 70·186 exceeds 255·36, some |ĝ(b)| is at least 10.

*Weight 308.* The hyperplane weights are 140, 148, 152, 156, 160, 168, so h(a)=H(a)/4 has magnitude 1, 3 or 7. As Σh²=308·716/16=13783 exceeds 9·1023, some |h(a)|=7. Fix it. Then |ĝ(b)| is 2, 6, 10 or 14. Magnitude 10 needs the magnitudes 7 and 3, and magnitude 14 needs 7 twice. Choose b in its class with |h(b)|=7. The lighter half R of P cut by b weighs 70−|ĝ(b)|. It lies in the lighter hyperplane of b. Otherwise the third hyperplane through R would weigh 2(70−|ĝ(b)|)<140. So B on R is constant along vₐ and v_b, and the six-bit quotient g₂ has weight 15 or 14 and degree at most four. Weight 15 is odd, which is impossible. So no |ĝ(b)| equals 10, and all magnitudes are 2, 6 or 14. For weight 14 the coefficients (ĝ(c)+ε′ĝ(c+b))/4 of g₂ are two modulo four, and the possible numerators 28, 20, 16, 12, 8, 4 leave only magnitude two. This contradicts 14·50=700.

*Weight 312.* The hyperplane weights are 140, 148, 152, 156, 160, 164, 172, so F(a)=H(a)/8 takes the values 0, ±1, ±2, ±4. By Fact 3, ψ=F+1 modulo two, so the number N₁ of nonzero a with |F(a)|=1 is 495 or 527. With N₂ and N₄ counting magnitudes two and four, Parseval gives N₁+4N₂+16N₄=312·712/64=3471 and N₂+N₄≤1023−N₁. Hence N₄≥72. Fix a with |F(a)|=4. Then ĝ(b)=2(F(b)+εF(a+b)) has magnitude 2, 6 or 10, and magnitude 10 needs the magnitudes 4 and 1. Choose b in its class with |F(b)|=4. The lighter half R of P cut by b weighs 60 and lies in the lighter hyperplane of b, as before. The six-bit quotient has weight 15, which is odd. ∎

## Verification

From the degree11 directory, with GNU C++17 and assertions enabled:

    g++ -O3 -march=native -std=c++17 -DWITH304 check_fixedrad_cosets.cpp -o /tmp/cosets && /tmp/cosets summary

This takes about three minutes and 14 MB beside check_aff528.cpp and the model headers from 272 through 304. It prints the table by weight for the 590 cosets, the two excesses of part 2, the control, the arithmetic of part 4, the classes with a correction of level weight 66, and the classes with threshold above 292. The last two lists consist of the minimum model and class 1 at weight 300, both with threshold 296. Without the argument it also prints two lines for each coset. With -DWITH300 it covers the 255 classes through 300, with -DWITH296 the 120 classes through 296, and without an option the 59 classes through 292.

There are three scripts. [verify_fixedrad.sh](verify_fixedrad.sh) runs the classification at 296 and the coset test through 300 with all lines, with [recorded output](fixedrad_checks.txt). [verify_600f.sh](verify_600f.sh) runs the classification at 300, with [recorded output](fixed600f_checks.txt). [verify_608f.sh](verify_608f.sh) runs the classification at 304 and the coset test through 304, with [recorded output](fixed608f_checks.txt).
