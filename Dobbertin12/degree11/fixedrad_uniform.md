# Fixed radical beyond 584: what is uniform in the weight

Let t=992 or 1056 and let J be constant on the radical. Keep the notation of [the exclusion at 584](biased584f.md): on ten core bits x and the radical bit z

    T=T(x),    J=B(x),    F=A(x)+zL(x),

with A+B quadratic or lower, L affine, n=wt T and w=2β, where β=wt B is a multiple of four. The open weights are β=292,…,324 for n=496 and β=292,…,340 for n=528. Call B+RM(2,10) the coset of B. It consists of the words B+V with V quadratic or lower.

**Theorem.** Suppose such a configuration exists with β≥292. Then

1. L is not the constant one.
2. If L is nonconstant, then D′=0 and D vanishes on L=0, in the notation below.
3. The coset of B contains no word of weight at most 296.

In particular **w=584 and w=592 are impossible for t=992 and for t=1056**. At every larger weight the core satisfies wt(B+V)≥300 for all quadratic or lower V.

This is computer-assisted. Parts 1 and 2 use one computation on the minimum coset. Part 3 uses the classifications of all words of weight at most 296 and one scan for each of the resulting 120 classes. None of the scans depends on w.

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

The words of weight at most 296 with fourth part Γ(Q) are classified: weights [232, 260, 264, 268](quartic10.md) with one class each ([form10.md](form10.md), [b536.md](b536.md)), then [272](form272.md), [276](form276.md), [280](form280.md), [284](form284.md), [288](form288.md), [292](form292.md), [296](form296.md) with 3, 2, 3, 5, 16, 26, 61 classes. All weights are multiples of four. The checker first verifies for each of the 120 models that it has the stated weight, degree four, and fourth part equal to the divided square of the nonsingular polar of its quadratic.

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

Every L=0 margin is positive. Every affine margin is positive except for the minimum coset, whose margin −768 becomes positive at β=296.

*Proof of part 3.* Let the coset of B contain a word B⁰ of weight at most 296. If β=292 take B⁰=B, one of the twenty-six classes at 292, all with positive margins. If β≥296 take any such B⁰. Its row has both margins positive at β. Either way the requirement for L=0 and the requirement for nonconstant L fail. ∎

The scan is able to fail. The affine test does not exclude the minimum coset at β=292. The L=0 test does not exclude it at the allowance of w=464: its least cost is 68544 against 78720, as in [tenzero.md](tenzero.md). Both are printed.

## What remains at each weight

The caps shrink by four for each step of eight in w. After the theorem a surviving configuration has D′=0 and

| | Requirement | Nonempty only for |
|---|---|---|
| L=0, n=496 | h ≤ 109−(β−292) on 528 points | β ≤ 332 |
| L=0, n=528 | h ≤ 117−(β−292) on 496 points | β ≤ 340 |
| L nonconstant, (n,n′)=(496,496) | h ≤ 77−(β−292) on 528 points | β ≤ 300 |
| L nonconstant, (496,528) | none | never |
| L nonconstant, (528,496) | h ≤ 99−(β−292) on 528 points | β ≤ 324 |
| L nonconstant, (528,528) | h ≤ 85−(β−292) on 496 points | β ≤ 308 |

The last column uses h≥66. The limit 77 is ⌊17408/224⌋. In particular **for t=992 and w≥608 the difference L vanishes**, so F also ignores the radical.

In all classified cosets the level weights within the caps are 66, attained only in the minimum coset on the level of 528 points, and then at least 86 there and at least 82 on the level of 496 points. If this gap held for every coset it would close t=1056 for w≥656 and reduce t=992 for w≥632 to the level words of weight 66. We have no proof of the gap.

The open fixed-radical weights are now 600, 608, …, 648 for t=992 and 600, 608, …, 680 for t=1056. To continue with this method one needs the classes of weight 300 and beyond. The sufficient condition at each β is that every class of weight β has threshold at most β in the checker.

## Verification

From the degree11 directory, with GNU C++17 and assertions enabled:

    g++ -O3 -march=native -std=c++17 -DWITH296 check_fixedrad_cosets.cpp -o /tmp/cosets && /tmp/cosets

This takes about 25 seconds beside check_aff528.cpp and the model headers from 272 through 296. It prints two lines for each of the 120 cosets, the two excesses of part 2, the control, and the list of cosets with threshold above 292, which consists of the minimum coset with threshold 296. Without -DWITH296 it covers the 59 classes through 292. [The combined script](verify_fixedrad.sh) also runs the classification at 296, with [recorded output](fixedrad_checks.txt).
