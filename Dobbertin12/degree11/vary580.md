# Two varying-radical classes at weight 580

Let J be a quartic on eleven variables with fourth part Γ(Q), where Q is alternating of rank ten. Write J=B(x)+zL(x) with z the radical bit and x on ten bits. A fixed radical gives a weight divisible by eight by the [ten-bit weight rule](quartic10.md), so at weight 580 the word L is nonzero. There are **exactly two affine classes** of weight 580.

| Class | B | L | Section weights |
|---|---|---|---:|
|A|1+σ₃(x)+σ₄(x)|x₁(1+x₂+x₃+x₄+x₅+x₆)|232, 348|
|B|[m≡0 or 3 mod 4], m=(&#124;S&#124;+&#124;T&#124;+&#124;U&#124;)/2−2|(1+x₁+x₂)(1+x₁+x₃)|260, 320|

Here σᵢ is elementary symmetric. In class B the sets S,T,U are even subsets of blocks of sizes 7,3,3 as in the [model of weight 260](form10.md), and x₁,…,x₆ are the free coordinates of S. In class A the polar Q is that of σ₂, and in class B that of m modulo two. In both classes the two normals of L pair to one under the inverse polar, so pol L has rank two and Q+pol L has rank eight. The [rank pair](r10pairs.md) is (1,4) in both. In particular weight 580 is not excluded by the fourth part alone, unlike [556](gap556.md) and [564](gap564.md). The classification concerns J only. For the Walsh problem, balanced parity t=1024 is excluded for [class A](balanced580.md) and for [class B](balanced580b.md). The biased values t=992 and t=1056 remain open for both classes. [A setup note](biased580.md) records the templates and the budget of the comparison.

## Admissible radical differences

Put d equal to the polar rank of L and m=wt L. A nonzero affine L costs at least 696 by the [affine case](r10pairs.md). For d>0 use

    580 = m + 2 wt(B(1+L)).

The [product floors](vary544.md) on wt(B(1+L)) at d=2,4,6,8,10 are 32,42,42,40,50. The [checker](check_vary580.py) recomputes them from the 512 simultaneous normal forms. A quadratic of rank d on ten bits has weight 512 or 512±2^(9−d/2). Comparing (580−m)/2 with the floor at each of the fifteen pairs leaves

    (d,m) = (2,256), (2,512), (4,384), (6,448), (8,480).

Rank ten fails since its largest product weight is (580−496)/2=42<50.

**Balanced L.** Let (d,m)=(2,512), so L=ab+c for affine words a,b,c with independent linear parts. The zero set of L is the union of the four seven-flats a=α, b=β, c=αβ, with common direction V of dimension seven, and the product weighs 34. The form Q has rank at least four on V. Hence each restriction of B to one of the flats has degree four with nonzero fourth part Γ(Q|V). Its weight is even and at least eight. Four such weights with sum 34 would be 8,8,8,10. But a word of degree at most four on seven bits cannot have weight ten. Indeed for its support Σ fg vanishes for all affine f,g, since the product with the word has degree at most six. The affine evaluations on the support are therefore a self-orthogonal code of dimension at most five, so the support lies in a four-flat. On that flat the word is orthogonal to all quadratics, hence is affine there and has weight 0, 8, or 16. This excludes balanced L. The [second program](check_spaces580.cpp) confirms it by direct enumeration for the minimal sections below.

**Rank eight.** The product weighs 50. The checker finds floors 40,50,50,58,56 at complementary ranks 2,4,6,8,10 of Q+pol L. Thus complementary ranks two, four, and six all pass the floor, and the [rank-eight argument at 576](vary576.md) does not apply as it stands. We treat rank eight by the signed comparison below, together with ranks four and six.

## Minimal transverse section

Replace z by z plus an affine word to minimize b=wt B. As in [the transverse argument](vary552.md) the unnormalized transform D of L(−1)^B satisfies

    |D(a)| ≤ D(0)=580−2b,     mean D²=m.

The [ten-bit weights](quartic10.md) are multiples of four, so D(0) is 4 modulo 8. Since m≥256 we need D(0)≥20. At D(0)=20 the [congruence argument](gap540.md) gives m≤248. It uses only that L is quadratic of positive rank, so that its weights on nine-flats and eight-flats are divisible by four. Hence D(0)≥28 and b≤276. The ten-bit classifications give [one model each](form10.md) at 232,260,264, [one at 268](b536.md), [three at 272](form272.md), and [two at 276](form276.md). The checker rebuilds all nine from their integer words and verifies degree four, the fourth part Γ(Q), and nonsingular Q for each.

## Rank two

Here L indicates an affine eight-flat. For each model the checker runs over all 697004 flats by the two smallest normals and both offsets, as at [572](vary572.md). It lists the flats with the required D(0) and computes the absolute peak of D for each.

| b | Model | Flats with D(0)=580−2b | Peaks | Minimal |
|---:|---:|---:|---|---:|
|232|1|16632|116|16632|
|260|1|35|60|35|
|264|1|50|60 (20 flats), 116 (30)|0|
|268|1|30|116|0|
|272|1|0| |0|
|272|2|0| |0|
|272|3|1|60|0|
|276|1|3|60 (1), 116 (2)|0|
|276|2|0| |0|

A peak above D(0) contradicts minimality of b. Only b=232 and b=260 remain. The rejected rows are nonminimal sections of the same two classes.

## Ranks four, six, and eight

Use the [signed comparison](gap564.md). Let F be the unnormalized transform of the indicator B. The normalized transform of (−1)^L is supported on a linear d-space R of frequencies, where it equals 2^(−d/2)S for a quadratic sign S with S(0)=1. This S is bent on R because its transform along R is 2^(d/2)(−1)^L. The weight condition is

    Σ_{a∈R, a≠0} F(a)S(a) = −N,     N=b+2^(d/2)(b+m−580).

Thus N equals 5b−784, 9b−1056, 17b−1600 at d=4,6,8. For d=4,6 the checker lists the spaces whose absolute sum of F reaches N by the [five-plus-five projection](vary568.md). For d=8 it takes all 174251 eight-spaces as annihilators of planes, using one Walsh transform of |F| to evaluate the absolute sums. On each retained space it lists every quadratic sign attaining −N. A sign on a new coset is the old sign times an affine sign, and a branch is dropped only when its loss against the most negative sum exceeds the remaining budget. Each sign found is then tested for bentness by a transform along the space.

| b | Model | Rank 4: spaces, signs | Rank 6: spaces, signs | Rank 8: spaces, signs |
|---:|---:|---:|---:|---:|
|232|1|14652, 7920|792, 16632|1705, 7920|
|260|1|127, 6|617, 0|2479, 0|
|264|1|47, 0|262, 0|211, 0|
|268|1|75, 0|452, 0|1306, 0|
|272|1|43, 0|161, 0|99, 0|
|272|2|63, 0|231, 0|413, 0|
|272|3|11, 0|87, 0|127, 0|
|276|1|35, 0|112, 0|934, 0|
|276|2|0, 0|106, 0|199, 0|

**No sign in the table is bent.** Hence L has rank two. The second program repeats this table independently. It lists all 53743987 four-spaces and six-spaces and all 174251 eight-spaces from reduced echelon bases, with no projection, and uses a different basis order in the sign search. At ranks four and six it also tries every quadratic part with all linear terms, with no pruning. All 36 rows agree, including the rank-two counts.

The same routines detect the earlier classes. At weight 544 the model of weight 232 has 792 bent signs at rank four, at 548 it has 792 at rank six, and at 560 it has 220 at rank eight. These are the cliques on five, seven, and nine of the [twelve points](split10.md) and give the classes at [544](vary544.md), [548](model548.md), and [560](rank8_560.md). At 576 and 572 the second program reproduces the recorded space counts of [those](vary576.md) [notes](vary572.md) for every model above 232.

## The two classes

**Class A.** Use [odd subsets of twelve points modulo complements](split10.md), with coordinates (x,parity x,1). Permutations act affinely and preserve B. Choose a pair and a disjoint five-set. Impose even parity on the pair and odd parity on the union of the five-set with one member of the pair. Either member gives the same flat. The pair {1,12} and the five-set {2,…,6} give the displayed L. There are 66·252=16632 choices. The checker verifies that the eleven adjacent transpositions preserve B and that the 16632 flats form a single orbit under them.

**Class B.** The flat x₁=x₂=x₃ consists of the even subsets S containing all or none of the first three points of the seven-point block. Permutations of the seven points preserve B. The 35 flats are a single orbit under the six adjacent transpositions, one flat for each triple.

**Completeness.** Let J have weight 580. Shear z so that the section z=0 is minimal, and move it to its model by an affine map of the core. Such a map carries Q to the polar of the model since the [fourth part determines Q](form276.md). The radical difference becomes one of the listed flats for b=232 or b=260, and a stabilizer of the model moves it to the representative. The two classes are distinct because every affine equivalence preserves the radical and hence the set of transverse sections. Class A has a section of weight 232 and class B has none.

For each of the 1024 slopes the two parallel transverse sections have weights (580±D)/2. The checker counts the lighter one directly.

| Class | Lighter section weight: number of slopes |
|---|---|
|A|232: 4, 264: 20, 268: 20, 276: 40, 280: 100, 284: 240, 288: 600|
|B|260: 20, 264: 24, 272: 4, 276: 36, 280: 120, 284: 240, 288: 580|

It also evaluates both representatives on all 2048 points. Each has weight 580, degree four, fourth part Γ(Q) with radical z, and ranks 2 and 8 for pol L and Q+pol L.

## Verification

In the degree-eleven folder, with NumPy 2 and assertions enabled, run

    python3 check_vary580.py
    g++ -O3 -march=native -std=c++17 check_spaces580.cpp -o /tmp/spaces580
    python3 check_vary580.py tables | /tmp/spaces580 | python3 check_vary580.py compare

The first command takes about forty seconds and the enumeration about one minute. The second program asserts that its own nine model tables equal those of the checker. The completeness of the nine ten-bit models is taken from the cited classifications and is not recomputed here.
