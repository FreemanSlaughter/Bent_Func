# A linear system for four budget steps at 656

**Result.** The four budget steps of class t3 with b<16 are excluded by a linear system over F₂ for the coefficients of C. This replaces the period test for these steps in [the last stage](finish656.md), under Two exceptional masks, and in [the joint comparison](joint656hi.md). With binary sums of the direction vectors, as required, the period test does not exclude them.

## The four steps

Of the 9,269 budget steps of [the last stage](finish656.md) the incidence tests leave 5,638. Exactly four of these have b<16, all in t3. They are the steps b:e equal to 0:688, 2:681, and 5:674 of the quadratic mask 36292490493952, and 0:688 of 36292624711680. The [checker](check_linsys656.py) recomputes this selection with the incidence tests of [check_finish656.py](check_finish656.py).

The period test joins the points of a section along the radical of its polar with the routine join of [check_high640.py](check_high640.py). The polar is written in the direction basis of the cut, so a radical code stands for the binary sum of the basis vectors it selects. As first written, that routine formed the integer sum instead. The two differ when selected basis vectors overlap. On the tight cuts defined below, for either mask, they differ for 84 of the 756 nonzero radical codes of sections of rank six. With integer sums the routine finds 40 classes and 31 periods, along each of which the derivative of R has degree at least four. With binary sums there are 120 classes and no period at all, so the period test fails for all four steps.

## Forced pairs

Fix one of the four steps, with cap e on the cost, and suppose that a function realizes it. As in [the last stage](finish656.md), b<16 makes the inactive weight vanish on each cut, so K=0, and the C word of section i is quartic or lower with fourth part Gᵢ=Γ(Pᵢ). A section of rank six then has weight at least 32, [as at 624](last624e.md), and one of rank four has a volume as fourth part and weight at least 16. On a cut with all polar ranks at most six let t₀ be 96 for each section of rank six plus 48 for each section of rank four. The cost of every cut is at least Σ3dᵢ, so t₀ above the cap excludes the step. Call the cut tight if it has a section of rank six and the cap is below t₀+36. On a tight cut every section of rank six has weight below 44, since otherwise the cost would be at least t₀+36. By [rigidity](last448.md), applied after adjoining a dummy ninth bit, which doubles the weight to below 88, such a section is invariant along the radical of its polar.

Let u₁,…,u₈ be the direction basis of the cut, the greedy basis of [check_high656hi.py](check_high656hi.py) in which the polars are written. A radical code c of Pᵢ stands for the translation z(c)=c₁u₁+⋯+c₈u₈ of the eleven-bit space, a binary sum. For each point y of a section of rank six on a tight cut and each nonzero radical code c of its polar, call y and y+z(c) a forced pair. Then C(y)=C(y+z(c)). The classes are the connected components of the graph of forced pairs, and C is constant on each class.

Let R be the binary sum of the products of all unordered pairs of distinct monomials of q. Then C+R has degree at most four, [as at 640](high640.md).

## The system

Write c_m and ρ_m for the coefficients of the monomial x^m in the algebraic normal forms of C and R. Here m runs over the subsets of the eleven coordinates, and m⊆y means that the monomial is one at the point y. Let h(y) be the sum of ρ_m over the m⊆y with |m|≥5, the value at y of the part of R of degree at least five.

* The unknowns are the 562 coefficients c_m with |m|≤4.
* Each forced pair {y,y′} gives the equation

      Σ_{m⊆y, |m|≤4} c_m + Σ_{m⊆y′, |m|≤4} c_m = h(y) + h(y′).

**Lemma.** If a function realizes the step, then the coefficients of its C of degree at most four solve the system. So a step whose system is inconsistent is excluded.

*Proof.* Since C+R has degree at most four, c_m=ρ_m whenever |m|≥5. Hence C(y) is the sum of the unknowns c_m over m⊆y with |m|≤4, plus h(y). For a forced pair C(y)=C(y′), and adding the two expansions gives its equation. ∎

Any subset of the equations may be used. The checker uses those of a spanning forest of the graph. Inconsistency is certified by a set S of equations whose left sides add up to zero and whose right sides add up to one. Let w be the set of points lying on an odd number of the pairs in S. The left sides cancel if and only if every monomial of degree at most four is one at an even number of points of w, that is, if w has degree at most six as a word. The right sides add up to the number of points of w where h is one, modulo two.

The system is at least as strong as the period test. Suppose that t is a period of the classes, that is, every point is in the class of its translate by t, and that the derivative of R along t has degree at least four. A solution gives a word C* constant on the classes with C*+R of degree at most four. Then the derivative of R along t is that of C*+R, of degree at most three, a contradiction. Here the classes have no period, so only the system applies.

## The certificate

For each of the four steps the elimination gives 26 forced pairs whose set w is the linear five-flat A spanned by the vectors with bit masks 1, 2, 8, 128, and 1028. This is a direct contradiction.

* A meets six classes, in 2, 2, 6, 6, 8, and 8 points. Since C is constant on the classes, C has even weight on A.
* C+R has degree at most four, below the dimension of A, so it has even weight on A as well.
* Hence R would have even weight on A, but it has 13 points on A for both masks.

| Mask | Step | Tight cuts | Forced pairs | Classes | Periods | Equations | Rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
|36292490493952|0:688|42|27136|120|0|1928|499|
|36292490493952|2:681|42|27136|120|0|1928|499|
|36292490493952|5:674|42|27136|120|0|1928|499|
|36292624711680|0:688|42|27136|120|0|1928|499|

Each tight cut has six sections of rank six and two of rank four, with t₀=672. No cut with all ranks at most six has t₀ above the cap. The rank is that of the left sides in the 562 unknowns.

## Checks

The [checker](check_linsys656.py) does the following.

* It recomputes the selection of the four steps, asserting 9,269 steps in all.
* For every cut it recomputes the polars from q at every point of every section, in the basis used for the translations, and compares them with the polars of the phase test. It also compares their ranks.
* It forms the forced pairs with binary sums, asserts that every translation is a nonzero direction of its cut, and computes the classes by two algorithms.
* It computes R pointwise, as s(s−1)/2 modulo two where s counts the monomials of q equal to one, and its normal form symbolically from the pairs of monomials, and compares the two.
* It solves the system by elimination with the combination of equations tracked. Without the elimination it then checks the certificate by counting: every pair in S is forced, every monomial of degree at most four is one at an even number of points of w, the monomials of degree at least five of R are one at an odd number of points of w in total, and R has odd weight on w. It checks the flat A separately by counting.

The controls have known answers.

* The normal form of random words, and R on random sets of monomials.
* The solver on small systems, consistent and inconsistent.
* The join on a cut whose first two basis vectors 3 and 5 overlap. The binary sums give the directions 6, 8, and 14, and the integer sums of the former routine give only 8.
* On that cut, R equal to the monomial y₃y₄y₅y₆y₇y₁₀ gives an inconsistent system. A known certificate is the six-flat y₀=y₁=y₂=y₈=y₉=0, the union of the forced pairs (y,y+8) with y₃=0 on it, since the monomial is one at a single point of it. Two invalid certificates are rejected.
* Consistent systems whose right side is planted from a random word constant on the classes, on that cut and on the classes of each of the four steps. The solutions satisfy every forced pair, and the certificate of the real step adds up to zero on the planted right side.

In separate runs the checker fails if the translations use integer sums, if the basis is reversed, if only one of the three radical directions is used, or if the quadratic mask is left out of q.

[check_finish656.py](check_finish656.py) can call excluded(n, g, x, r, e) of the checker in place of J.period(n, g, x, r, e). It uses only the files gen*.in and c* of that run. It returns True when the cost of a cut exceeds the cap or when the system is inconsistent, and it verifies the certificate before returning.

## Verification

Run **python3 check_linsys656.py** in this directory with NumPy 2 and GNU C++17. It takes about ten seconds on one core. Its output is the [transcript](linsys656_checks.txt).
