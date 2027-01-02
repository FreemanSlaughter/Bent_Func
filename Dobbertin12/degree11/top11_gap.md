# A level gap for the varying radical: the cell (5,0)

**Work in progress. Not refereed.** Proved here, with exact certificates: w≤848 at t=992 and w≤896 at t=1056 in the cell (5,0), given the cubic split of [top11_rows.md](top11_rows.md), which is itself unrefereed. The section on the cell (4,1) is scratch.

## Result

Use the [rank-ten normalization](allranks.md) and the notation of [r10pairs.md](r10pairs.md): e=0, T=q on ten core bits, n=wt q, F=A+zM, J=B+zL, P the common polar of M and L, i=rank(P)/2, j=rank(P+Q)/2.

**Theorem (computer-verified).** In the cell (i,j)=(5,0) we have w≤848 at t=992 and w≤896 at t=1056.

The previous bounds were 948 and 984 in [r10lp.md](r10lp.md) and 896 and 944 in [top11_rows.md](top11_rows.md). After this theorem the largest entries of the [current table](top11_table.md) are the cell (4,1), with 872 at t=992 and 912 at t=1056. So the column maxima become **872 at t=992 and 912 at t=1056**. The column t=1024 is unchanged at 800.

The argument is the method of [fixedrad_end.md](fixedrad_end.md) transplanted to the varying radical. Its two parts are the same: the refereed level-gap enumeration of fixedrad_end.md, and a test that every light level fails. The test is new. It uses the odd quarter of X, which the fixed radical never needed.

## Answers to the three questions

**What replaces the core and its coset.** In general the X side carries the pair (T′,K″) with T′=q+M and K″=F₀+u+qM+q, where u=(X₀−X₁−4M)/8 mod 2. By Lemma A of top11_rows.md the fourth part of K″ is Γ(P+Q), the divided square of the polar of T′. For j=5 this is the level problem of fixedrad_end.md verbatim. For j≤1 it degenerates, since K″ is cubic. In the cell (5,0) the budget forces M=q at large w, so T′=0. Then the relevant level object is the pair (q,A) with A=F₀. **A lies in the coset of B modulo quadratics**, because F+J is quadratic. So the ten-bit core B and its coset survive unchanged, and the level is q=0, of 1024−n points.

**What grows with w.** The allowance b=136n+63232−112w of [aff528.md](aff528.md) falls by 112 per unit of w, exactly as in the fixed case. With M=q the inactive F ones cost 224 each, and the active points cost nothing in the even quarter. They are charged in the odd quarter instead, see the local inequality below. At large w the level weight h=wt(A on q=0) must be small.

**The light list.** The level-gap enumeration of fixedrad_end.md lists every (A,q) with h≤86 on a level of 528 points and every one with h≤82 on a level of 496 points. Its records are the light sections. There are three types, of classes 232, 260, and 272.3. None is excluded by an earlier note in the varying case: classes I and II at [584](vary584v.md) have the core of weight 232 and class III the core of weight 260. Here every record fails the active transform test, at every w above 810 and 824 respectively.

## The active transform test

Write O=(X₀−X₁)/2 on the ten core bits. By [r10pairs.md](r10pairs.md), section "Two Parseval equations", the normalized coefficients of X₀−X₁ lie in {0,±1}. So the unnormalized transform of O satisfies |Ô(b)|≤512 for every b.

Let W be the unnormalized transform of the active level signed by A, that is of q(−1)^A. Fourier inversion gives

    Σ_{q=1} (−1)^A O = 2⁻¹⁰ Σ_b Ô(b) W(b) ≤ L1/2,     L1 = Σ_b |W(b)|.                  (1)

This holds for every A and every M. It is useful only when L1 is small. Cauchy-Schwarz gives L1≤1024√n, and then (1) says nothing, since the left side is at most 18n.

**Local inequality (the reason (1) bites).** At an active point with M=1 the two F values differ, so (−1)^A X₀≡2 and (−1)^A X₁≡6 modulo eight. Enumerating the pairs with |Xᵢ|≤18, the local cost d(X₀)+d(X₁)+R²/4 of fixedrad_end.md, with R=(X₀+X₁)/2, is at least 8(18−(−1)^A O). Equality holds for (−1)^A O=18 and −14. So if M=q, the active level costs at least 144n−4L1 by (1). The certificates do not use this inequality. They use (1) as a row, and the pointwise check covers all states.

**Records.** The program [top11_gap_l1.cpp](top11_gap_l1.cpp) reruns the records of fixedrad_end.md and computes L1 for each. L1 is an invariant of a record, since affine maps and the addition of T′ times an affine word only permute and negate W.

| Level points | h | Records | Class of the light word | Peak | L1 |
|---:|---:|---:|---|---:|---:|
| 528 | 66 | 264 | 232 | 164 | 11296 |
| 528 | 86 | 43578 | 260 | 148 | 13376 |
| 496 | 82 | 48779 | 272.3 | 148 | 13880 |

Each L1 is constant on its records. For class 232 the record is B₀=1+σ₃+σ₄ with q=σ₂, and then W depends only on the weight of the frequency: 164 at weights 0 and 10, −164 at 9, ±28 at weights 1, 2, 7, 8, and ±4 elsewhere. The checker recomputes this model directly.

For comparison, 144n−4L1 is 26240 and 17920 at t=992 and 20512 at t=1056. Adding 224h for the level gives 41024, 37184, and 38880. Against b this already gives w≤800, 832, and 856 for the records, before any linear program.

## Proof of the theorem

The certificates follow [top11_rows.md](top11_rows.md). Its weight leaves fix some of the four quadratic weights wt M, wt(q+M), wt L, wt(q+L). A leaf is plain, with the rows of [r10lp.md](r10lp.md) only, or it is split by h=wt(A on q=0).

* **Record leaf,** h≤86 at t=992 and h≤82 at t=1056. Then (A,q) is equivalent to a record, so L1≤13376, respectively L1≤13880. The leaf adds the rows Σ_{q=1} f≤h_rec and the row (1) with this L1. The local label is (−1)^f(x−y)/2 on X states with q=1, where f=A.
* **Non-record leaf,** h≥90 at t=992 and h≥86 at t=1056. The level weight is 2 modulo four by the [weight congruence](genzero.md), as used in fixedrad_end.md, so these are the next admissible values. The leaf adds the row Σ_{q=0} f≥90, respectively ≥86, and then applies the cubic split of top11_rows.md: a case II leaf with its sixteen rows, and a case I tree over Dickson boxes.

The split leaves occur only where the plain bound is above the target. The largest bounds are

| t | Record leaves | Case II | Case I | Bound on w |
|---:|---:|---:|---:|---:|
| 992 | 810.71 | 822.57 | 848.36 | 848 |
| 1056 | 824.46 | 868.71 | 897.14 | 896 |

**Why the floor matters.** In the optimal solution of the program of r10lp.md at t=992 with M=q, the X side has exactly 66 inactive F ones on q=0, at the sextic floor 66, and the active level is free, with X₀=−X₁=±18. This is the shape of the 232 record. Raising only the row for A on q=0 from 66 to 90 moves the optimum of case I from 898.33 to 848.36. Adding the level-gap floors to the other coset words of the split changes nothing at t=992. So the record test and the single row for A do all the work.

## Dependencies

* The level bound and the records of [fixedrad_end.md](fixedrad_end.md), refereed. Only the records of the enumeration are used, not the coset tests of fixedrad_uniform.md.
* The congruence h≡2 modulo four of [genzero.md](genzero.md), as used in fixedrad_end.md.
* Lemmas A and B and the case split of [top11_rows.md](top11_rows.md), not refereed. Without the split the non-record leaf gives only 908.71 at t=992.
* The rows of [r10lp.md](r10lp.md), with the simultaneous normal forms cited there.

## Verification

From the degree11 directory:

    bash verify_top11_gap.sh

This takes about 25 seconds. It reruns the level-gap enumeration of fixedrad_end.md (level8_support, level8_lift.py, level8_scan, level8_glue) and [top11_gap_l1.cpp](top11_gap_l1.cpp), asserts the three rows of the table of records, and runs [check_top11_gap.py](check_top11_gap.py). The checker verifies [top11_gap.json](top11_gap.json) in exact integer arithmetic, pointwise at every local state, together with the covering of all quadratic weights, the Dickson tree, and the adjacency of the record and non-record limits. It recomputes the class-232 model directly and tests the identity (1) on random data. Eight negative controls must be rejected: the record leaf without the row (1), the row (1) with the generic value 22806 of Cauchy-Schwarz, a non-record leaf that leaves h=90 uncovered, the sign of O reversed, a tree child removed, a lower claimed bound, a missing weight leaf, and the certificate applied to the cell (4,1). The transcript is [top11_gap_checks.txt](top11_gap_checks.txt). The generator is [top11_gap_gen.py](top11_gap_gen.py) (3 seconds, needs highspy as r10lp_gen.py does).
