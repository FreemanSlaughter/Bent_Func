# Independent checks of later notes

This page records independent referee reports on notes of the stages after 648. A referee reads the note line by line, recomputes its finite parts with separate code, runs mutation tests on copies of the checkers, and reports what it confirmed, what it only read, and what it did not reach. The full reports are kept with the working files of the session. The unrestricted question remains open.

## The fixed radical for w at least 600

[fixedrad_end.md](fixedrad_end.md) excludes every fixed-radical correction with w≥600 by a level-weight gap: an analytic lemma gives a nonsingular eight-flat of small weight, and an eight-bit enumeration of 92,621 records shows that each would place a word of weight 232, 260, or 272 in a coset that is already excluded.

**Verdict: confirmed.** No mathematical error and no gap was found. The referee checked the copy at b857434, which is byte-identical to the current one for the note, the five level8 programs, the script, the transcript, and every cited note.

* The reduction, the allowance, the reserved charge, the local-cost table, the four numerical bounds of the two cases, and the analytic part of the level bound were derived again by hand.
* The enumeration was reimplemented independently. It checks every label multiset rather than one per orbit, and it finds the same 1,797,376 multisets, the same five supports, and the same four consistent lifts. The 92,621 records agree one for one with the original files. A scan of all 2²⁷ polars for each lift and level, with no prefilter, gives the same retained sets.
* The record words fall into the classes 232, 260, and 272.3, as the coset checker predicts. The thresholds of part 3 of the [uniform test](fixedrad_uniform.md) were recomputed with both versions of that checker.
* Eleven mutations of the test program each make it abort, and [verify_levelgap.sh](verify_levelgap.sh) reproduces its transcript.

The argument is tight in two places, and both depend on μ>272. For L=0 and n=528 it needs h≥86, and class 272.3 has h=82 on that level. For (n,n′)=(528,496) it needs h≥90, and class 260 has h=86 there. The resulting margins are 456 and 896. The condition k≥20 is not needed. Without it the smallest margin is 176.

Four remarks, none of which affects correctness.

1. [genzero.md](genzero.md) states without proof that (X₁−X₀)/32 modulo two has degree at most five, which fixedrad_end.md uses. A proof: X₁−X₀ is a sum of characters with coefficients 0 or ±1, so the coefficient of x^S is divisible by 2^|S|, and after division by 32 it is even for |S|≥6.
2. In the level bound of fixedrad_end.md, "K any word with quartic part Γ₂(Q)" should read "any word of degree at most four with quartic part Γ₂(Q)". The proof uses degree four for P, Pₐ, and the lift.
3. Step 4 of fixedrad_end.md omits the lift V. The scan concerns V+P, which is what the code does.
4. The line "14 column multisets in orbits 1797376" of [levelgap_checks.txt](levelgap_checks.txt) counts multisets, not orbits. The note does not quote this number.

Not reached: the eight-bit table of [quartic8.md](quartic8.md) beyond a rerun of its checker, the moment bounds of [zero.md](../spectral/zero.md), the allowance in [aff528.md](aff528.md), [genone.md](genone.md), [bal560.md](bal560.md), and the classifications through 272.

## The four period steps at 656

[linsys656.md](linsys656.md) replaces the period test for four budget steps of class t3 in [the proof at 656](finish656.md). The count of 13 points of R on the certifying five-flat was recomputed independently for both masks. The note has not yet been refereed.

## The rank-two lemma and the last type at 920

[top9_even920.md](top9_even920.md) proves that when Ξ has rank two with image V, the double contraction of A along V vanishes, so the second difference of q on V is a constant κ. With the pricing of a constant sign product in [upper712.md](upper712.md), this excludes the last type at 920, so w≤912.

**Verdict: confirmed**, conditional on upper712.md and its sources, of which the referee checked the parts used.

* The proof of the lemma was read line by line and is complete. The derivation rule, the power rule i_w(A^[k])=(i_wA)A^[k−1], and the chain P_jA^[2]=0, ℓA^[2]+P₁P₂A=0, ℓ·i_wA^[3]=0, ℓ=0 were checked.
* Ξ computed from the Walsh second digit agrees with the dual of A^[3] in 19,573 instances. In 8,410 random rank-two instances, 3,765 of them nontrivial, the double contraction is zero and Δ²q is constant on the truth table. An exhaustive search over the forms made of at most eight coordinate triples on eleven bits, 8.7·10⁸ forms with 1.5·10⁸ nontrivial of rank two, found no counterexample.
* The total slack 12(41216−84D−65c) equals 1296 at D=412 and c=100. The costs 2400 for κ=0 and 1400 for κ=1, the constants 24 and 28, and the domains of the two pointwise checks were recomputed exactly. The value of b does not enter, so b=4 and b=8 are both covered. The case arithmetic of upper712.md at 920 was redone, and nothing else remains there.
* The two uniform inequalities of the note are equivalent to the two price comparisons.

Problems, none of which affects the claims.

1. The random test of the lemma in the checker counts 1,688 rank-two samples, of which only 558 are nontrivial. In the others some direction of V annihilates A. The checker should count nontrivial instances and assert a floor.
2. The pointwise checks and the summation in the checker type their constants separately. Four mutants pass undetected: 256 or 284 changed in the spectral slack, h=x²/4 changed to x²/5, and the positive-product cost 24 changed to 13. One coefficient table should serve both, with 24 and 28 computed as exact minima.
3. Nothing counts the positive-product branch of the fibre loop. The checker should assert its 5,000 visits.
4. "Tested on 120 random dense forms" should read 40 dense forms with three choices of (w,h₁,h₂) each.
5. The proof of the power rule skips the vanishing terms and does not say that the exchange is a fixed-point-free involution. The derivation rule omits the disjoint case. One sentence each, with no gap.

Of 36 mutants of the checker, 33 were detected.

*Repairs after the review.* All five points were repaired in the note and [checker](check_top9_even920.py). The checker now counts the nontrivial instances, 558 of the rank-two forms and 22 of the 60 images, and asserts a floor. One table of coefficients serves the pointwise checks and the summation, with an assertion that ties the fibre brackets to the even-x spectral terms as the projection requires. The constants 24 and 28 are computed as exact minima and used in the costs, the function h enters the costs through the same code as the pointwise check, and the 5000 visits of the positive-product branch are asserted. Nineteen mutants of the repaired checker were run, including the four that passed before. Eighteen fail an assertion, and the last one, a change in the nontrivial count, changes the transcript. The output is unchanged apart from the new line with the nontrivial counts.

## The cubic split in the cell (5,0)

[top11_rows.md](top11_rows.md) proves two lemmas on the ζ words of rank ten in degree eleven, splits the rank-pair cell (5,0) by their cubic parts, and certifies w≤896 at t=992 and w≤944 at t=1056. It also shows that at t=992 the top of that cell has M=q.

**Verdict: confirmed.** Lemma A, Lemma B for e=0, the remark extending Lemma B to e=1, the exhaustiveness of the split, the two bounds, the claim M=q at t=992, and the table [top11_table.md](top11_table.md) as it stood then.

* Every step of both lemmas was rederived. The split is exhaustive because P=Q makes M+q and L+q affine, so ζ_X+ζ_Z is quadratic and the two ζ words are either both quadratic or both at distance at least 128 from every quadratic.
* The lemmas were tested on 6,014 functions, among them 182 in the cell (5,0) from a family over GF(1024) invariant under multiplication by an element of order 33 or 11, with 102 in case I and 80 in case II and both values of e. Every row of the program was checked on 96 actual functions in the cell with e=0, 80,832 inequalities in all.
* An independent verifier, importing no archive code, recomputed the 343 states, the rows, the floors 232 and 66, the Dickson weights, the coverage, and the trees, and confirmed the largest leaf bounds 6290/7 and 6630/7. Its states, floors, and coefficients agree with the archive on 841,722 combinations. top11_gen.py regenerates top11.json byte for byte.
* The claim M=q at t=992 is certified by four plain Farkas leaves that use only rows of r10lp.md. It does not depend on Lemmas A and B or on the simultaneous normal forms. The archive already had an independent certificate in r10lp_branches.json, checked by `python3 r10lp_check.py --branches`, which r10lp.md does not describe and verify_r10lp.sh does not run.
* Of 481 multiplier and scale mutations, the two verifiers never disagreed, and the 98 accepted ones are valid certificates. All 115 structural mutations and 12 removals of a row family were rejected. Branching on all eight Dickson words gives 898.33 and 944.33 in floating point, so 896 and 944 are the limit of this split with these rows.

Problems, none of which affects the claims.

1. check_top11.py did not check that the certificate file holds both cells with the stated bounds, so a file with one entry passed.
2. check_top11.py did not assert the claim M=q itself, only that the largest live leaf was within the target.
3. check_top11_lemmas.py never samples the cell (5,0). Its twelve samples lie in (4,4), (4,5), (5,4), and (5,5).
4. Two citations were loose: the character expansion of C comes from the normalization of linear11.md, and the fourth part of f from allranks.md.
5. The dependencies paragraph overstated the reliance on all rows of r10lp.md and on the simultaneous normal forms, which are vacuous in (5,0) since P=Q.
6. The control that uses the certificate in the cell (5,1) only exercises the guard on the cell.

*Repairs after the review.* Points 1, 2, 4, 5, and 6 are repaired. The checker asserts the two entries and the bounds 896 and 944, and it checks the claim M=q at t=992 directly, together with the statement at t=1056, with three new negative controls that are rejected. The note cites the right sources, states the dependencies accurately, and the control for (5,1) says that it tests the guard. Point 3 is open: the shipped lemma test does not yet include the symmetric family over GF(1024).

## The level gap in the cell (5,0)

Theorem 1 of [top11_gap.md](top11_gap.md) carries the level-gap method of [fixedrad_end.md](fixedrad_end.md) over to the varying radical in the cell (5,0) and certifies w≤848 at t=992 and w≤896 at t=1056. The section on the cell (4,1) has its own referee.

**Verdict: confirmed.** No mathematical error and no gap.

* Every leaf was recomputed with independent exact code. The largest leaves are 9332/11 at t=992 and 6280/7 at t=1056, both in case I. All 36 weight combinations are covered at each t. The top branch is M=q at both t, and the new rows do not depend on it.
* The level object was rederived: (T′,K)=(q,F(·,0)), of weight t/2 with nonsingular polar and quartic part Γ₂(Q). The level bound of fixedrad_end.md concerns this pair alone and does not depend on balance, w, or the coset of B. The records live on the level q=0, with limit 86 on the 528-point level (t=992) and 82 on the 496-point level (t=1056), and the active transform is that of the level q=1. Since RM(3,10) has rank 165 of 176 on either level, A on q=1 is fixed by the level data up to an affine word, so L1 is an invariant of the record.
* The active transform row was derived and tested on 96 actual functions in the cell. Every level weight is 2 modulo 4, as genzero.md shows, so no value falls between the record leaves and the non-record leaves.
* The constants 11296, 13376, and 13880 were recomputed from two independent sets of 92,621 records, with every record checked for its weight, peak, Parseval, degree, quartic part, and polar rank. The bounds would survive any L1 up to 14696 at t=992 and 16296 at t=1056.
* Of 38 mutations, every change of the certificate file was rejected, apart from doubling all multipliers and the scale, which is still a valid certificate.

Problems, none of which affects the result.

1. check_top11_gap.py accepts a certificate file missing one of its two entries.
2. The record limits and the values of L1 are typed in the checker and the generator, and nothing in code ties them to the enumeration. A consistent change of code and file passes.
3. A line of the note writes the record row on the level q=1 where q=0 is meant, and the note does not say that the record leaves use only the active transform row.
4. The note still calls top11_rows.md unrefereed.
5. Two asides in the note, an allowance in w and the bounds 800, 832, and 856 derived from it, are not proved. Nothing uses them.
6. Some mutations of the checker's state model go undetected, and one negative control reverses a row that is valid in either sign.
7. The table [top11_table.md](top11_table.md) gave stale column maxima. This is repaired.
8. The stated running time is about 25 s. A rerun took 16.6 s.

*Repairs after the review.* The author repaired points 1 to 6 and 8, without changing the certificates or the generator. The checker asserts the two entries and the bounds 848 and 896. verify_top11_gap.sh now passes the output of the enumeration to the checker, which computes the record limit and the largest L1 for each t from it, using one table of level limits {528 points: 86, 496 points: 82} from fixedrad_end.md, and asserts that they equal the constants of the certificates. The checker asserts the 343 states and pins each new row family to its level on every state, and it counts the Dickson points of every case I tree. The note writes the record row on q=0, says that the record leaves use only the active transform row, calls top11_rows.md confirmed, and marks the asides of point 5 as heuristic and unused. The checker now has 15 negative controls, all rejected, and the four mutations of point 6 are caught. I reran the verification, which passes in 13 seconds and reproduces its transcript, and checked that a file with one entry is rejected.

## The fibres of the cell (4,1)

Theorem 2 of [top11_gap.md](top11_gap.md) certifies w≤844 at t=992 and w≤888 at t=1056 in the cell (4,1), using the fibres along the radical of P+Q, two facts S1 and S2 on eight-bit sections, and an active transform row in the aligned configuration.

**Verdict: confirmed with corrections.** The bounds hold. None of the problems affects them.

* The fibre structure was rederived by hand: q+M is a product of two independent affine forms, V=rad(P+Q) has dimension eight and meets rad P only in zero, P|V is nonsingular, and M=m₈+κ with κ affine and wt m₈=120. The table of κ patterns holds, including the two pairs without a pattern. On 15 random actual instances, all 720 fibre restrictions had quartic part Γ₂(P₈), and all 1080 differences of restrictions had degree at most two.
* S1 is exactly what the support and lift steps of fixedrad_end.md prove, under the same hypotheses. S2 was recomputed by an independent brute force over all 2²⁷ quadratic parts, with other representatives, another Gray order, and another transform. On 136 points the section of weight 10 is the only one of weight at most 20, and the next weight is 24. On 120 points the minimum is 20, reached 126 times.
* The configurations, the alignment, and the value 8640=6·1440 were confirmed, the factor 6 for every sign pattern. An independent exact verifier, written from the note, accepts every certificate, with largest leaves 11847/14 and 24967/28.

Problems.

1. check_top11_gap41.py accepts a certificate file with one of its two entries missing.
2. Of 44 mutants of the checker, 22 still accept the genuine certificate, and 10 of those get past all eight negative controls although each guard matters. The genuine checker rejects every unsound certificate the referee built, so this concerns the strength of the controls. The number of states is not asserted.
3. "Only one configuration has G<40" contradicts the note's own table, which gives G=36 at t=1056 with wt M=544. The fibre rows alone handle that node.
4. The dependencies of Theorem 2 omit the simultaneous normal forms of twisted8.md. In (4,1) the weight floors of the plain leaves depend on them, and the binding leaf at t=1056 uses such floors. The split leaves do not.
5. The side branches are stated loosely: the values are 654.25 and 697.68, two branches sit inside unsplit leaves, and infeasibility at wt(q+M)=768 is certified by Farkas leaves at four of the six nodes.
6. verify_top11_gap41.sh does not compare the checker's first lift line with the enumeration, only h and e.
7. The alignment step should say that a quadratic vanishing on a level of 136 points is 0 or m₈, and "with the same affine correction" should read "up to a constant".

*Improvements found by the referee.* Since the next weight in S2 is 24, the leaf at t=992 with wt M=480 can use G≥44, which gives an exact certificate for w≤840 at t=992. Four further changes probably give w≤884 at t=1056, in floating point only. *Repairs after the review.* The author repaired all seven points without changing the bounds or the certificates. The checker asserts the two entries and their bounds, runs a guard on the cell first, asserts the 343 states, and uses the objective of the level-gap checker for the pointwise check. It has 18 negative controls, all rejected, including ten new ones for the guards the referee found untested, and the referee's 44 code mutants are rejected apart from six that it judged equivalent. The verification passes the enumeration output to the checker, which derives the first lift line and the section facts from it. The note corrects the statement about the configurations, lists the simultaneous normal forms as a dependency of the plain leaves, states the six side branches exactly, and makes the alignment step precise. I reran the verification, which passes in four minutes and reproduces its transcript. The author is now turning the referee's improvement into a revised certificate for the cell (4,1).

## The rigid case I of the cell (5,0)

[top11_rigid.md](top11_rigid.md) replaces the case I trees of the non-record leaves of the level-gap certificate in (5,0), adding rows for a 16-digit word (Lemma 1) and rows that treat the quadratic ζ as a level (Lemma 2). It certifies w≤844 at t=992 and w≤888 at t=1056.

**Verdict: confirmed.** The bounds were recomputed exactly.

* Lemma 1 was read line by line. It needs only P=Q, case I, and e=0, not M=q. On 247 actual functions, among them 151 new ones from a family over GF(32)², each normalized twice, the sums S have coefficients in {0,±1}, the digit formulas hold at every position, and s₁₆ has degree exactly four on all 828 case I sides, with weights between 364 and 960. On all 160 case II sides it has degree six, so the lemma needs case I.
* Lemma 2 was confirmed: the tops of the words were checked on about 26,000 products, and independent code gives the same floors in all 21 classes. The class table and its 19 empty boxes follow from Dickson and Arf alone. The table lies inside the Dickson-only table and differs from it at 12 weight pairs per weight of q, all with i′+j′=5, which an Arf argument on the Q-orthogonal splitting excludes. Only the floors need the simultaneous normal forms, and the referee checked the proof in twisted8.md line by line and found that it does not use the dimension. The 512 forms were regenerated independently and agree.
* An independent verifier, with its own states, rows, floors, class table, and tree semantics, rechecked every reused leaf of top11_gap.json and the coverage, and found the largest leaves 9320/11 and 6241/7. Its row values agree with the checker on 398,909 pairs. The generator reproduces the certificate byte for byte.

Problems, none of which affects the bounds.

1. No negative control pins the minimum over the allowed classes in a ζ-level row. Replacing it by a maximum passes every check.
2. The note states the dependence on the normal forms too broadly. Only the floors need them.
3. One clause of the proof of Lemma 2 is wrong as written for the levels of ζ+q+m, which are unions of cells {q=b, ζ+m=b′} of the same top. The doubling never binds.
4. twisted8.md is written for eight bits and should be cited with the remark that its proof does not use the dimension.
5. Several constants are typed in both the checker and the generator, and the weight gap (0,64) is typed rather than derived.
6. Minor points of the checker: extra keys in a leaf are ignored, two membership tests are always true, and one count is redundant.
7. One sentence of the note about (4,1) would become false if Theorem 3 of top11_gap.md is confirmed.

**Repairs, all made by the author and rechecked by the coordinator.** The certificate top11_rigid.json is unchanged and the generator still writes it byte for byte. A new control raises an X-side floor in a box of 15 classes and is rejected, and replacing the minimum by a maximum now fails that control. The note states the referee's observation as Lemma 3, that the class table and the empty boxes follow from Dickson and Arf, and the checker asserts that the normal-form table equals the Lemma 3 table, 93 weight pairs for each weight of q. Only the floors rest on twisted8.md, which the note now cites with the remark that its proof does not use the dimension. The proof of Lemma 2 covers the levels of ζ+q+m. The generator imports its constants from the checker, and the weight gap is derived as 2^(10−4). Extra keys are rejected at every level. The author also found and fixed a silent failure in its own controls: a control that could not find its target raised an AssertionError, which counted as a rejection. Now such a control stops the script, and each control must fail with its intended message. There are 18 controls. [verify_top11_rigid.sh](verify_top11_rigid.sh) passes in nine seconds and matches its transcript apart from timings.

## A remark on the type at 920 in the joint spectral bounds

In the section "A second projection and the remaining type at 920" of [upper712.md](upper712.md), the text says that at 920 "the nonconstant second difference on V and the lower bound of four on all nonzero contraction ranks still apply". Both statements were proved in the section on 928 under the hypothesis that the double contraction of A along the image V of Ξ is nonzero. The lemma of [top9_even920.md](top9_even920.md), not yet refereed, shows that for rank two this double contraction is always zero. So these statements should not be reused as general facts. The type at 920 is closed by that note in any case, and the subsections of the 928 section that treat a nonzero double contraction at rank two concern a case that cannot occur. They are not wrong. This remark comes from the author of top9_even920.md and has not been checked by a referee.
