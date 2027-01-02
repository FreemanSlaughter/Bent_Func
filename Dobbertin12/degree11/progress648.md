# Weight 648 in degree nine and the next weights in degree eleven

> **Historical summary.** The [withdrawal at 656](https://github.com/FreemanSlaughter/Bent_Func/commit/7f44f688f78f659ecab8dc14ff0d67fe5ecb4a84) corrects the original endpoint count. The later [complete proof](finish656.md) covers all 9,269 budget steps of the 728 records and excludes the four classes. Four of those steps, in class t3, first rested on the period routine corrected in the [erratum at 640](high640.md#erratum-january-2027). They are now excluded by [a linear system over F₂](linsys656.md). See the [current guide](../README.md).

[Verification](#verification-and-scope) · [Previous guide](progress640.md)

**Result.** In degree nine the residue weight 648 is impossible, the weight 656 is reduced to four classes with 728 phase records, and the upper end drops from 1016 to 1008. In degree eleven the fixed-radical weights 584 and 592 are excluded for both biases, the weights 580 and 584 with a varying radical are classified, and several of their cases are excluded. The unrestricted question remains open.

A balanced function on twelve bits with nonlinearity at least 2012 would have absolute Walsh peak at most 72. A [construction](../lower_bound.py) attains 2010. All weights below count entries of auxiliary words, as in the [previous guide](progress640.md).

This stage was produced in parallel pieces. The last section says for each piece what has been rerun and what has been read by a second reader. Pieces marked as not yet refereed are drafts in the strict sense.

## Degree nine

Use the [degree-nine reduction](models.md), with T the cubic residue on eleven bits, each level of which meets every affine hyperplane, and m its least hyperplane section weight.

* **Weight 648.** [Every word of degree at most three and weight 648 on eleven bits vanishes on an affine hyperplane](nine648.md). So 648 is impossible. The proof uses the Kasami–Tokura forms below 256, two variance comparisons, and a third cut at section weight 296. No phase enters.
* **Weight 656, m at most 192.** A zero nine-flat exists exactly when m is 128 or 192. There are [three classes with m=128](small656lo.md) and [four with m=192](pencil656lo.md). [All seven fail the phase conditions](medium656lo.md). The [status note](progress656lo.md) lists the files.
* **Weight 656, m at least 224.** There are [exactly five classes](class656hi.md), one with m=256 and four disjoint-triples words t0, t1, t2, t3 with m=224. The [phase calculation](high656hi.md) excludes the class with m=256 and leaves 728 phase records of the four others out of 1,554,296. These [records](high656hi_survivors.txt) are open. A [joint comparison of the eight sections of a cut](joint656hi.md) was applied to them, and an earlier version of this guide reported from it that t0 and t1 are excluded. **That statement is withdrawn.** Its author found that the comparison treated only the last budget step of each run of steps with equal floors, so the earlier steps of each run were not covered. A repair that lists every step is in progress, and no class among the four is excluded until it is finished and checked.
* **Upper end.** A [second-digit refinement of the odd case](nineup.md) gives wt T≤1008 in every case, which removes 1016.

Together with the [earlier exclusions](progress640.md),

    wt T ∈ {656,664,…,1008},

and at 656 only the four disjoint-triples classes with the listed phase records remain.

## Degree eleven

Take the [rank-ten normalization](allranks.md), with t=wt T, w=wt J, and J=B(x)+zL(x) on ten bits x and the radical bit z.

**Fixed radical.** Here L=0 and J descends to a ten-bit quartic of weight w/2.

* There are [26 classes at weight 292](form292.md) and [61 at weight 296](form296.md).
* [Both biases fail at w=584](biased584f.md).
* A [test that is monotone in the weight](fixedrad_uniform.md) shows that the coset of B contains no word of weight at most 296. Hence w=584 and w=592 are impossible for t=992 and t=1056. For t=992 and w≥608 the radical difference of F vanishes as well.

**Varying radical at 580.** There are [exactly two classes](vary580.md), A on the core of weight 232 and B on the core of weight 260, both with rank pair (1,4). Balanced parity fails for [class A](balanced580.md) and for [class B](balanced580b.md). So t=1024 requires w≥584. The biased cases t=992 and t=1056 are open for both classes. Only their [setup](biased580.md) is recorded: both classes belong to the family of the [proof at 572](b572.md), and class B needs a signed template.

**Varying radical at 584.** There are [exactly three classes](vary584v.md): I and II on the 232 core with pol L of rank two and four, and III on the 260 core with rank four. Class I fails at [t=1024](balanced584v.md) and at [both biases](biased584v.md). For classes II and III at t=1024 the balanced note proves that the digit P is one label and H is an odd set of labels inside L=1. A [closing argument](close584v.md) then excludes class II at t=1024 and reduces class III there to one explicit digit word, which is open. The biased cases of classes II and III are open, as the [status table](status584v.md) records.

**A family at t=1024.** [Every orthogonal rank-two model on the 232 core of weight at least 592](family584v.md) fails at t=1024. This is a statement about 212 models, not a classification at those weights.

**Upper bounds.** The [rank-pair linear program](r10lp.md) is rebuilt with a generator and exact certificates. Added rows sharpen 31 entries of the [published table](r10pairs.md). No cell closes, and the column maxima stay at 948, 800, and 984. The fixed-radical interval at t=1056 now ends at 664. The note also shows that the four weight floors used in the program are attained, so they cannot be improved by coding theory alone.

| t | Remaining w in steps of four | Fixed radical only, steps of eight |
|---:|---:|---:|
|992|580–948|600–648|
|1024|584–800|none|
|1056|580–984|600–664|

At w=580 only the two biased cases of classes A and B remain. At w=584 the fixed radical is closed and the varying radical leaves class II for the two biases and class III for every t.

## Degree ten

The [framework for every parity rank and type](../degree10/allranks10.md) gives the digit structure, both Parseval defect identities, the complete Fourier bound for the budget, and cost floors in all seventeen cases. It excludes no case beyond the known hyperbolic rank two, and it shows why: in every case some first digit passes all first-digit tests. The [first results for hyperbolic rank four](../degree10/rank4.md) exclude T₀=0 and every first digit of degree at most two on the radical cosets with at most two polar forms.

## Work in progress

The files of two pieces are ahead of the verified statements above. They are recorded as partial results. Their status is stated item by item.

* **Fixed radical at 600 and 608.** A [classification at ten-bit weight 300](form300.md) lists 135 classes and one at [weight 304](form304.md) lists 335, and the [uniform test](fixedrad_uniform.md) is extended to both. If these hold, w=600 and w=608 are impossible for both biases and the fixed-radical intervals become 616–648 for t=992 and 616–664 for t=1056. The [script at 300](verify_600f.sh) passed once on a clean run, including its regression at 296 and its negative control, and the [script at 304](verify_608f.sh) took twenty minutes on a rerun and reproduces its [transcript](fixed608f_checks.txt) exactly. The fixed-radical referee's independent closure search found exactly 135 words at weight 300, matching the list one to one, and 335 at weight 304 by sampling. The classification proofs at 300 and 304 have not been read by a second person, and the files at 304 are still changing.
* **A bug in the period test at 640 and 656.** The routine that translates along a radical code in [the pair checker at 640](check_high640.py) adds the direction vectors as integers where a binary sum is needed. The vectors overlap in some cuts, so a few translations are wrong. The period test of [the pair comparison at 640](high640.md) and of the joint comparison at 656 uses this routine. With the binary sum every affected record at 640 still has periods whose derivative of R has degree at least four, so the exclusion at 640 stands, but the period 2 stated in that note was wrong. The note now carries an [erratum](high640.md#erratum-january-2027), and the checker forms binary sums, asserts that each translation is a direction of its cut, and runs a known-answer test that the integer sum fails. The corrected [script](verify_high640.sh) took four minutes on a rerun and reproduces the new transcript exactly. At 656 the same routine decided four budget steps of the disjoint-triples class t3, and with the binary sum the period test does not refute them. They are now excluded by [a linear system over F₂](linsys656.md).
* **Weight 656 in degree nine.** The [joint comparison](joint656hi.md) is being repaired after the gap described above, and extended to cuts of cost up to 611 with a further test. Its note carries a status paragraph that says which statements are not established. The programs, lists, and transcript for it in this directory are intermediate.

## Verification and scope

Run from this directory with GNU C++17, Python 3.10 or later, and NumPy 2 or later. Leave assertions enabled. The command `bash verify_progress648.sh` runs every row of the table in turn, in about half an hour on one core.

| Piece | Command | Seconds | Rerun | Second reader |
|---|---|---:|---|---|
|648|bash verify_nine648.sh|2|identical to [transcript](nine648_checks.txt)|proof checked by hand|
|656, m≤192|bash verify_656lo.sh|693|identical to [transcript](656lo_checks.txt)|confirmed, see below|
|656, m≥224|bash verify_656hi.sh|337|identical to [transcript](656hi_checks.txt) for the classification and the phase calculation. The joint stage is under repair|not yet|
|Upper end in degree nine|bash nineup_verify.sh|2|identical to [transcript](nineup_checks.txt)|the two new rows and the checker read by hand|
|Fixed radical 292, 584|bash verify_584f.sh|110|identical to [transcript](fixed584f_checks.txt)|confirmed, see below|
|Fixed radical 296, uniform test|bash verify_fixedrad.sh|185|identical to [transcript](fixedrad_checks.txt) up to one reworded label|confirmed, see below|
|Varying radical 580|bash verify_580.sh|213|identical to [transcript](quartic580_checks.txt) up to blank lines|confirmed, see below|
|Varying radical 584|bash verify_584v.sh|390|identical to [transcript](quartic584v_checks.txt) up to the headers of its appended sections|classification, class I at t=1024, and class II at t=1024 confirmed, see below. Biases of class I not yet|
|Rank-pair program|bash verify_r10lp.sh|2|agrees with [transcript](r10lp_checks.txt)|not yet|
|Degree ten|bash ../degree10/verify_ranks10.sh|6|identical to [transcript](../degree10/ranks10_checks.txt)|not yet|

The column Rerun records a second run of each script on a fresh machine after the notes were written. All ten scripts were also run from a clean export of the commit that first recorded them, with no other files present, and each exits cleanly with the recorded output.

**Second reader at 584 with varying radical.** An independent referee recomputed the three notes with separate code. The scan of all 53,743,987 four- and six-dimensional spaces and of all 697,004 flats on the seventeen cores was repeated with a different basis convention and agrees with every table entry. All 23,364 pairs of core and L of weight 584 fall into the three classes, and the same scanner reproduces the archive lists at 544 through 576. The count tables, triples, and closing cases of the balanced comparison were recomputed, and the certificate checkers reject every mutated certificate that was tried. The referee took the ten-bit classification through weight 284 and the cited proofs at 560 and 576 from the archive without refereeing them again. One paragraph of the [balanced note](balanced584v.md) stated a deduction before its justification and has been reordered. The generators of the two linear programs need SciPy and HiGHS. Their verifiers do not.

**Second reader at 580.** A second referee recomputed the classification and both balanced exclusions with separate code. A primal scan of all 697,004 flats, an independent scan at rank eight checked against an unpruned enumeration on sample spaces, and direct exclusions that avoid the product floors reproduce every table of the [classification](vary580.md). Rank ten of L is excluded only by the product floor. All 431 certificates of the two balanced notes pass an independent exact evaluation, including the three narrow margins of class B, which are 11.88197 against 12, 21.9051676 against 22, and 89.677442 against 90. The section enumeration of class B was recomputed in full with no shared routines, and the checkers reject every mutation that was tried. The referee took the ten-bit cores at weights 232 through 276 and the certificates of the cited four-section reduction from the archive. One identity in the [class A note](balanced580.md) was misstated, ρ+ρ′=Q in place of ρ+ρ′=Q+λ, and is corrected. The proof used only the correct form. Two bounds quoted in passing there and in the [class B note](balanced580b.md) are valid but not sharp.

**Second reader for the fixed radical.** A third referee checked the classifications at 292 and 296, the exclusion at 584, and the uniform test. The 120 representatives of weight at most 296 were validated on their truth tables and are pairwise inequivalent by a plain affine invariant. The proofs of the two classifications were re-derived line by line and the enumeration programs read in full, with no missing case found. The referee did not write a second exhaustive enumeration. Instead three searches that do not use the reduction were run: the closure of the listed words under adding indicators of affine seven-flats, which from the minimum word alone reaches exactly the 120 classes within weight 296, the same closure through 300, 304, and 308, and annealing from random starts. None found a word outside the lists. All 240 rows of the table of the [uniform test](fixedrad_uniform.md) and every constant of its second part were recomputed with independent code and agree. The lists at weights 232 through 288 were validated as words but their proofs were not read again. Two points from the report are recorded here. The controls inside the scripts show that each list equals what the enumeration reaches, so they cannot detect a class that the reduction fails to reach, and the closure search is the only independent evidence on that point. And the [eight-bit note](quartic8.md) contained the wrong step that the [classification at 292](form292.md) repairs, so it now carries an erratum.

The referee's closure search also produced exactly 135 words at weight 300, which match the 135 classes of the [list in progress](form300.md) one to one, and its coset scan agrees with all rows for those classes. The proof of that classification has not been read by a second person.

**Second reader at 656 with a light section, in progress.** A referee recomputed the seven representatives on their truth tables, with no constant affine hyperplane among all 4094, the stated least sections and zero nine-flats, and pairwise inequivalence by an affine invariant of the pencils of nine-flats. It read both classifications line by line and recomputed them by independent exhaustive orbit counts, one class at m=128 with t=2 and two with t=3, and the four classes at m=192. No gap was found. Both classification proofs use only that some hyperplane section has weight 128 or 192, not that it is the least. A second referee then read the exclusions of S1 to S3 and V1 to V4 line by line, recomputed the costs of every record of the S1 cover and the survivor properties of V1 to V4 with independent code, and tested about 118,000 phases outside the covers end to end, with none surviving. Mutation tests show that each load-bearing rule is needed and that the checkers' assertions are reached. It found no gap. Its one substantive remark is that the completeness control inside the scripts is coarse: generator mutants that drop up to half of some covers still pass it, while a finer invariant, which finds no miss on the seven real covers, catches them. So completeness of the covers rests on the generator, which the referee read, and on that sampling. The period-test routine of 640 is not used at 656 with a light section.

**Second reader for class II at 584.** A referee recomputed the 2048 scenarios, the symmetry groups of orders 1728 and 960 with their 80 and 144 orbits, every row of ten models, all 253 stored certificates, the character k₁ by a different criterion, and the closure of the certified pairs, with no error found. It checked the rows against 120 actual Walsh spectra of twelve-bit functions and ran 45 mutation tests, of which the checker rejects 42. The three that pass remove rows or certificates the proof does not need. An independent linear program confirms that class II is infeasible for every choice of k₁ and that class III is feasible for the surviving word. Its corrections are in the note: the normalization uses a signed character common to both halves, two controls were described more strongly than they are, and the checker now refuses to run with assertions disabled.

The ranges above are necessary conditions. They do not assert existence at any endpoint. The classifications concern the auxiliary words only, and the exclusions are computer-assisted case analyses whose finite checks are the listed programs.
