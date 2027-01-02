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

## A remark on the type at 920 in the joint spectral bounds

In the section "A second projection and the remaining type at 920" of [upper712.md](upper712.md), the text says that at 920 "the nonconstant second difference on V and the lower bound of four on all nonzero contraction ranks still apply". Both statements were proved in the section on 928 under the hypothesis that the double contraction of A along the image V of Ξ is nonzero. The lemma of [top9_even920.md](top9_even920.md), not yet refereed, shows that for rank two this double contraction is always zero. So these statements should not be reused as general facts. The type at 920 is closed by that note in any case, and the subsections of the 928 section that treat a nonzero double contraction at rank two concern a case that cannot occur. They are not wrong. This remark comes from the author of top9_even920.md and has not been checked by a referee.
