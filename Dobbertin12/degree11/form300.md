# Ten-bit quartics of weight 300 with fourth part Γ(Q): status

**Unfinished note.** This file records the state of the classification at weight 300 while the write-up is in progress.

What has been run, with assertions enabled:

* `check_form300.cpp` with `model300.hpp` (135 representatives) completed with exit status 0 in 7.5 minutes. It uses section cutoff 66 and four normal forms of the eight-bit section routine in `sections292.cpp`. It covered 363030 parameter sets by 79 section scans and matched all 3834151 records to the 135 representatives by explicit affine isometries.
* `python3 check_models292.py model300.hpp 300 66` passed. The 135 representatives have pairwise distinct sorted signed transforms. Classes 14 and 18 share the invariant Σ(D⁴+D³)=437895168 and differ in the sorted signed values.

What is not yet recorded here: the proof that every word of weight 300 has a nonsingular eight-flat of weight at most 66, the justification of the fourth normal form, the class table, and the verification commands. Until this note is completed, the list of 135 classes should be treated as a computation without a written proof of completeness, and nothing else should rely on it.
