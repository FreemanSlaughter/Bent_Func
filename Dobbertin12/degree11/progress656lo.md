# Degree nine at weight 656 with a light hyperplane section

This note records the status of the degree-nine reduction at wt T=656 when the least hyperplane section weight m of T is 128 or 192. It continues [the weight-640 guide](progress640.md). **Every such T is excluded.** The cases m≥224 at 656 are not treated here.

## Statement

Let T be the eleven-bit cubic residue word of the degree-nine reduction, of weight 656. It is nonconstant on every affine hyperplane. Then:

1. T vanishes on a nine-flat exactly when m is 128 or 192. On the three other translates the weights are (128,240,288), (128,256,272), (192,192,272), or (192,224,240). This is proved in [the classification](pencil656lo.md).
2. For m=128 there are exactly three affine classes S1, S2, S3. The proof is a normal-form argument in [the minimum-128 note](small656lo.md), with the representatives checked by computer.
3. For m=192 there are exactly four affine classes V1, V2, V3, V4. The proof is in [the classification](pencil656lo.md), with the representatives checked by computer.
4. No odd phase q satisfies the defect and section conditions for any of the seven classes. For S1, S2, S3 the seven joint section comparisons suffice. For V1, V3, V4 the section comparison on the zero nine-flat leaves only phases with a coupled free direction, which fail the derivative comparisons. For V2 six phases remain and fail a comparison of the volume K with three polar images. See [the minimum-128 note](small656lo.md) and [the minimum-192 exclusion](medium656lo.md).

Items 1–3 are proved in the notes. Item 4 is a computer-assisted case analysis. Its finite checks are the phase covers and the per-record tests of the two checkers.

## What the computation relies on

* The structural facts of the reduction used at earlier weights: the [defect formulas](../spectral/cubic.md), the bound [c≥48](../spectral/minimum.md), the [four-section comparison](planes448.md) and its rank-eight rules, the [joint section costs](phase576.md), [rigidity](last448.md), the [invariance test](class0.md), the [coupled-direction identities](nine544five.md), the [projection bound](nine544mixed.md), and the [common cubic calculation](nine608fg.md). Each is cited where it is used, with the constants recomputed for 656.
* The [phase cover generator](phase656lo_gen.cpp), a copy of the [640 generator](nine640high_gen.cpp) in which the preliminary defect, the first projection, and the number of stabilizer products are inputs. It reproduces all thirteen recorded rows of [the minimum-128 table at 640](small640.md) and two recorded rows of [the 640 table for T=zP+uQ](nine640high.md).
* The [cost library](phase576bounds.cpp) of the 576 computation, unchanged.

## Files

| File | Content |
|:---|:---|
|[small656lo.md](small656lo.md)|Classification and exclusion for m=128|
|[pencil656lo.md](pencil656lo.md)|Weight triples and classification for m=192|
|[medium656lo.md](medium656lo.md)|Exclusion for m=192|
|[phase656lo_gen.cpp](phase656lo_gen.cpp)|Phase cover generator|
|[check_small656lo.py](check_small656lo.py)|Checks for m=128|
|[check_pencil656lo.py](check_pencil656lo.py)|Checks of the classification for m=192|
|[check_medium656lo.py](check_medium656lo.py)|Checks of the exclusion for m=192|
|[verify_656lo.sh](verify_656lo.sh)|Runs everything|
|[656lo_checks.txt](656lo_checks.txt)|Recorded output of the script|

## Reproduction

Run with GNU C++17, Python 3.10 or later, NumPy 2 and assertions enabled.

    bash verify_656lo.sh

The script compiles the generator and the cost library into a temporary folder and runs the three checkers on one core. Every check is an assertion, so a completed run with the final line of the recorded output means all checks passed.
