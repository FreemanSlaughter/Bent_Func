# RM(1,11) and the 36-point bound

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Read [the research draft](third.pdf) or start with [the reduction](bound.md) and [the consequences](implications.md). This is an AI-assisted, unreviewed computer-assisted proof. It does not settle whether the covering radius is 996, 997, 998, 999 or 1000.

## Main result and scope

At peak 48, a ten-dimensional frequency flat on which the Walsh spectrum has only magnitudes 16 and 48 must have at least 36 entries of magnitude 16. The argument uses the earlier [RM11](https://github.com/FreemanSlaughter/Bent_Func/tree/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11) and [RM11-next](https://github.com/FreemanSlaughter/Bent_Func/tree/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next) reductions. The checks here concern this installment.

* [Fourteen points](fourteen/fibers.md) uses a projection onto the even subsets of a five-set.
* [Fifteen sixteen-point cases](config/cut.md) use Gram matrices on affine cuts, followed by a short separate argument at model 5. The remaining four use projections in [6](config/six.md), [7](config/seven.md), [9](config/model9.md) and [11](config/eleven.md), with [mixed moments](config/mixed.md) finishing model 11.
* [Models](config/models.txt) lists the 19 indices, their label strings and all points. [Additional quartic tests](config/algebra.md) check a subset of six by another method. The cubic-moment proof works without this extra test.
* [Rank-six bounds](allodd/pencil.md), [local certificates](local/local25.md) and [symmetry restrictions](orbits/subgroups.md) are separate results.

## Reproduction

Use Python 3.10 or later with NumPy, GNU C++ with C++20 support, and a POSIX shell. Run from this directory.

~~~sh
sh run.sh > reproduced.txt
diff -u checks.txt reproduced.txt
~~~

The script compiles two checkers into `build/`, keeps assertions enabled and compares each result with its reference. The fifteen cut models run in up to four processes. For a serial alternative run `python3 cut_models.py | ../build/cut_check` inside `config/` after compilation. The other checks use one process at a time. The PDF can be rebuilt with Pandoc and XeLaTeX by running `sh render.sh`.

The script checks stored results separately from heuristic sampling. See [mixed starts](search/mixed.md) and [orbit searches](orbits/README.md) for commands to rerun those searches. The proposal total includes rejected moves and repeated visits.

## A word at 996

The [hexadecimal truth table](search/word996.hex) has 512 digits. Interpret it as one integer with bit zero at the right. The bit at index x is the function value at the binary vector x. The [direct checker](search/direct.py) reads only that file, verifies the full Walsh distribution without a fast transform, and tests every nonzero direction for an affine derivative.

~~~sh
python3 search/direct.py
~~~
