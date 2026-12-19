# RM(1,11) revisited

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Read the paper](next.pdf) · [Summary](overview.md) · [Verification transcript](checks.txt) · [Previous paper and dependencies](https://github.com/FreemanSlaughter/Bent_Func/tree/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11)

The covering radius remains between **996 and 1000** in this work. No function above 996 was found. The proofs are AI-assisted research drafts and have not been peer reviewed or formally verified. No priority claim is made.

## Upper bound

The [starting reductions](map.md) specify the two spectral cases at 1000. The [rank-four exclusion](rankfour/rank4.md) raises the bound to 36 small coefficients on a ten-flat in the even residue class. In the other residue class the [exceptional-set tests](oddsets/thirteen.md) leave one fourteen-point type and nineteen sixteen-point types. The [projection inequality](branches/project.md) treats rank two beyond 32. In the [eight-flat case](branches/rows.md) there are at most 74 zeros. The [cubic-phase result](allodd/cubic.md) applies to a subcase of the all-odd branch.

## Constructions and searches

- [Switched example and orbit searches](search/search.md). The [truth table](search/switched-996.txt) contains exactly 2048 bits on one line. Its first character gives the Boolean value at index zero. The index is x + 512y₁ + 1024y₂ with x on nine bits.
- [Counting inequivalent classes at 996](family/family.md). The three original nine-bit seeds are encoded in [family.py](family/family.py) with index zero in the least significant bit.
- [Local bounds](layers/layers.md). The signed integer vectors in this directory suffice to check all certificates.
- [Symmetry restrictions and additional searches](symmetry/symmetry.md). The exact subgroup exclusions and the heuristic searches have separate verifiers.

## Reproduction

Use Python 3.10 or later, a POSIX shell and a C++20 compiler. The Python programs use only the standard library. By default the scripts use g++. Set CXX to choose another compiler. Run from the extracted folder.

~~~sh
sh run.sh > reproduced.txt
diff -u checks.txt reproduced.txt
~~~

The verifier regenerates the finite models, checks the integer inequalities, compiles the exact subgroup tests, audits stored records and verifies the switched table against all 4096 affine words. It writes temporary files under build directories. It does not repeat all heuristic trajectories. To repeat those, use the instructions in [search/search.md](search/search.md) and [symmetry/README.md](symmetry/README.md). Floating-point decisions can vary by platform.

With Pandoc, XeLaTeX and the packages listed in meta.yaml, use the following command to rebuild the draft.

~~~sh
sh render.sh
~~~
