# The covering radius of RM(1,11)

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Research draft](rm11.pdf) · [Overview](overview.md) · [Verification transcript](checks.txt)

The exact radius remains unresolved in this work. The bounds are **996 through 1000**. The PDF collects the proofs, necessary conditions and finite computations, with references to external results. Symbols used for auxiliary objects are local to each argument. The draft has not been peer reviewed or formally verified. Priority has not been established.

## Guide to the results

- The [divisibility reduction](base/reduction.md) and [preliminary hyperplane bound](base/threshold.md) recall earlier work. The [degree-eight indicator](hyperplane/odd.md) raises the hyperplane minimum from 28 to 32. The independent [nine-flat bound](hyperplane/nine.md) gives a minimum of eight.
- At equality, [cubic moments](b1codes/moments.md) exclude the twelve-point exceptional set for the odd residue. The [fourteen-point case](b1codes/fourteen.md) has extra constraints. For [sixteen exceptional points](b1codes/sixteen.md), the integer certificates exclude 88 of 247 possibilities. The [rank-two](hyperplane/even.md) and [rank-six](b2joint/rank6.md) exclusions leave rank four for the even residue. The [two spectral branches](base/branches.md) show how these results restrict nonlinearity 1000.
- The [lower witness, symmetries and derivatives](witness/bounds.md) and [order-five restriction](witness/p5.md) apply to the search above 996. The [odd candidates](odd_peak/odd.md) lead to [distance certificates](odd_peak/distance.md) for changes to the Kavut–Yücel example.
- Further arguments cover [cosets](b1quartic/cosets.md), [two-dimensional restrictions](b1quartic/two.md), [the 136-point example](b1quartic/complement.md), [cubic phases](b1codes/affine.md), [nine-bit signs with zeros](b1codes/holes.md) and [a second transform](b1codes/residue.md).

## Reproduction

Use a POSIX shell, Python 3.10 or later, and a C++20 compiler. Python uses the standard library. The default compiler is g++. Set CXX to select another compiler. From this directory run

~~~sh
sh run.sh > reproduced.txt
diff -u checks.txt reproduced.txt
~~~

The checks use integer arithmetic with assertions enabled. The local-distance proof requires the two supplied integer vectors in the odd_peak directory. Reproducing the bound does not require a linear programming solver. The nine-flat script independently enumerates normalized signed supports and tests the necessary moment identity. The small C++ program exhausts the three block sizes in the second-transform argument. The checks do not enumerate all eleven-variable functions.

The optional search that found the sixteen-point certificates requires NumPy. The supplied vectors verify without NumPy. To reproduce the search separately, run

~~~sh
python3 -B b1codes/search16.py > search-output.txt
diff -u b1codes/sixteen.txt search-output.txt
~~~

To rebuild the PDF, install Pandoc, XeLaTeX and the LaTeX packages in meta.yaml, then run

~~~sh
sh render.sh
~~~

Both scripts write temporary files under build/. The order of the notes is specified in assemble.py.
