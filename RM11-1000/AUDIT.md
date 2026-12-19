# Verification and reproducibility

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The proof of the exact covering radius is self-contained on the first page of [radius.pdf](radius.pdf). The search, classification within the chosen group and section restrictions are independent of that proof.

## Checking the mathematical claim

For the lower bound, run `python3 verify.py`. This generates the affine code from its twelve basis functions and counts bit differences. The [C++ verifier](distances.cpp) instead loops over input bits for each slope and constant. It can check either hexadecimal file.

For an independent check of the paper, run `python3 -B audit_paper.py`. It needs only Python 3.10 or newer and the distributed data. It reads the hex strings and the 13 rows directly from [radius.tex](radius.tex) as data. It validates all 73 lines, reconstructs the label of every point and tests every signed coefficient using the trace pairing to convert the field labels to binary slopes. It compares both plain-bit files to their hexadecimal versions, evaluates both functions against every affine word and counts their zero autocorrelations. The [expected output](paper-audit.txt) records the results.

For the upper bound, translation by the binary sum of an odd support makes that sum zero. For every slope the intersection count in the last term of the Walsh formula is then even. This yields one residue modulo eight for the full spectrum. Even support yields residue zero modulo four. The following are all three possibilities under a hypothetical peak at most 46.

| Residue | Smallest permitted value | Largest permitted value | Upper bound on the mean square |
|---|---:|---:|---:|
| 0 modulo 4 | −44 | 44 | 1936 |
| 2 modulo 8 | −46 | 42 | 1936 |
| 6 modulo 8 | −42 | 46 | 1936 |

For each interval $[L,U]$ the inequality $W^2\le (L+U)W-LU$ bounds the mean square by $|L+U|-LU$ because the mean of the Walsh coefficients is the sign at zero. This contradicts the required mean square 2048. The script checks the endpoint arithmetic. The argument establishing these residues and the moment identities is in the paper.

## Two independent enumerations in the selected symmetry group

Both are included in `sh run.sh`. Normalizing the bit at zero to zero removes complementation. The [projective enumeration](catalog.md) uses incidence matrices. The second enumeration uses only the three binary generators from [search.md](search.md).

1. [binary_matrix.py](binary_matrix.py) constructs the 44 orbits in increasing order of least element. It computes the character sum on each orbit for all 2048 binary slopes, then discards duplicate rows, leaving 44 rows.
2. The first 14 orbits partition the slice with last two input bits zero. Its transform equals the average over the four last-frequency choices. Its peak must be at most 48. [binary_catalog.cpp](binary_catalog.cpp) tests the 8192 assignments of the 13 free signs on this slice. Exactly 387 pass this necessary test.
3. Split the remaining 30 orbits into halves of 15 and compute their signed row sums for every assignment. Scan all $2^{30}$ pairs of half-assignments. A combined contribution of magnitude above 96 cannot be offset by the first slice. For each row and remaining contribution between −96 and 96, a bit set lists the initial assignments yielding magnitude at most 48. Intersect all 44 constraints.
4. The resulting [twelve masks](masks.txt) use the same left-to-right order as the search. Expanding the masks gives exactly the same set of 2048-bit words as the projective enumeration. Restoring complements gives 24 invariant optimal functions. The count concerns this group alone.

## Optional regeneration

The reference environment used x86-64 Linux, GCC 14.2.0 and Python 3.12.14. The main checks use the standard library, GNU C++20, a POSIX shell and diff. Run commands in this directory. The GNU Coreutils checksum command in the README can be replaced by `shasum -a 256 -c SHA256SUMS` on systems that supply it.

* `sh replay.sh` recompiles the heuristic search, reruns all 21 modes, recalculates the scores and compares the output with [search.txt](search.txt) and [first-hits.txt](first-hits.txt). Floating-point variation can change a trajectory. The fixed integer witnesses can always be verified separately.
* `sh regenerate.sh` regenerates the rank-four and odd-residue separators in a fresh directory under `build/`, checks them, then compares them with the stored files. The reference run used NumPy 2.3.5 and SciPy 1.17.0. Different solver versions may return different valid certificates. The ordinary checks use the stored files and require neither library.
* `sh typeset.sh` and `sh render.sh` rebuild the PDFs. PDF metadata and typesetting may vary. Check the distributed checksums before rebuilding.

The additional restrictions for general optimal functions in Sections 6–9 of the supplement depend on the earlier drafts linked in the [README](README.md). They leave the general 36-mark case and the 63-mark endpoint of B2 open. This audit is computational and mathematical review within the research process. Independent peer review is welcome.
