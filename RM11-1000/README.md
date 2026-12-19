# The covering radius of RM(1,11) is 1000

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The [three-page proof](radius.pdf) gives the exact radius. Its first page contains the full truth table and a Python check of every affine distance. The next two pages prove the same lower bound by projective line sums. Both arguments are independent of the previous installments and of the search heuristic.

## Verify the result in one command

Download [verify.py](verify.py) and run it with Python 3.10 or later. The file embeds the witness. No packages or other files are required.

~~~sh
python3 verify.py
~~~

The script generates all 4096 affine truth tables, counts differing bits directly and separately calculates the Walsh spectrum. Both witnesses have weight 1032, algebraic degree seven and peak 48. The following counts hold for each.

| Distance to an affine function | Number of affine functions |
|---:|---:|
| 1000 | 1792 |
| 1016 | 256 |
| 1032 | 256 |
| 1048 | 1792 |

The elementary upper bound uses the common Walsh residue after translating a support of odd size by its binary sum. It is given in the paper and in [the direct distance note](distances.md).

## Two inequivalent examples

In each hexadecimal file, read the entire string as an integer. The least significant bit is the value at zero, and bit x from the right is the value at the eleven-bit integer x. The plain bit files give the values in increasing input order, left to right, top to bottom, 64 per line.

| Representative | Hexadecimal | Plain bits | Zero autocorrelations at nonzero shifts |
|:---|:---|:---|---:|
| Paper | [word1000.hex](word1000.hex) | [word1000-bits.txt](word1000-bits.txt) | 696 |
| Second class | [word1000-alt.hex](word1000-alt.hex) | [word1000-alt-bits.txt](word1000-alt-bits.txt) | 738 |

The [thirteen-orbit description](geometry.md) and the [projective grid](plane.md) give two ways to reconstruct the paper's word. Their coordinate pairings differ by exchanging the first two components of the moving normal. The projective calculations, 44-orbit expansion and binary checks agree on every bit.

## Search and further results

The [supplement](supplement.pdf) contains the search and structural proofs. The [search record](search.md) gives the group generators, results for 21 families, and rerun commands. The discovery process sampled 1,260,000,000 proposals including repeats. The subsequent [exhaustive calculation](catalog.md) in the successful group gives exactly 24 optimal words including complements. There are [two extended-affine classes](equivalence.md) represented among them. Each [stabilizer](stabilizer.md) has order 252. Their full orbits together give more than 5.11 × 10⁴⁰ optimal words. The unrestricted classification is open in this work.

Writing P = W/16, a mark has |P| = 1. The paper's word belongs to B1, where every P is odd. It has 256 marks, with minimum 48 on an affine ten-flat. Seven ten-flats attain that minimum. In B2 the even positions of P form an affine eight-flat and K counts all marks.

* Under [simultaneous scalar multiplication on three coordinates over the field of eight elements](sections/pencil/pencil.md), the B1 bound of 48 is sharp and B2 is impossible.
* Without the symmetry, at 36 marks on an all-odd ten-flat, the [odd residue](sections/odd/odd.md) forces full polar rank ten and leaves 533 numerical histograms. The [rank-four case](sections/four/four.md) has at most two exceptional odd sites. The [rank-six case](sections/six/six.md) leaves four possible quadratic weight pairs, with further restrictions for a vanishing pure quartic.
* At the [B2 endpoint K = 63](sections/joint/joint.md), there are 35 possible individual normalized slice histograms before joint tests. The supplement derives restrictions on simultaneous incidences. Neither the general 36-mark case nor K = 63 is resolved here.

The last four structural arguments build on [RM11](https://github.com/FreemanSlaughter/Bent_Func/tree/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11), [RM11-next](https://github.com/FreemanSlaughter/Bent_Func/tree/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next) and [RM11-third](https://github.com/FreemanSlaughter/Bent_Func/tree/d713af1a5fa340a3f176a5c37f8e11a4c71b4656/RM11-third). Those installments describe the earlier state of the search.

## Reproduce the results

From the repository root, enter the **RM11-1000** directory. Run these commands there with Python 3.10 or later, GNU C++ with C++20 support, a POSIX shell and diff.

~~~sh
sha256sum -c SHA256SUMS
sh run.sh > build-log.txt
diff -u checks.txt build-log.txt
~~~

The full run includes the C++ distance checker for both examples, three expansions of the main example, verification of every stored search record’s peak and tie-breaking cost, two exhaustive family calculations, all equivalence and stabilizer tests, and the section checks. It uses the Python standard library. The two stored sets of separating inequalities are checked using integer arithmetic. See [AUDIT.md](AUDIT.md) for the independent checks and optional instructions to regenerate the certificates and replay all 21 search modes.

Run `sh typeset.sh` with XeLaTeX to rebuild the paper and `sh render.sh` with Pandoc and XeLaTeX to rebuild the supplement. The file `SHA256SUMS` lists the distributed files before any rebuild.

These AI-assisted research drafts have not been peer reviewed or formally verified. No priority claim is made.
