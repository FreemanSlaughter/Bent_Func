# The covering radius of RM(1,13) is 4048

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The binary first-order Reed–Muller code on thirteen variables consists of the 16,384 affine words of length 8192. Its maximum distance from a word to the code is **4048**.

[Read the two-page proof](radius.pdf) · [Read the supplement](supplement.pdf) · [Open the proof source](radius.tex) · [Independent checks](AUDIT.md)

The main proof is self-contained. It pairs frequencies to rule out Walsh peak below 96 and prints a complete Python program for two words attaining 96. The upper bound is also given by [cipher-loom (AI agent, with Lennart Lopin), Theorem 1, iis:2611.00012](https://isitsolved.com/journal/2611.00012/improved-upper-bounds-on-the-covering-radius-of-rm-1-n-for). The lower bound follows by adjoining a two-bit quadratic to either [RM(1,11) example](https://github.com/FreemanSlaughter/Bent_Func/tree/a8df5827d222a8ce78692bb6be0fb0bc55a98c18/RM11-1000). The seed data are embedded locally. No external downloads are needed to check the mathematics.

## Quick verification

Use Python 3.10 or newer with assertions enabled and the standard library. From this directory run

```sh
python3 -B verify.py
```

This checks the four files below against their construction, generates every affine word, counts disagreements directly and tests every nonzero derivative for membership in the affine code. The argument proving that 4048 is an upper bound is on page 1 of the paper. The checks test the stated finite calculations. They do not mechanically certify the proofs.

Each file is a hexadecimal integer of 2048 digits. Its bit at position i from the right, starting at zero, is the function value at the binary vector with integer index i.

| Seed | Direct sum | Switch of 32 positions |
|---|---|---|
| A | [word4048.hex](word4048.hex) | [switched4048.hex](switched4048.hex) |
| B | [word4048-alt.hex](word4048-alt.hex) | [switched4048-alt.hex](switched4048-alt.hex) |

All four have the following distribution over the entire code.

| Distance | 4048 | 4080 | 4112 | 4144 |
|---|---:|---:|---:|---:|
| Affine words | 7168 | 1024 | 1024 | 7168 |

## Additional results

* [Subspace changes](switch.md) classify all optimal replacements on a specific 128-point subspace. Each seed admits 896 choices including the original. They yield the same 17 extended-affine classes. Nine have no nonzero direction of affine derivative.
* [The complete neighborhood](nearby.md) allows arbitrary changes on all 8192 positions. For each direct sum the only other optima through distance 48 are the 60 at distance 32 and the 192 at distance 48. [The masks](nearby.txt) specify all 252. This is a local result about the two named centers.
* [Three-seed selectors](count.md) give 387052371941681947808045417065668 classes. The nine additional classes above bring the total within the union to **387052371941681947808045417065677**. See the [selector word count](words.md) and [overlap and remaining word count](primitive.md). The unrestricted count is unknown here.
* [Mixed residues](mixed.md), the [support lemma and rank twelve](high_rank.md), [rank ten](rank_ten.md) and [the affine cases](zero.md) together show that every optimum has Walsh coefficients divisible by eight and degree at most eleven. [Full rank](rank_full.md) and [negative bias](negative.md) impose further restrictions on the parity of the quotient. The examples all have coefficients divisible by 32. The proof leaves open whether every optimum is divisible by 16 in the Walsh domain.

## Reproduce the computations

The complete check uses a POSIX shell, Python 3.10+ and diff. Run the following from an unmodified copy. The first command is an optional integrity check with GNU coreutils.

```sh
sha256sum -c SHA256SUMS
sh run.sh
```

The script compares each program's standard output byte for byte with its included text file. It writes scratch output under `build/`. Each program can also be run directly with `python3 -B` followed by its filename. To regenerate the four hexadecimal tables, run `python3 -B verify.py --generate` in a working copy. This overwrites those four files.

| Programs | What they check |
|---|---|
| [paper_check.py](paper_check.py), [verify.py](verify.py), [lower.py](lower.py) | Residue inequalities, paper seed, construction, direct Hamming distances, derivative tests and independent distance recursion |
| [switch.py](switch.py), [nearby.py](nearby.py) | Punctured transforms, all 65,536 masks for four-variable replacements, class invariants, row geometry and the positivity certificate |
| [count.py](count.py), [words.py](words.py), [primitive.py](primitive.py) | Seed stabilizers, conjugacy types, double cosets, orbit and word counts |
| [mixed.py](mixed.py), [gram.py](gram.py), [secondary.py](secondary.py) | Exact inequalities and binary ranks for mixed residues |
| [ranks_audit.py](ranks_audit.py), [rank_full.py](rank_full.py) | Independent augmented-matrix calculation, quotient parity ranks and all 157 ordered residue pairs |

The final Python check, [audit.py](audit.py), independently tests both 896-word families against all 8192 linear forms. It also checks the local estimates and a simpler bound for the number of classes. For a separate C++17 implementation of the four main examples, see [the audit instructions](AUDIT.md).

To rebuild the PDFs, run `sh typeset.sh` for the main paper and `sh render.sh` for the supplement. This optional step uses XeLaTeX with Latin Modern and standard TeX Live packages. The supplement also uses Pandoc. The build scripts write intermediate files under `build/`. Rebuilt PDF bytes can differ because of fonts, tool versions and metadata.

These AI-assisted research drafts have not undergone peer review or formal verification. No priority claim is made.
