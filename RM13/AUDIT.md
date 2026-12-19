# Verification of the RM(1,13) results

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The covering radius conclusion uses only the two-page [proof](radius.pdf). It does not require the classifications, counts or divisibility theorem in the supplement. The checks below reproduced the claims on a clean copy. They are computational cross-checks of an AI-assisted research draft. Formal verification and external peer review remain outstanding.

## The radius

The mean square of the Walsh transform is 8192. Assuming peak below 96 gives upper bounds of 8104 and 8096 in the even-weight cases and 8120 in the odd-weight case. [The arithmetic check](paper_check.py) tests the endpoint inequalities over every permissible residue and compares the printed seed in the TeX source with both Python seed lists. It relies on the pairing and polynomial degree arguments on page 1.

The two seeds match the [eleven-variable construction](https://github.com/FreemanSlaughter/Bent_Func/tree/a8df5827d222a8ce78692bb6be0fb0bc55a98c18/RM11-1000) byte for byte as hexadecimal digits. Running the code printed on page 2 gives two copies of the following line.

```
[(4048, 7168), (4080, 1024), (4112, 1024), (4144, 7168)]
```

The Python checker [verify.py](verify.py) checks four complete examples with bit operations. The separate [C++17 checker](direct.cpp) decodes both seeds and the four files, compares every input bit to each affine function, and tests every nonzero derivative by determining its unique possible affine interpolant on zero and the basis vectors. To rerun the optional C++ check from this directory use

```sh
mkdir -p build
c++ -O2 -std=c++17 direct.cpp -o build/direct
build/direct > build/direct.actual
diff -u direct.txt build/direct.actual
```

| Word | Balanced directions | Nonzero directions of affine derivative |
|---|---:|---|
| A, direct sum | 6840 | 2048, 4096, 6144 |
| A, 32 changes | 5874 | None |
| B, direct sum | 6882 | 2048, 4096, 6144 |
| B, 32 changes | 5790 | None |

## The two neighborhoods

[The independent Python audit](audit.py) starts from the direct-sum files. It uses dot products with binary linear functions in place of the recursive transform used by [nearby.py](nearby.py). It recomputes the row and flat data, the five numerical bounds below and the extrema of the transforms after removing the common 128-point subspace. The notation follows [the local proof](nearby.md).

| Quantity | A | B |
|---|---:|---:|
| Maximum signed transform of the large coefficients | 2496 | 2688 |
| Peak for the signs on a single nonzero row, maximized over rows | 34 | 34 |
| Peak for the signs over all nonzero rows | 54 | 54 |
| Maximum signed transform with row weights 3 and 1 | 152 | 156 |
| Minimum signed transform of the final test vector outside the subspace | 1568 | 1568 |

The audit tests all 65,536 four-variable masks for bentness by Hamming distances. For each seed it builds every one of the 896 resulting 8192-bit words and checks the absolute Walsh magnitudes against all 8192 slopes. It recovers the same 17 signatures and their multiplicities as [the orbit computation](switch.txt). The slice with both new bits set has complemented background, so its replacement digit is complemented before using the balance table. The complete list of masks at positive distance at most 48 agrees with [nearby.txt](nearby.txt).

The proof that no other changes within distance 48 are possible uses the row argument and positive test vector. The calculation alone classifies changes on the specified subspace.

## Class counts and spectral restrictions

The exact count in [count.md](count.md) applies to selectors from the three seeds. The simpler lower bound from the maximum size of a double coset already exceeds 3.87 × 10³², using the stabilizer orders 252, 252 and 42. It avoids the centralizer and square-root calculations. The [nine disjoint classes](primitive.md) raise the count for the union to 387052371941681947808045417065677. The full population of optimal words has not been classified.

For the proof of divisibility by eight, [secondary.py](secondary.py) computes ranks using kernels and pairings. [ranks_audit.py](ranks_audit.py) checks them by augmented matrices. Both give the correction ranks 116, 68 and 164 for the first indicator and 74 and 40 for the second. [rank_full.py](rank_full.py) checks the further rank-twelve obstruction for the parity after division by eight, including the inequalities for all 157 ordered pairs. The remaining cases for divisibility by sixteen are outside the result.

Run `sh run.sh` for all Python checks. The [reproduction guide](README.md) describes each calculation and the PDF builds.
