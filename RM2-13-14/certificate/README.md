# Exact distance certificate

The derivation is in the research note in `../note`. The calculation requires an ordinary C++17 compiler with GNU-compatible builtins, Python 3.10+, Bash, sha256sum and about 33 MB of free space. The main verification code has no AVX-512 requirement. Leave assertions enabled. Run from this directory with

    bash run.sh

The host used for the search took about one minute. No external data is downloaded. The stored logs can be regenerated. The large peak file is regenerated locally, with its hash in SHA256SUMS.

* `witness.py` regenerates the two truth tables and checks degree and distance to explicit approximating quadratics. `check.py` verifies the 66-dimensional polar basis and gives the 12-variable control.
* `classify.cpp` generates the orbit representatives from scratch. `audit.cpp` checks disjointness and stabilizers using independent interpolation and field arithmetic. For the zero-free representative both use the norm factorization in the note. The six integers per row in reps.txt are coefficient code, number of projective zeros, stabilizer order, orbit size, cumulative size and index. Coefficient nibble j has row j modulo 3 and column (j+1+floor(j/3)) modulo 3. All nibble and bit positions start at zero.
* `spectra.cpp` writes the 122 by 262144 peak array. Each unsigned byte stores a peak divided by 16. Hermitian indices use bits 0 through 11 for three coefficients e in 4-bit nibbles and bits 12 through 17 for the three coefficients d in the basis (1,7) of GF(4). Within each row the peaks are stored by index, independent of their order of computation.
* `check_lifts.cpp` verifies each of the 819 shifts by evaluating it at all 4096 inputs. A putative pair of peaks totaling 800 or more must have one member at least 400. A quartet totaling 1408 or more must have one member at least 352. Thus the loop starting at peaks of at least 352 covers both tests. It recomputes the full Walsh spectra for 2273 quartets using a separate scalar transform and tests the constraint on the four slopes.

The index in the truth tables is x+16y+256z+4096u+8192v. Set v=0 in 13 variables. Field elements use the polynomial basis modulo a⁴+a+1 with the constant term in the least significant bit. Integer 7 represents a²+a+1. A truth table is one line of binary digits, followed by a newline.

An optional independent AVX-512 implementation of the peak computation is included in `alt`. Both peak arrays matched byte for byte. Run `bash alt/compare.sh` after the main script on a compatible Linux x86-64 CPU.
