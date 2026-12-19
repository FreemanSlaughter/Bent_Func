# Orbit bounds and searches

The proofs in [subgroups.md](subgroups.md) are separate from the heuristic searches. Run `python3 line_bound.py` to check the local inequalities used in the order-seven proof. The argument at 1000 uses the earlier reduction to Walsh coefficients divisible by 16.

## Search families

Each mode assigns one sign per input orbit. The finite fields of dimensions $d=2,3,4,6$ use the polynomial $X^d+X+1$ and the polynomial basis in ascending order. Blocks are listed from the low bits up. A block with exponent $k$ is multiplied by $X^k$ and unlisted bits are fixed.

* Modes 0 through 4 use five two-bit blocks. The exponent vectors are all words in the ternary kernel of a two-row matrix. Its columns, coded 0 through 3, are $(1,0),(0,1),(1,1),(1,2)$. The five column strings are 00001, 00011, 00012, 00112 and 00123. Each group has order 27.
* Modes 5 through 8 use one generator of order 21 with dimensions $(6,3,2)$ and exponents $(3,e,f)$. Here $e=1$ on odd modes and 6 on even modes, and $f=1$ from mode 7 onward and zero before that.
* Modes 9 through 12 use one generator of order 15 with dimensions $(4,4,2)$ and exponents $(1,e,f)$. Here $e=1$ on odd modes and 7 on even modes, and $f=1$ from mode 11 onward and zero before that.
* Modes 13 through 15 use one generator of order nine with dimensions $(6,2,2)$ and exponents $(7,0,0),(7,1,0),(7,1,1)$ respectively.

## Reproduction

```sh
g++ -std=c++20 -O3 -march=native subgroups.cpp -o subgroups
./subgroups 500 100000 > rerun.txt
python3 verify_search.py
```

Each mode uses 500 independent starts with 100,000 proposed single or double sign flips per start. The annealing loss sums squared excesses above a randomly selected even threshold from 40 through 54 over one representative per dual orbit. Records minimize the peak, breaking ties by loss at 52. The 800 million proposals include rejections and repetitions. Floating-point acceptance decisions can vary by platform.

The rows of [search.txt](search.txt) give mode, orbit count, proposals, best peak, tie-breaking loss and a sign mask with 1 marking a negative orbit in order of increasing least input. The C++ code verifies each peak by direct summation. The separate Python verifier rebuilds the orbits from the archived masks and checks all 2,048 coefficients by a butterfly transform. Modes 1 through 12 attained peak 64, yielding nonlinearity 992. Modes 0, 13, 14 and 15 reached peaks 68, 72, 66 and 68. No improvement on 996 was found.
