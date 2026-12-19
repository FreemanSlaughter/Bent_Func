# Checking the fourteen-variable searches

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Read the [proof](../fourteen-search.pdf) for the reductions. Run all commands below from this directory. Keep assertions enabled in both languages. Use Python 3.10 or later, the standard library and 64-bit Linux with GCC supporting C++20. The optimized enumeration uses AVX-512F and AVX-512BW. The short checks need only Python.

## One-command verification

```sh
python3 reproduce.py
python3 reproduce.py --full --jobs 4
```

The first command checks the projection and spectrum tables, the last six lower-degree diagonal candidates, all 128 quadratic masks and both published lists of final quartics. The second includes fresh runs of the lower-degree search, the two extreme-slice searches and both new enumerations. It requires the compiler features above and OpenMP. All work runs in a temporary directory and is compared with the published transcripts. Expect the full check to take substantially longer than the short one. To audit the inputs and replay the outputs of the two new enumerations from existing run directories, use `python3 reproduce.py --replay work48 work12`.

## Short checks

```sh
python3 audit_projections.py
python3 quadratics.py
python3 finalists.py 48
python3 finalists.py 12
```

The [projection audit](audit_projections.py) constructs the 73 monomial orbits in the original coordinates. It reconstructs the 320 admissible projections and 72 multiplier representatives and checks the signs in the table of normalized diagonals. The earlier exclusions of low diagonal degree, magnitude 72 and magnitude 96 are inputs to this audit. Their separate reproductions are described [here](../README.md#earlier-computations).

[Magnitude-16 finalists](finalists48.txt) and [magnitude-40 finalists](finalists12.txt) are recorded in the original coordinates. Bit $j$ of the decimal orbit mask selects the cyclic sum of **distinct** translates of the $j$-th quartic representative. Representatives are sorted by their least 14-bit mask, starting with index zero. Bit zero corresponds to coordinate zero. The [checker](finalists.py) builds truth tables directly from monomial evaluations, verifies the projection and the coefficient at zero and finds a failing Walsh frequency for every recorded mask. It compares the number of records per family to the transcript. These checks verify the end of the calculation. Exhaustiveness additionally requires running the enumeration.

## Magnitude 16

[Transcript](families48.txt) · [Checks on the final candidates](finalists48-checks.txt)

```sh
g++ -O3 -march=native -std=c++20 family48.cpp -o family48
python3 families.py --mode inputs
python3 audit_tables.py work48
seq 0 47 | xargs -n1 -P4 sh -c './family48 < "work48/$1.in" > "work48/$1.out"' sh
python3 families.py --mode replay > local48.txt
diff -u families48.txt local48.txt
python3 finalists.py 48 --pack work48
```

The last command rebuilds the candidate file in place. The parallelism can be adjusted. To run just one case, use e.g. `python3 families.py --case 0` after compilation. Indices start at zero in [remaining.tsv](remaining.tsv) after filtering on absolute sum 16. Each complete run visits $2^{25}$ values of the outer block. The published counts use the available stabilizer action except in rows 18 and 32, which were searched in full.

## Magnitude 40

[Transcript](families12.txt) · [Checks on the final candidates](finalists12-checks.txt) · [Twelve projections up to multipliers](magnitude40.tsv)

```sh
g++ -O3 -march=native -std=c++20 family12.cpp -o family12
python3 last12.py --mode inputs
python3 audit_tables40.py work12
seq 0 11 | xargs -n1 -P4 sh -c './family12 < "work12/$1.in" > "work12/$1.out"' sh
python3 last12.py --mode replay > local12.txt
diff -u families12.txt local12.txt
python3 finalists.py 12 --pack work12
```

The same indexing convention applies after filtering on absolute sum 40. This stage uses both global signs of each possible diagonal spectrum. A target combines a signed single-bit sum with the projected residue bits. The program takes a union of the allowed values at each of the five weight-three slices. It then uses the affine hull of each such constraint and the balance of the derivative in the all-ones direction. If an entire affine solution space fails the derivative condition the program omits it from the trial count. Otherwise the trial count includes the full space, even if individual blocks are skipped by the derivative check.

## Reading the transcripts

The first three fields are the projection masks. Subsequent counts track the following operations.

| Field | Count |
| --- | --- |
| outer | Assignments of the 25 outer coefficients |
| selected | Assignments retained by the chosen symmetry reduction |
| extreme | Assignments passing the magnitude at the all-ones slice |
| allowed | Pairs of outer assignment and spectral target passing the single-bit slice |
| linear | Consistent linear systems after fixing that pair |
| trials | Sum of the sizes of the affine solution spaces submitted to the quadratic search |
| short_hits | Assignments reaching the scalar check, including any spaces too small for parallel evaluation |
| hits | Triples of coefficient blocks passing the 32 retained equations with all five final bits restored |
| slice | Triples passing the direct checks of slice magnitudes |
| W0 | Candidate records with the required absolute Walsh coefficient at zero |
| W1 through W16383 | Successive survivors at the listed frequencies, in the order printed |
| bent | Candidates with the required magnitude at every Walsh frequency |

A trial counts a choice of the outer block, spectral target and middle block. Several targets can yield the same partial equations. Counts can therefore include repeated quartics. For the transcript the input mask is $(t\ll 7)+z$ for $f(t+z,t)$. The direct checker of final candidates uses the original cyclic coordinate order, so the first failing frequencies in the two checks can differ.

## Additional checks

```sh
g++ -O3 -march=native -std=c++20 audit_kernels.cpp -o audit_kernels
./audit_kernels
g++ -O3 -march=native -std=c++20 outer_check.cpp -o outer_check
./outer_check work48/0.in
```

The [table audit](audit_tables.py) uses monomial evaluations, slice sums and independent reconstruction of the symmetries. The [kernel tests](audit_kernels.cpp) compare the optimized linear elimination, quadratic substitution and enumeration with scalar calculations. The [outer check](outer_check.cpp) compares selected Gray states against direct polynomial evaluation and can be applied to any of the 48 inputs. These are targeted checks of the implementation. Expected outputs are in [audit_tables.txt](audit_tables.txt) and [audit_kernels.txt](audit_kernels.txt).

For the signed sums, derivative checks and outer states in the magnitude-40 search, use the following supplementary tests.

```sh
g++ -O3 -march=native -std=c++20 audit_filters.cpp -o audit_filters
for i in $(seq 0 11); do ./audit_filters < "work12/$i.in"; done
g++ -O3 -march=native -std=c++20 outer_check40.cpp -o outer_check40
./outer_check40 work12/8.in
```

Compare [the signed-slice tests](audit_filters.txt), [outer-state comparisons](outer_check40.txt) and [the table audit](audit_tables40.txt).

## Checking every coefficient of the weight equations

[Direct weight checker](audit_weights.cpp) · [Transcript](audit_weights.txt)

```sh
g++ -O3 -march=native -std=c++20 audit_weights.cpp -o audit_weights
for i in $(seq 0 47); do ./audit_weights 16 < "work48/$i.in"; done
for i in $(seq 0 11); do ./audit_weights 40 < "work12/$i.in"; done
```

The table audits above check the truth tables against monomial evaluations. Starting from those tables, the weight checker reconstructs each coordinate restriction and directly counts its ones. On the diagonal it uses the quadratic determined by $Q$. In every family it tests all 36,051 choices of the 60 bits of weight at most three.

These points determine every multilinear polynomial of degree at most three by subset inversion. The integer weight expansion has no terms of degree four or higher modulo eight. The checker tests divisibility by four at all interpolation points, applies the slice offsets when needed and compares all supplied slice bits with the values computed directly. For the coordinate restrictions it forms the vector $s$ of 108 true weight parities and the vector $r$ of the supplied equations at every point. Binary elimination on the pairs $(s,r)$ checks that every dependency among the first entries also holds among the second entries. Thus one linear map sends $s$ to $r$ at all interpolation points, and therefore everywhere. This proves that every solution of the necessary weight conditions survives the projected system. It checks the equations separately from the optimized solver.
