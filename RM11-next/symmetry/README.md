# Odd-order symmetries of eleven-variable words

See [the argument](symmetry.md) for the exact bounds and the scope of the heuristic runs.

With a C++20 compiler and Python 3.10 or later, run

~~~sh
sh check.sh > results.txt
diff -u checked.txt results.txt
~~~

This checks the exact order-55 and product-one order-81 subgroup bounds, then measures distances from all 4096 affine functions for the order-55 example and the five saved heuristic candidates. The verification does not repeat the annealing.

To rerun the heuristic search from its seeds using one thread, run

~~~sh
sh search.sh > rerun.txt
diff -u searches.txt rerun.txt
~~~

The search uses floating-point acceptance probabilities. Small differences between math libraries may lead to different paths. The original runs used GNU C++ 14 on Linux x86-64. All exact verifications use integer arithmetic. Programs write temporary results in the build directory.

The two-line rotation witness after the header in best.txt lists values on the nonzero even-word cyclic orbits ordered by least integer representative, separately for each parity layer obtained by adding the all-ones vector. Both origins have value zero. For modes zero to three, best0.txt through best3.txt each give one binary value per orbit in increasing order of the least representative. Bits zero through eight are the three field elements, low bit first within each polynomial coordinate. The last two bits are either fixed or cycled on the three nonzero values. The verifier reconstructs all truth tables from these descriptions.
