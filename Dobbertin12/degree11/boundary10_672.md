# Ten-bit boundary cores at weight 672

**Result.** The [boundary representative](class672.md) b14 is excluded. In b21 only 17 quadratic masks remain in this cover. In b23 the eleventh coordinate must couple to a nonzero slope in the quadratic phase. The other two ten-bit boundary cores b22 and b24 are outside this calculation.

We use the [same phase tests](high_t672.md) as for the disjoint triples, starting with the algebraic normal forms in [the cubic classification](class672_checks.txt). The projection masks are 771 for b14, 769 for b21, and 257 for b23. The generator checks the invariant kernels as before. In b23 the only three mutually disjoint cubic monomials have masks 7, 280 and 608. Thus the third divided power has the single term of mask 895. Its dual has rank two, giving the same lower bounds of 298 for d₀ and 240 for e as in the paired triples. We run only the unused-coordinate branch of b23, labeled b23u. For b14 and b21 use the general bounds 296 and 144 and run both branches.

| Model | Cuts | Cover | After spectrum | After incidence | After pairs |
|---|---:|---:|---:|---:|---:|
|b14|34|1182272|1103830|614196|619|
|b21|21|336394|305835|260742|1048|
|b23u|25|1141948|912903|275|0|

For b14, 500 masks fail strengthened incidence, 27 fail the coupled derivative test, and 92 fail by a [single integer multiplier vector](t672rowsb14.json). For b21 the corresponding counts are 416, 213 and 388 with [ten multiplier vectors](t672rowsb21.json). Two more fail the stationary test and twelve fail the two-volume test. The [remaining list](b21_masks672.txt) gives the decimal quadratic mask followed by the surviving b and e allowances separated by a colon. It includes 219 budget pairs. The checker regenerates every allowance before comparing the list. Membership indicates only survival of the specified tests.

Run from this directory with NumPy 2 and GNU C++17

    bash verify_t672.sh b14 b21 b23u

The arguments select the boundary cases. The default run of the same driver covers the seven large disjoint-triples models.
