# Core quartics of weight 280

## The cutoff of 62 still applies

Let B be a ten-variable quartic whose fourth part is the divided square of a nonsingular alternating form Q. Assume wt B=280. We claim that some affine eight-flat with Q nonsingular on the direction has weight at most 62. Therefore the same [four-section enumeration](quartic10.md) applies.

Suppose the claim is false. Each such eight-flat has weight at least 66 since the weights are two modulo four. Every affine hyperplane splits into two such flats and so has weight between 132 and 148, divisible by four. Write H for the unnormalized transform of the indicator of B. Then F=H/8 is integral and |F(a)|≤2 for a≠0. Parseval gives

    Σ_{a≠0} F(a)² = 280·744/64 = 3255.

Let S consist of the nonzero covectors a with F(a) odd. Then S is nonempty by parity and 3255≤4·1023−3|S| gives |S|≤279.

For a,b pairing to one under the inverse of Q, the flat on which both vanish has weight

    70+2(F(a)+F(b)+F(a+b)) ≡ 2 mod 4.

Hence if a belongs to S, among the 512 covectors b pairing to one with a exactly 256 belong to S, by pairing b with b+a. There must be two distinct orthogonal members a,c of S, since the Gram matrix of twelve vectors pairing to one off the diagonal would have rank twelve. The 256 covectors b orthogonal to a and pairing to one with c now supply 128 further members of S by pairing b with b+c. This exceeds 279 and proves the claim.

## Three representatives

There are **exactly three affine classes**. Use the five adjacent coordinate pairs in order, the quadratic q given by their sum of products and the corresponding fourth part C. The [model file](model280.hpp) specifies three representatives by adding to C the indicated monomials through degree three. A mask k denotes the product of the coordinates indexed by its one bits, with the first coordinate least significant. The ten-bit signed transforms of these three words have minima −76, −84 and −100 respectively. Thus they are distinct by [signed inversion](form10.md) and the [recovery of Q](form276.md).

## Reducing the search by certified equivalences

The [checker](check_form280.cpp) starts as at [276](form276.md). When a parameter set admits an eight-bit section of weight at most 62, take one such word and compare its signed transform against retained examples on eight bits. In dimension eight the dual sign is obtained by dividing the transform of the quadratic sign by 16 in place of 32. The proof of signed inversion works unchanged in that dimension.

It is enough to identify **one** such section with an earlier example by an affine isometry of the underlying form. Indeed applying this affine map on the eight coordinates to all four sections preserves the ten-bit fourth part. All sections in one parameter set differ by quadratic or lower words. Therefore after the map every section belongs to the earlier parameter set, and every completion has already been covered there. This applies regardless of which section of the candidate was used to establish equivalence.

To certify a match, the checker picks an origin and basis by taking independent differences in order of increasing multiplicity of the signed transform values. It tries images preserving the values and pairings, checking the entire growing affine span after adding each basis vector. Every successful match is checked on all 256 entries with the same affine isometry. A failed or interrupted match search simply triggers the full enumeration for that parameter set.

This covers 21891 parameter sets via 16 full scans in the recorded run. The scans order four sections by weight. When the smallest available weight for the parameter set is l, the first three sections have weights at most 62, (280−l)/3 and (280−2l)/2 respectively. For each admissible triple the fourth polar is forced. Both choices of constant and all linear terms are checked. The implementation caches only the first 50000 signed transforms and verifies the first two indices are within that range. A third index above the range uses a separate buffer.

## Ten-variable verification

For each weight-280 record, choose a basis of the inverse polar space from the positions of rare signed-transform values, using the rules in the checker. In model 1 use the two positions of value 60 for the origin and first difference. In model 2 use the four positions of value −84 for the origin and first three differences. In model 3 use the binary sum of the five positions of value 108 for the origin. The checker compares the pairing matrix with the fixed reference basis of the proposed model and checks all 1024 signed-transform values in these coordinates. The reference bases are nonsingular by direct enumeration. This supplies an affine isometry for every comparison, with no inference of equivalence from histograms alone.

| Model | Minimum signed value | Records verified |
|---:|---:|---:|
|1|−76|967705|
|2|−84|1469798|
|3|−100|51998|

Counts include repetitions and may depend on choices in the eight-bit cache. Compile using GNU C++17 and optimization with assertions enabled, alongside check_quartic8.cpp and model280.hpp.
