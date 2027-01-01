# The ten-bit quartics at weight 284

The [eight-flat cutoff](cut284.md) permits the [weight-280 enumeration](form280.md) at the new total 284. With fourth part Γ(Q) for a nonsingular alternating form Q, there are **exactly five affine classes**, represented in [model284.hpp](model284.hpp). Use the five adjacent coordinate pairs, q the sum of their products, and the sum of products of two whole pairs for the fourth part. Add the displayed monomials of degree at most three. A monomial is the product of the bits selected by its mask, with the first coordinate least significant. Zero terminates each list.

## Verification

For B write D for the transform of B(−1)^q multiplied pointwise by (−1)^q, the dual sign in these paired coordinates. The [signed inversion argument](form10.md) permits affine isometries in the dual coordinates. The [checker](check_form284.cpp) orders the positions of D on each proposed model by the multiplicities of their values. It chooses the first point as the origin and then takes one point outside each growing affine span. This gives an affine basis. The five pairs of extrema distinguish the models, since [the fourth part recovers Q](form276.md).

For each candidate the checker selects a model from its extrema. It tries possible images of the eleven chosen points with matching values, preserving the pairings between differences from the origin. Each extension checks all the signed values on the newly included half of the span. A complete match checks every pairing in a basis, proving invertibility by nonsingularity of the pairing matrix. All 1024 values agree after the affine isometry. Mismatches abort the scan.

All the enumeration steps on eight bits, including the reduction by isometry of one eight-bit section, are the ones at weight 280. The first three section bounds with l the minimum in a parameter set are 62, (284−l)/3, (284−2l)/2. The test of the fourth section uses the forced polar and every affine choice. The recorded scan covers 21891 parameter sets via 16 full scans. The counts include repetitions.

| Model | Minimum D | Maximum D | Records verified |
|---:|---:|---:|---:|
|1|−80|80|1721791|
|2|−80|72|5316786|
|3|−88|64|868415|
|4|−72|40|1150383|
|5|−72|72|396123|

Compile with GNU C++17 and optimization, keeping assertions enabled, alongside check_quartic8.cpp and model284.hpp.
