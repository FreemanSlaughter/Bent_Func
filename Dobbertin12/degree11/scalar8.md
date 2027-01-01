# The seven scalar profiles at weight 1024

Continue [the first screen](cubic1024.md) with exactly one independent component of M. All seven remaining profiles have Q=M after identifying M with its scalar component. Take M·w=Mw₁. The polars of M,H are independent. Put δ=H+ℓ. Let the half-ranks before and after adding q be (i,k) for M, (h,l) for δ and (g,r) for M+δ.

## Lower bounds for J*

First suppose the L components span three dimensions as functions. They include an affine direction since the polar span has dimension two. A constant one makes the union full. For a nonconstant affine direction the union with the component of polar M has size at least (128+2m(i))/2 by adding the three weights, where m(i)=128−128/2^i. The mismatch count d adds at least 16 on the affine one's hyperplane. Indeed μ is one there and the hyperplane splits into two six-flats with nonsingular restriction of q, each contributing at least eight. Thus J*≥176 for i=2, ≥192 for i=3, ≥200 for i=4. Together with J* equal to 2 modulo four these are impossible by the ceilings below.

Otherwise J* is a sum of three weights as in [the quartic table](quartic8.md), with pairwise differences of half-ranks i,h,g. Use 186 if any complementary half-rank is zero. For the sorted triple a,b,c of half-ranks the following other floors suffice.

* Use 170 for 1,1,2 and 174 for other triples with c≤2.
* For c=3 take 174 for 1,2,3 and 178 otherwise.
* For c=4 take 178, increased to 182 if a≥2.

For the last increase, a sum at most 178 with all weights at most 62 cannot have a rank-eight difference by the table. If the smallest weight is 46, both others must be 66 and both have rank-two difference from the first, by [the small-weight calculation](check_quartic8.cpp). Otherwise a weight above 62 forces 54,58,66, which also has a rank-two difference.

## A signed inequality

Write Yⱼ(b) for the normalized w coefficient of X at z=j. Set Zⱼ(b)=γYⱼ(b), and denote the first-coordinate frequency by 1. These symbols here refer only to signed X coefficients. Add to 16D+4V² at each x the quantity

    8(−1)^δ ( Z₀(0)+Z₁(0) + (−1)^(q+M) Z_{1−q}(1) ).

The sum of the added terms is at most

    8 [256·2^h + 128(2^g+2^r)].

For the first two terms expand the quadratic sign in characters and use the full signed test from the first screen. Its normalized Fourier absolute sum is 2^h. For the last term use the restricted signed test with mask M+δ. The opposite signs on the two active sections are permitted by the absolute values.

Minimizing locally gives the following values in order of q,M,δ interpreted as binary digits.

    521, 449, 361, 361, 609, 209, 505, 361.

In detail, on q=0 put z'=A+M, with active parity zero, active signed constant z'+M+δ and inactive constant z'+M. On q=1 take either active parity p, active signed constant p+1 and inactive constant z'=p+1+δ. Multiply active entries by the indicated sign. Absorb γ on inactive entries by sign symmetry. Use the two four-point lists of the first screen, retaining only signed means summing to −1 modulo four. The contribution from V is the square of their difference in these units.

## Counting the eight cells

The [integer check](check_scalar8.py) runs with Python 3. In the initial C++ screen the flag `-DPLANE_ONLY` uses only the two-dimensional bound when there are already two independent M polars. This produces seven scalar and three two-label profiles. It uses the earlier bounds p₁,d₀≥10 and p₁+d₀≥32,30,46,46 for types 31,22,40,41 respectively. The n₀ floor is three for type 31 and ten if n=0. For each J* floor, try every possible even p₁ (the defining product has degree at most six), take the smallest allowed d₀ and upper-bound n₀ by each earlier price row. This gives a ceiling for p₁+n₀. A ceiling of −1 excludes the floor and all larger values. In particular J*≥190 is impossible throughout, as is J*≥178 for the type 22 row.

Enumerate the scalar profiles of δ and M+δ by the quadratic weight, trace and rank rules of the first screen. On either side of q the number with δ=1 and M=0 is half the sum of their two weights less half the M weight. On q=1 every M=δ=0 contributes to either p₁ or n₀, so apply the ceiling. Sum the eight minima with the resulting cell counts and subtract the bound on the added terms. One may repeat after the shear w₁↦w₁+z, which interchanges δ and δ+M and preserves all zero-frequency and count conditions. Use the stronger result. It must be at most 448(320−J*).

| t | n | u | Pairs tested after ceilings | Least excess in units of 1/448 |
|---:|---:|---:|---:|---:|
|120|36|108|2|13488|
|120|28|100|71|2000|
|136|36|60|2|7984|
|136|36|92|58|1216|
|136|28|84|80|2016|
|136|0|120|7|1984|
|136|32|88|38|1616|

All excesses are positive. This rules out the scalar profiles.
