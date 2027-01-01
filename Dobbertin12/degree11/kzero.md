# The identically zero inactive label at weight 1024

In [the small-span comparison](lowzu8.md) take N=0, K=q+M=0. The polar of M equals q and the scalar bound gives j≥70. By shearing u by z we may take H affine. Let E=A+qH and e=wt E. Inactive F is E everywhere and active F is E+H+u. In particular h=e/2. Both E and E+q have fourth part C.

Write b(G) for the mean absolute value of the unnormalized Walsh coefficients of G on the eight x bits. Testing the active sign against the u frequency, the two z frequencies give the signs of E+H and E+H+q, up to an overall sign. The affine term H does not affect the absolute means. Thus by the [balanced frequency estimate](constbal8.md) we have

    56·70 + 28e + 18·256 − 128(b(E)+b(E+q)) ≤ 6256.

Consequently e≤65 by b≤16. By the [quartic bound](quartic8.md), e≥46 and all weights of E and E+q after affine modulation are two modulo four. Every transform magnitude m is therefore four modulo eight. In particular 32m≤m²+240 from the two successive possibilities 12 and 20. Parseval gives b(E+q)≤15.5. Isolating the zero-frequency magnitude d=256−2e in the spectrum of E gives

    b(E) ≤ (d + (65536−d²+255·240)/32)/256.

At e=50 the upper bound on the sum is 28.609375 while the required lower bound is 28.6875. Increasing e through 65 grows the right side of the last display by less than 0.08 per unit, while the required sum grows by 28/128. Thus only e=46 remains.

The [finite verification](check_kzero.cpp) uses precisely the [quartic normal forms](quartic8.md), now with derivative sum cutoff 2·46·210. It keeps two representatives in the first half-rank case and four in the second. For each, the four six-bit sections returned by the small-weight search reconstruct a 256-entry word E. Direct signed summation gives absolute Walsh sums 2264 and 2624 for E and E+q in every case. These sums are invariant under the affine transformations of the classification since those preserve q up to an affine function. Hence the sum of the means is 4888/256, below the required 27.8125. This excludes K=0.

Run with assertions enabled alongside check_quartic8.cpp.

    g++ -std=c++17 -O3 check_kzero.cpp -o kzero
    ./kzero
