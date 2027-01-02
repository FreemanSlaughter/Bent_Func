# Two congruences for the correction support

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

These conditions apply to **every cubic phase** in the [degree-nine problem](../spectral/cubic.md). Let q be the phase, r its sign, C the odd correction, S its support and c its weight. Use unnormalized Walsh transforms on eleven bits. Then for every frequency a and every shift h,

    c ≡ hat r(a)/8  (mod 4),         |S ∩ (S+h)| ≡ c  (mod 4).

Thus in the odd spectral case every nonzero difference occurs an **odd** number of times among unordered pairs of points of S. In particular S+S is the whole space. In the even spectral case every nonzero difference that occurs must occur at least twice. Both tests are independent of the unknown correction terms of degree at most four.

## Proof by counting covers

Let R be the second binary digit of the integer sum of the distinct monomials of q. It is the binary sum of all products of two different monomials. By the [coefficient calculation](b21_672.md), C=R+L with deg L≤4. The weight of L is a multiple of four and the product RL has even weight by degree. Thus c≡wt R modulo four.

In the integer expansion of the weight of a binary sum of monomials of degree at most six, the single terms contribute multiples of 32. Modulo four, only pairs covering all eleven coordinates contribute, with coefficient −2. Apply this to R, keeping the products indexed by pairs even when some products coincide. A covering pair of products must come from four distinct monomials of q, since three monomials cover at most nine coordinates. Each covering four-set contributes three pairings. Thus c is twice the number of such four-sets modulo four. The same number gives hat r(a)/16 modulo two by the [four-set expansion](../spectral/odd.md). Adding a linear term cannot change this count.

In coordinates with h the last axis, write the cubic part A as zP+Q for a two-form P and three-form Q on the remaining coordinates. On the ten-bit quotient the difference C(x)+C(x+h) has degree at most five and fifth part P∧Q, by taking the z coefficient of the divided square of A. Its weight modulo four is again determined by pairs covering the whole space. Only two disjoint degree-five monomials contribute. Their count is even, since each partition into two terms of P and two terms of Q can be paired across P and Q in two ways. Thus the quotient weight is divisible by four. It counts exactly the points of S whose translate is outside S, proving the second congruence. The same proofs give both congruences for the **whole** even correction B on replacing q by T. The inactive weight b is a separate quantity.

## A strict inequality and the weight 928

Use the [joint spectral inequalities](upper712.md) with rank Ξ=2k. **For odd spectra and k=4 one always has**

    19D + 16c < 9472.

Indeed equality would force equality separately at every position in the first pointwise bound there. Substitution in its k=4 row leaves exactly the pairs

    (ρ,s) = (−7,1), (−3,1), (5,0), (9,−1), (9,0).

In particular z₁=0 and e=3c. Put a and b' for the counts of −7 and −3. Then 5 occurs c−b' times. The identity for Σρ gives

    4a + 2b' + c = 4352 − 8D − 6c.

As c≡2 modulo four this forces b' odd. But b' counts the points of S in the support of s. This is an affine eight-flat, the Walsh support of a rank-eight quadratic sign. The restriction of C has degree at most six and therefore even weight. This contradiction proves strictness.

In particular at w=928 the odd k=4 case has b≥10, D≥416 and c≥98 by the rank bound c≥96 and the first congruence. Already 19·416+16·98=9472. For even spectra with k=2 the same congruence raises the lower bound c≥94 to 96 whenever the nonzero-derivative argument applies. Here D≥412 and p≥768, so e≤1920−7·412/2−768/4=286. A linear structure is impossible since D+60>480−768/16. Thus this case also fails. These refinements leave the low-rank cases to be tested separately.
