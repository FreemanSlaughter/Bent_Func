# The three ten-bit classes at weight 272

Let Q be a nonsingular alternating form on ten bits. There are exactly three affine equivalence classes of quartics with fourth part Γ(Q) and weight 272. The equivalences preserve Q, expressed in the chosen coordinates. For each model let p(x)=⌈wt(x)/2⌉ on a binary block. Write x₁,…,x₁₀ for the bits in order.

1. With blocks u,v,w of sizes 6,2,2 take m=p(u)−p(v)+p(w).
2. With one block take m=p(x)−1 and define P=(x₁+⋯+x₆)x₈(1+x₇+x₉).
3. With blocks u,v,w,y of sizes 4,2,2,2 take m=p(u)−p(v)−p(w)+p(y)+1.

Set P=0 in classes 1 and 3. In all cases use

    B=[m≡0 or 3 modulo 4] + P,     Q=pol(m mod 2).

These are the [three models](model272.hpp). The form Q has all off-diagonal entries one within blocks, zero elsewhere, and is its own inverse. Each has the stated fourth part. For instance p(x) mod 2 is the sum of the linear and quadratic elementary symmetric polynomials. The integer coefficient divisibilities for 2m−3 and the congruence 2m−3 ≡ (−1)^m + 4(B+P) mod 8 show that the fourth part is Γ(Q). The signed transforms below take the value −84 on 8, 6 and 11 positions respectively, distinguishing them.

## Enumeration

Use [the four-section classification](quartic10.md) unchanged with cutoff 272. A lightest section of weight at most 62 is still available. Otherwise each eight-bit section has weight at least 66 since the section weights equal two modulo four. Each affine hyperplane then has weight at least 132, so a nonconstant Walsh coefficient of the sign has magnitude at most 16. This contradicts 4·272·752>1023·16². The [checker](check_form272.cpp) runs the full section scan and compares every weight-272 record with a model. There are 797512, 3136608 and 1899852 matching records respectively, including repetitions.

For clarity, the invariant is D=s times the unnormalized transform of B(−1)^q for a quadratic q with polar Q, where s is the sign of the transform of (−1)^q. Matching all 1024 entries under an affine transformation preserving the inverse polar suffices by the [signed transform inversion](form10.md). Adding an affine term to q only translates D, so the class 2 checker may use p(x) instead of p(x)−1.

Here is how the matching basis of covectors is chosen. The number of entries −84 selects the model. In classes 1 and 3 the origin is the xor of the three positions with D>80. Translate the negative positions of magnitude at least 80 by this origin, omitting the origin itself. Group them by pairing to one under the inverse polar, and order groups by decreasing size. Adjoin the positive triple after translation. Omit one point per group to get a basis. In class 1 put the positive group between the two negative groups.

In class 2 take any position −60 as origin. Translate the six positions −84 and the other five positions −60 by it. Write a for the first vector from −84 and b₁,…,b₅ for the other five vectors. Order the latter to give value −20 at a+b₁+b₃ and a+b₄+b₅ in translated coordinates. Use all six first vectors followed by b₁,…,b₄. In every case the program verifies the pairing of the ten vectors against the actual model polar, then verifies all the signed transform values. Thus the choices used to obtain a basis require no assumption of uniqueness.

Compile check_form272.cpp alongside check_quartic8.cpp and model272.hpp with GNU C++17, optimization and assertions.
