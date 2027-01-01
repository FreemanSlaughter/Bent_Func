# Four-point projections exclude the factored weight 448

**Subsequent result.** [Excluding weights 384 and 532](boundary.md) gives the updated bounds and proof guide.

In the [cubic comparison](cubicfactor.md) the weight-448 residue T=zR, with R of polar rank six, is impossible. This eliminates all 19 remaining rows of that type. The other weight-448 form, a sum of two disjoint three-variable products in affine coordinates, is separate.

## The two projections

Use the two quadratic sections of the sign r on ten bits. They have rank eight and disjoint affine Walsh supports S₀,S₁ of size 256. Their two-dimensional radicals have at least one nonzero common direction h. The full eleven-bit transform of r has absolute value 64 on the 1024 points above S₀ and S₁ and vanishes elsewhere. Write its sign there as s. On this support put

    δ=1−sv,    η=Σδ=2(480−d₀−d₁),

by the correlation identity. Here v is zero or ±1, so Σδ²≤2η.

Let G=(9−rY₁)/4, taking values zero through four. Its parity is C. On each section j sum G on each four-point coset of that section's radical, calling the 256 sums L. In what follows sums without a section index include both sections. We claim

    Σ L = 512+4η,      Σ (L−1)² ≤ 64η.                            (1)

For the first identity use ΣrY₁=16(1024−η) and ΣG=ΣL. For the second take the orthogonal projection of Y₁ on section j to the characters in Sⱼ. Since Sⱼ is a coset of the annihilator of the radical, this averages over the four-point cosets after multiplication by the character giving the sign variation of r along the radical. The result is r(9−L). Hence the squared norm of the projection minus 8r is 4Σ(L−1)² on this section.

At a frequency ξ in Sⱼ the section transform of Y₁ is 256 times the sum of the two v values above ξ, the second multiplied by (−1)^j. Replacing v by s gives exactly the transform of 8r on this section. By disjointness the two signed errors add in absolute value to δ(ξ,0)+δ(ξ,1). Parseval in ten variables therefore gives

    4Σ(L−1)² = 64 Σ_{ξ in S₀ or S₁} (δ(ξ,0)+δ(ξ,1))²
              ≤ 128 Σδ² ≤ 256η.

## The extra cost of coincidences

Write c=d+e for the two weights of C and z₁ for the number of positions with G=2. Then ΣG²=4ΣL−3c−4z₁. Let I=ΣL²−ΣG². From (1),

    56η ≥ 1536−3c−4z₁+I.                                        (2)

In a coset with n odd entries of G the contribution to I is at least n(n−1)≥n−(n mod 2). In a section of C of weight d this gives a lower bound d−wt E where E is its sum modulo two on the radical cosets. We use the following refinements with the [light comparison](cubicflat.md) and a the weight of A from the preceding argument.

* If (a,d) is light the section is invariant on its own radical. Each occupied coset contributes at least twelve, giving 3d.
* If (a,e) is light, the other section ignores h. The fourth parts of the sections sum to Γ(U)+Γ(V), which uses no h. Thus the difference in h of the section of weight d has degree at most two. Taking one further difference shows E is affine on eight bits. All section weights in the input rows are below 256, so wt E is either zero or 128. In particular it is zero for d<128.
* When (a,e) is light, e=0 and d=128, wt E=128 is also impossible. Otherwise the difference in h on the nine-bit quotient has weight at least 128 and at most d. Equality forces its support to be an affine seven-flat by the quadratic minimum. All 128 points of the original section must lie in its preimage, since every point of the difference requires at least one and there is no weight left. Thus its fourth part has a linear factor. This fourth part is Γ(U)+Γ(V) because the other section vanishes, contrary to the [no-factor argument](cubicfactor.md).

Apply these bounds twice, interchanging d and e. For the other sections use only nonnegativity. In (2), use the lower bound for z₁ throughout because raising z₁ by one decreases the available left side by 112 and the required right side by only four. The [integer check](check_cosets.py) excludes the 19 rows at weight 448. For example, (a,d,e)=(184,0,128) gives η≤18 at the minimum z₁=40, hence 56η≤1008, while the right side is at least 1120. At weight 384 the check retains 236 rows with common radical dimension one and 30 with dimension two. These are necessary triples of weights only.
