# The last 39 phases of class E

Use the [notation and cuts of class E](nine624e.md). We strengthen the lower bound on the inactive B weight a for cuts where all eight phase polars have rank six. Let Wᵢ be the six-dimensional covector image of Pᵢ and Rᵢ its two-dimensional radical. On the eight-dimensional direction space the fourth parts in question are K and K+Γ(Pᵢ), and c=Σdᵢ.

## When the allowance for e is below 768

Here c<256, so a cannot vanish. Indeed each divided square alone costs at least 32 by [rigidity](last448.md), adjoining a dummy bit to apply the nine-bit result. We obtain the following additional tests.

* **a=16.** The top K is a volume of support dimension four. Every dᵢ is at least 24 since the mean weight of the sum with all translates of the B section is 16+7dᵢ/8≥32. When dᵢ<32, adjoining a dummy bit and using the [translation test](class0.md) shows that both words ignore Rᵢ. Thus the support of K lies in Wᵢ, and dᵢ=24 since the low-weight tops at 28 and 30 require at least seven coordinates.
* Let Y be the annihilator of the support of this K. For each such i, the four-space Y contains Rᵢ and the restriction of Pᵢ to Y is nonzero. Indeed on the six-dimensional quotient by Rᵢ, identify fourth forms with bivectors by the volume pairing. In paired coordinates Γ(Pᵢ) corresponds to the inverse polar and K to a simple bivector on the plane Y/Rᵢ. The sum has rank four by the weight-24 form. If the plane were isotropic, extend its basis to a symplectic basis. Adding the product of the first coordinates of two different pairs leaves the inverse form nonsingular by a shear. This gives the contradiction.
* Bound the number of labels with dᵢ<32 by h, starting at five. For subsets of size six through eight, require that the radicals span at most four dimensions. If they span four, require each selected Pᵢ to be nonzero there. Stop at the first size with no qualifying subset. Hence c≥256−8h.
* **a=24.** Each dᵢ is positive. If dᵢ≤24 then both tops have at least two independent linear factors. Their factor spaces are disjoint because Γ(Pᵢ) is factorless. Every factor belongs to Wᵢ, since projection modulo one outside Wᵢ would express the factorless divided square as a form with a factor or as zero. Along any radical direction the common contraction is divisible by four independent factors and thus vanishes. K has support dimension six, so its support equals Wᵢ. For m the largest multiplicity of a radical, this gives c≥224−12m.
* **a=28 or 30.** No dᵢ is zero, and a weight of 16 would imply that the top K uses at most six coordinates by the same translation test. Hence c≥192.

The [low-weight forms](cubicfactor.md) used here exhaust the positive weights below 32.

## Larger allowances

In the 39 records the allowance is at most 801. Evenness gives c≤266. Consider a cut where a nonzero combination ν of the two coupling masks vanishes on its direction. Let h be the corresponding free direction. Then h is radical for all eight Pᵢ.

If a=0 all dᵢ are at least 32 and hence at most 266−7·32=42 each. By rigidity after adjoining a dummy bit, every C section ignores h. But the derivative of C in h has nonzero fourth part T₃ν, where T₃ is the cubic part of T. Indeed the lifted Y₁ contributes nothing in degree five modulo eight by character divisibility. In the phase sign 1−2q the terms involving h at that order modulo eight come from the pair of monomials hν and T₃ in the integer XOR expansion. The checker verifies that no nonzero core mask annihilates T₃ in exterior multiplication. This contradicts the eight vanishing derivatives. Thus a≥16 on every such cut.

## Integer certificates

Write A for the incidence matrix, y for the vector of 127 floors, and x for the 512 counts of inactive B ones above the core points. Then Ax≥y, 0≤x≤4 and Σx≤b*. For each surviving floor vector the [checker](check_last624e.py) reads [integer multipliers](last624e.json), checks nonnegativity, and verifies

    p·y − 4 Σ max(0,(pA)ᵢ−100000) > 100000 b*.

The left side is at most 100000 Σx. For consecutive identical floor vectors the checker uses the largest b*. The 69 strict inequalities cover all 39 records. No floating point optimization is needed for verification.
