# Two explicit types at the new degree-nine boundary

Suppose wt T=512. By the [hyperplane exclusion](factor512.md) and [linear-factor comparison](split512.md), the cubic part has no linear factor. We show that, up to affine change of coordinates, **only two shapes of T need to be considered**. All displayed letters are independent bits within each row. Unused bits are free.

    I     z ab + u cd + zu e      (seven essential variables)
    II    z ab + u(ac+bd)         (six essential variables)

This is a classification of the possible residue words subject to the previous restrictions. Neither row provides a Boolean function of nonlinearity 2012.

## A smallest hyperplane

Choose an affine hyperplane meeting the support in the smallest number m of points. We have 0<m<256, since the mean intersection size is 256 and equal counts everywhere would annihilate all nonconstant Fourier coefficients. The restriction still has degree three. Indeed a degree drop would give a linear factor of the cubic part.

By [Kasami–Tokura](cubicfactor.md) on ten variables, the restriction is either a sum of two disjoint triples or a bit times a sum of paired products. The former has weight 224. In that case the absolute sign transform of T at any nonzero frequency is at most 4(256−224)=128 by minimality, and the same holds at nonzero frequencies after restriction by averaging. But the disjoint-triple restriction has a coefficient of magnitude 192, by using a nonzero frequency on one triple and zero on the other. Thus the second form applies, with

    m=256−256/2ᵏ,    1≤k≤4.

Use the hyperplane label and the factor bit as two coordinates. Of the four parallel nine-flats, one has zero restriction, one has weight m, and the other two have total weight 512−m. The restrictions are all quadratic or lower because the cubic part on the chosen hyperplane vanishes on the direction of these flats. Each of the latter two weights is at least m since its flat together with the zero flat is a hyperplane. Hence 3m≤512, so k=1 and m=128.

By a change of the two labels put the zero section at 00 and the weight-128 section at 10. Write z,u for the labels. On 10,01,11 let the words be f,g,h, respectively. Then f+g+h is affine by the cubic degree bound, and the possible weight triples are

    (128,128,256),      (128,192,192),

up to interchange of g and h. These follow from the quadratic weight formula. Write P,Q for the polars of f,g. The polar of h is P+Q.

## Recovering the full word

One may translate the nine variables independently on the three nonzero labels. The three labels are affinely independent, so these translations extend to an affine change on eleven bits and preserve the zero section. A quadratic of a given polar and weight below half is a translate of the sum of paired products in any prescribed symplectic coordinates. A balanced quadratic retains a nonzero linear term on its radical.

For (128,128,256) the two polars have rank two. If P=Q, the cubic part of T is divisible by z+u, since the remaining term has the factor zu in exterior degree. This was excluded. For disjoint images take P=ab,Q=cd and h=ab+cd+e after translation. This gives I. When they meet in a line take P=ab,Q=ac and h=ab+ac+ℓ. Here ℓ must use a coordinate outside a,b,c. Otherwise the cubic part lies in five variables and has a linear factor. Indeed its complementary two-form in dimension five has a nonzero radical, which corresponds to such a factor. With ℓ independent we obtain z ab+u ac+zuℓ. This is II with the central three bits a,z,u, and one separate partner on each of their three pairs.

For (128,192,192) the ranks of P,Q,P+Q are two, four, four. The polar images meet since otherwise P+Q has rank six. If they meet in one dimension take P=ab,Q=ac+de by completing the common covector to a symplectic basis. Now h=a(b+c)+de is a sum of two pairs on independent covectors. Thus T=z ab+u(ac+de), which is I with central variables a,u. If the plane of P is contained in the four-space of Q it must be isotropic for the inverse polar of Q, since a nonsingular plane would lower the rank of P+Q to two. Take P=ab,Q=ac+bd. Then h=a(b+c)+bd has the required weight, giving II.

The two words each have weight 512 and their cubic parts have support dimensions seven and six, respectively, as is also seen by their independent coordinate contractions. They are inequivalent. The open task at this weight is to analyze the possible quadratic differences q+T on these two models.

## A restriction on the unused coordinates

The [model check](check_types512.py) verifies both weights, the minimum hyperplane intersection, and injectivity of contraction and multiplication by a linear form on the essential space. Let r be the sign of q, and let s count the independent directions among the unused variables in which q changes by a constant. The Walsh support of r has size at most 2^(11−s). Thus [correlation](planes448.md) and Cauchy–Schwarz give

    226+36 ≤ d₀+d₁ ≤ 16·2^((11−s)/2)−32.

Here d₀ is even and d₁≥36 by the [minimum-weight exclusion](../spectral/minimum.md). Consequently s≤2. If the quadratic difference q+T has polar rank 2k on the unused variables and its remaining radical couples to the displayed coordinates with rank ℓ, then 2k+ℓ≥2 in I and 2k+ℓ≥3 in II.
