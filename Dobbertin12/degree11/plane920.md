# The rank-two case also excludes c=100

**Freeman Slaughter** · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

Use the [rank-two notation](upper960.md). Suppose the phase spectrum is even with p=512. For **every** residue weight, if D≥392 then **c≥104**. At weight 912 this removes the entire b=4 case and requires negative sign product at b=8.

Indeed c≥80, and a nonzero linear structure of q would give D+e/4≤448 by the [support bound](upper968.md#the-remaining-rank-two).
Here D+e/4≥392+60>448. Thus the [three-direction argument](upper960.md) and [congruence](differences712.md) give c≥100. Suppose c=100. The [no-radical lemma](edge920.md#no-radical-at-small-correction-weight) applies, so every nonzero directional contraction of A is nonzero.

## A minimum derivative would concentrate the phase spectrum

Let V be the plane im Ξ. Write dᵢ for the weight of the Boolean derivative of C on the ten-bit quotient by one of the three nonzero directions in V. None can be zero by the [local implication](upper968.md#the-remaining-rank-two). In fact a zero derivative would force the derivative of q to be constant on a hyperplane for each of 512 normals, impossible for its nonzero quadratic top.

Suppose dᵢ=32, the minimum. Use z for that direction, t for a partner on V, and x for the other nine coordinates. Then

    A=R+zP+tQ,       R^[3]≠0,

by [the contraction identity](edge920.md). The derivative of C is the indicator of a five-flat. Its fifth part PR+tPQ is simple and the [shear argument](upper960.md#a-common-zero-second-difference) gives PQ=0. The forms P,Q are independent since A has no radical.

It follows that P has rank two. At rank at least six the kernel of multiplication by P on two-forms is its own span. At rank four the simplicity of PR contradicts R^[3]≠0. Both arguments are in [the two minimum directions](upper960.md#the-two-minimum-directions), and the rank-four argument for P there requires only the simplicity of PR.

Now work on all ten coordinates other than z. Put P=ab and write q=z l+f with l=ab+u up to a constant and u linear. Write B for the cubic top of f. The derivative indicator has fifth part abB. Its five independent factors can be chosen as a,b and three other coordinates y₁,y₂,y₃. Thus B modulo a,b is Y=y₁y₂y₃, and **the whole derivative indicator depends only on these five coordinates**. This follows because its support is an affine flat with those normal directions.

The fourth part of this derivative is (lf)₄ by the [integer lift](upper960.md#the-two-minimum-directions), since the divided square of ab vanishes. Reduce first modulo a,b. Then uY=0, so u modulo a,b uses only the three y coordinates. In fact this remaining linear part u₀ must vanish. To see this write

    B=Y+aS+bT+abℓ

with S,T,ℓ on the eight coordinates other than a,b. The quartic terms involving a but no b give u₀S modulo the span of Y. Hence u₀S is a multiple of Y. If u₀≠0 this forces S to vanish on the five coordinates outside y. But B restricted to the original nine x coordinates has nonzero third divided power. In particular B^[3]≠0, whereas the expansion gives B^[3]=abYST, impossible if S vanishes there.

Translate a,b and remove an affine term in q to arrange l=ab. This keeps C unchanged by simultaneous character modulation of Y₁. Now ab f equals ab times the restriction of f to a=b=1 as a Boolean product. The fourth part thus shows that this restricted quadratic part uses only y. Its cubic top is Y. So on a=b=1 the phase apart from z uses at most three coordinates up to affine terms.

In the transform of r, the half indexed by z*=1 sees only this section by summing over z. It has support at most 4·8=32, allowing the two free dual labels of a,b. Hence x'=hat r/32 has at most 1056 nonzero entries. Summing 4|x'|≤x'²+4−[x' odd] on its support gives

    128+4D+e ≤ Σ |x'| ≤ (4096+4·1056−512)/4 = 1952.

But the left side is at least 128+4·392+300=1996. Thus every dᵢ is at least 48.

## A sharper count in each class

Use F=hat C. Write Gᵢ for the 512 normals mapping under Ξ to direction i and Mᵢ for the mean of F² there. For distinct i,j,k we have 2dᵢ=Mⱼ+Mₖ. There are **no exceptional normals in these classes** in the sense of [paired directions](directions920.md#few-exceptional-normals). Indeed i_h A is nonzero for nonzero h in V and uses only covectors annihilating V by the contraction identity. Any linear divisor must annihilate V as well. Hence |F|≤12 on the three classes, and every magnitude twelve satisfies [the equality on the other two classes](upper960.md#averages-over-three-classes-of-normals).

Let uᵢ count these twelves in Gᵢ. Each gives a coefficient of magnitude dᵢ−32 for the quotient derivative indicator, since the derivative weighs sixteen on the light side. We claim uᵢ≤94.

* If dᵢ=48 the derivative is a product of three independent affine factors with a quadratic of rank four on four other coordinates, by Kasami–Tokura. Thus its transform is supported on a linear space of dimension seven. Gᵢ is an affine hyperplane in the quotient dual, missing zero. Its intersection with that support has at most 64 positions.
* Otherwise dᵢ≥56 by the same [small-weight theorem](cubicfactor.md). Indeed the two types below twice minimum have weights 64−2^(6−j) with integer j≥2 above the minimum. Parseval gives

      uᵢ ≤ dᵢ(1024−dᵢ)/(dᵢ−32)² ≤ 56·968/24² < 95.

As in [the digit calculation](digit920.md), F/4 has affine parity 1+L. If L vanishes on the radical of Ξ, at least one Gᵢ consists entirely of odd positions. On such a class Mᵢ≤16+128·94/512. If all three are odd this already contradicts dᵢ≥48. Otherwise the other two are even. Any magnitude twelve in the odd class would pair the other two classes with signed differences of magnitude eight. Each pair must then have magnitudes zero and eight, forcing dᵢ=32. Without twelves, the odd class has mean square sixteen and either even class has mean square at most 64, again a contradiction.

Finally let L be nonzero on the radical. Every class is half odd and half even. If a in Gᵢ has magnitude twelve, translation by a pairs Gⱼ with Gₖ preserving parity. The 256 even pairs each contribute 64 to the sum of squares. The odd pairs contribute 32 each plus 128 per twelve. Hence

    dᵢ = 24+(uⱼ+uₖ)/8 ≤ 47.5.

Thus there are no twelves. Each class now has mean square at most 40, also impossible. This proves c≥104 by the even congruence.

At w=912 the [exceptional-position test](edge920.md#exceptional-positions-for-w912) gives D=408 and b=4 or 8. Positive sign product forces c≤100, excluding that sign and b=4. Negative product gives c≤104, leaving only c=104 and b=8 in this branch.
