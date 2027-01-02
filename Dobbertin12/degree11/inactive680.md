# An inactive bound for several weights by first moments

Use the [inactive correction notation](inactive664.md). For two triples x,y, a four-bit vector z and a bit u let

    f=[x=0],    g=[y=0],    Q=z₁z₂+z₃z₄,    Z=z₁z₂z₃z₄,
    H=Σ_{i=1}^r xᵢyᵢ + affine(x,y),      D=f+g+H,
    T=f+g+u(Q+H),     B=(Y₀−2T)/4 mod 2,     b=wt(B on T=0).

**Bound.** For 1≤r≤3 we have b≥24 except at weight 680, where b≥22. The last bound is sharp for the polynomial conditions on B alone. The proof does not require a choice of odd phase.

These forms apply when the lightest hyperplane section consists of disjoint triples of weight 224, the weight w of T is eight modulo sixteen, and the mixed matrix has positive rank. Indeed the parallel sign sum 1024−2(w−224) is 16 modulo 32. By the [six-bit sum formula](nine648.md), zero or one split pair on the four extra bits would make it divisible by 32. For one pair the remaining couplings impose at most two equations on six bits, giving a multiple of four for the reduced sum. With two pairs complete the products, translate each triple on u=1 to remove internal quadratic pairs, then diagonalize the remaining mixed matrix. This gives the displayed model, with w=608+4 wt(D).

## Polynomial and parity

Write P for the seven nonzero vectors in a triple, and Z₀,Z₁ for the levels Q=0,1 of sizes ten and six. Both levels span the four-space affinely and have even cardinality and vector sum zero. Use the same binary expansion modulo eight as in [the proof at 664](inactive664.md). With A=f+g and S the sum of all products of distinct pairs of the r mixed monomials in H, this gives

    B=fg+u[A(Q+H)+QH+Z+S]+K(x,y,z)+uR(x,y,z),    deg K≤4,    deg R≤3.

Products involving an affine term of H in its second digit are absorbed in R.

Suppose b<24. On u=0 and x,y in P the inactive error equals K. If K varies there along any z direction, its derivative on the quotient has degree at most three and weight at least 24, by the [product estimate](inactive664.md#two-product-bounds). Each differing pair costs at least one. Thus

    K=k(x,y)+f a(y,z)+g d(x,z)

where a,d are affine and k is independent of z. Indeed the seven monomials of degree at most two on a triple, followed by the zero indicator, give a basis adapted to degree. The first seven restrict to a basis on P.

On u=1 the inactive part has Q=D. For each fixed x,y take the parity E of B on this level. The terms independent of z and terms affine in z contribute nothing. The parity of Z is 1+D and that of R is affine in x,y, since only terms of z-degree at least two can contribute. In particular E=D+affine.

The [six-bit check](check_inactive680.py) uses all 128 affine words at each rank. For E of weight below 24 the possible weights, with repetitions, are

| r | Weights |
|---:|---|
| 1 | 18, 22, 22 |
| 2 | 22, 22, 22 |
| 3 | 22 |

In each case both levels of E meet both sides of every nonconstant affine linear test in at least four points. Every nonzero quadratic or lower word on six bits has at least four ones on E=0, checked by evaluating the 2²²−1 nonzero words. Since the parity bound already costs at least 18, even a single nonzero cell of k on P×P, costing sixteen, is impossible. Thus absorb k into the remaining terms of K by the same basis argument.

## First moments and a fixed point

At u=0 the center x=y=0 also has T=0. Here B is affine in z, so any nonzero restriction would cost at least eight, on top of the eighteen parity errors. Hence it vanishes. In particular a and d have the same linear part in z. Write that part as J(z) and their linear parts in the other variables as U(y) and V(x). Up to constant multiples of f and g, we have

    K=(f+g)(U(y)+V(x)+J(z)),

since fV(x)=gU(y)=0. On u=1 and T=0 we can replace A=f+g by Q+H. Thus K agrees there with a word of degree at most three. Also A(Q+H)=A and QH=AH+H. The mixed monomials of H vanish on both axes, so AH=A times the affine part of H, which again has a degree-three representative. Consequently

    B=F(x,y)+Z+R′(x,y,z),     F=fg+S,     deg R′≤3.

For each coordinate i of z take the first moment Mᵢ over the corresponding cell,

    Mᵢ(x,y)=Σ_z zᵢ (1+Q(z)+D(x,y)) (F+Z+R′).

All arithmetic here is binary. The term F contributes zero. The coefficient of D in this expression is constant, since only z-degree at least three in Z+R′ can contribute. The other terms have x,y degree at most two, since they need at least one z factor in Z+R′. Thus Mᵢ=pᵢE+Pᵢ with pᵢ constant and Pᵢ quadratic or lower.

At most two cells have more errors than their parity demands, as each excess is at least two. So Pᵢ vanishes on E=0 except at most twice, forcing Pᵢ=0. Put p=(p₁,p₂,p₃,p₄). Every cell on E=1 having a single error must have it exactly at z=p. The affine word D+E therefore equals Q(p)+1 at all but at most two points of E=1. The hyperplane count forces this equality everywhere.

## The remaining error

Subtract the point indicator [z=p] from F+Z+R′. This leaves F plus a polynomial of degree at most three, because the indicator cancels Z. Its pure cubic z terms also vanish. Indeed summing its product with zᵢ over all z gives pᵢ+pᵢ=0, using the previously computed coefficient of D. This is the coefficient of the cubic missing zᵢ.

The remainder vanishes on the required level Q=D outside at most two exceptional cells. For D=0, a quadratic in z vanishing on Z₀ is zero or Q. This follows by evaluating at zero, the units, the four nonpaired doubletons and 1111. The quadratic coefficients in z are affine in x,y. Since D=0 still spans after deleting two points, their quadratic part is identically Q times some affine L(x,y). The linear coefficients in z must vanish at all nonexceptional cells, since both levels of Q span. These coefficients have degree at most two, hence vanish everywhere by the minimum distance sixteen on six bits. The remaining error on Q=D is therefore

    F + R₀(x,y) + D L,     deg R₀≤3.

This word has degree six by fg, so is nonzero. In any cell where it is one, adding back [z=p] gives an excess of at least four beyond the parity cost. This excludes wt(E)=22. If wt(E)=18 and D=1+E, the excess is at least six, using the sizes ten at E=1 and six at E=0. This too is impossible. Thus D=E has weight 18, w=680, and b≥22.

## Sharpness at 680

Take H=(1+x₁)(1+y₁), p=(1,1,0,0) and

    K=f+f y₁+g x₁,     R=Z+[z=p]+f+H.

Then the inactive error vanishes at u=0 and equals fg+[z=p] at u=1 on Q=D. The 18 parity errors increase by four in the cell x=y=0. This attains 22 and makes no assertion of compatibility with the remaining Walsh data.

Run `python3 check_inactive680.py` with NumPy 2.
