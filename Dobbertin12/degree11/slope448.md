# A sparse lift for a slope on six labels

Use the [switched coordinates](switch544.md) with v≠0 and u=448. Write s=v·y, extend it to coordinates (s,b), and let t be a nonzero linear form in b. Suppose

    F₀ = A + LQ + c(e) + ξ(e)t + M(φ(e)+t),

where φ is affine, ξ is a weight-six translate of L and the support of c is contained in the support of ξ. **This form of F₀ is impossible.** No assumption on K, H or V is needed. In particular the result covers the masks 11 and 555 for c with mask 16939 for ξ. The binary mask convention gives their supports as {0,1,3}, {0,1,3,5,9} and {0,1,3,5,9,14} respectively.

## The unadjusted lift

Since ξ+M is affine, the condition that F₀+B have degree at most two gives c+δ+Lφ of degree at most two. Therefore c has odd weight. Write p for the sum of its support and c₀ for the indicator of p. Use χ, σ, d, S and Z* from [the sparse lift argument](sparse448.md). In that argument we may now take h=0. Indeed, putting R_c=(2L−1)(1−4c), we need

    Σ_e (2L(e)−1)(c₀(e)−c(e)) ≡ 0  mod 4.

The six labels of ξ form an affine circuit. Thus p lies in ξ at weights one and five, and outside it at weight three. On ξ the sign 2L−1 agrees with the character (−1)^(L+ξ), while outside ξ it is the opposite. Consequently the product of the signs on the support of c equals 2L(p)−1 at weights one and five, and its negative at weight three. For an odd number k of signs their sum modulo four equals their product times k. This gives the congruence in all three cases. As in the sparse lift proof, zero vector sum of c+c₀ gives the congruence for every character sum. Hence the normalized spectra of the unadjusted lifts

    X₀* = χ(1−d) + σ(−1)^φ(1+χR_c),       Z* = χ(d−2σS)

match in integrality type at every frequency.

## Adding the slope

Define T=(2L−1)(1−2ξ), a signed character since L+ξ is affine. Use the lift

    X* = X₀* + σ(−1)^φ ((−1)^t−1)(1+χT).

The added term has integral normalized spectrum by expansion into characters. Modulo eight it contributes precisely 4t(M+ξ), with the sum inside taken over the binary field, since χT=−(−1)^(M+ξ). Thus X*≡X modulo eight and the joint spectral condition is preserved. For the magnitude comparison the same expression is

    X* = χ(1−d) + σ(−1)^(φ+t) [1+χ(2L−1)(1−4(c⊕ξt))].

This identity follows by splitting on t and using c=0 off ξ in the ordinary integer expression.

We have |X*|≤8 and |Z*|≤5. The [square and degree argument](sparse448.md) now requires at least 96 points where |X*|≥6. We bound their number directly.

At y=0 the even term has magnitude four. At most one value of z can reach six, giving at most sixteen points. For y≠0 the even term has magnitude at most two, with equality precisely when Q=1. The odd term reaches magnitude four only when c⊕ξt=1 and M=0. This forces ξ=1, t=1+c and s=m. For each of the six labels in ξ these last two equations cut out a 4-flat in y since t and s are independent. The nonsingular polar of Q restricts to rank at least two on this flat, so at most twelve points have Q=1. Again at most one value of z works at each point. Hence there are at most

    16 + 6·12 = 88

such points, a contradiction. This exclusion uses no enumeration.
