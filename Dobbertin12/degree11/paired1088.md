# Excluding the last constant pair in F at weight 1088

The [constant comparison](const1088.md) reduces a nonzero constant matrix in F, with both matrices constant and no internal cubic, to

    F=A+w₁w₂+w₃,    J=B,     wt(B)=46

on eight index bits x and three internal bits w. We exclude this case. The key is that a nearly optimal spectrum must correlate strongly with the sign of one quadratic of rank two.

Let T have 136 active indices. Put g=(−1)^F and r=(−1)^T. The [basic inequality](allranks.md) gives the following budget in unnormalized units.

    Σ_{T=1} (324−X²) + Σ_{J=0} (256−(Z−r)²) ≤ 9472.

Indeed the initial total is at most 68·1088+15·2048. The 120·4 inactive F ones and 46·8 J ones cost 112 each. The zero of X at the original origin costs 256 separately. It is inactive with F=0, including after the affine changes of internal coordinates.

On active indices set P=(X−2g)/8 modulo two. The five possibilities for gX are 18,10,2,−6,−14. Thus

    324−X² ≥ 224P,         324−X² ≥ 192P+4(18−gX).

Consequently P has at most 42 ones.

## The coefficients of P

Use ordinary multilinear integer coefficients in w, writing X_I for the coefficient indexed by I. Modulo eight the w-dependent part of X is 4w₁w₂+4w₃. Therefore, modulo sixteen,

    X = X_∅ + 4w₁w₂ + 4w₃ + 8 Σ_{I≠∅} L_I(x) w_I.

Here L_I has binary degree at most 4−|I| by the coefficient divisibility of X at total degree d, namely divisibility by 2^(d−1). Expanding g=(−1)^A(1−2w₁w₂)(1−2w₃) gives the following coefficients of P.

| Monomial | Coefficient |
|---|---|
| w₁w₂w₃ | 1+L₁₂₃ |
| w₁w₃, w₂w₃ | L₁₃, L₂₃ |
| w₃ | R=A+1+L₃ |
| w₁w₂ | E=A+1+L₁₂ |

The affine cubic coefficient must vanish on the active set, since a nonzero affine word there has at least 64 ones. Each mixed coefficient L₁₃,L₂₃ must also vanish there. A quadratic nonzero there has at least 24 ones by the [scalar profiles](const1088.md), and each would force at least two P errors since the cubic coefficient vanishes.

Now R is the difference across w₃. Its quartic part is the divided square of T, so TR has weight at least ten by the [degree-six Gram bound](../spectral/zero.md). Each such index contributes four P errors, forcing precisely ten indices. Every index with E=1 and R=0 contributes at least two more. Thus wt(P)≥40 and wt(TE)≤11.

## Affine correction and contradiction

Let Y=Z₁₂/8 modulo two, again using integer monomial coefficients and setting w₃=0. This is integral since J has no internal dependence. It is quadratic or lower with the same polar as L₁₂, by divisibility of the order-four coefficients of X+Z by sixteen. Indeed X+Z is half a Walsh transform of a sign slice, so its degree-d integer coefficients for d<11 are divisible by 2^d.

If Y is nonzero it has weight at least 64. On at least 64−46 indices with B=0, the parity of (Z−r)/8 then has a nonzero paired coefficient. Each costs at least 192 in the second sum of the budget. But 40·224+18·192>9472. Hence Y vanishes and L₁₂ is affine.

Use the sign φ=(−1)^(1+L₁₂+w₁w₂+w₃). Its normalized Fourier absolute sum is two. Since each normalized coefficient of X has magnitude at most 1/2, we have

    Σ_x E_w[φ X] ≤ 256.

On active indices φ=(−1)^E g, and the second pointwise inequality gives Σ_{T=1}(18−gX)≤(9472−192·40)/4=448. On each inactive index four magnitudes are at most 16 and four at most 12. Therefore

    Σ_x E_w[φ X] ≥ 18(136−2·11) − 448/8 − 14·120 = 316,

a contradiction. This leaves only a zero matrix in F in the constant-matrix case.
