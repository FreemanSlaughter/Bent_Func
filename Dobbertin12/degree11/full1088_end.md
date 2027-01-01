# A determinant contradiction for the last full-variation profile

Use the [simultaneous comparison](full1088.md) with three-dimensional variation at weight 1088. This argument excludes its final row. It only needs the restrictions through the first paragraph under “Further structure of the surviving row”.

Write a=(t,c,d) for the matrix index, using each function's own class indexing. In the residual space take z₁,z₂ on the rank-two polar Q and three further coordinates U,V,W. In the surviving row the F zero class has 24 active points. We can use the normalization

    T = 1 + z₁z₂ + tU + cV + dW,

since the zero class is the exceptional class. Choose the internal basis with t carrying the sole nonzero residual polar, and use the corresponding dual basis for U,V,W. The affine parity target K is one.

## A quadratic shared between the two halves

Use the radical functions λ_F and λ_J, assigning value zero on their respective zero classes. Their sum Δ in this common indexing has total degree at most two. In fact

    λ_F = a·M(a,y) + tcd,    λ_J = a·L(a,y) + tcd,

where y denotes all five residual coordinates. The two labels M,L differ by an affine vector in the aligned class coordinates. This holds in physical coordinates by the degree bound for F+J. To align the classes we translate the three class coordinates in one map by a constant vector. This changes quadratic labels only by affine terms. The two tcd terms cancel.

At t=1 we have λ_F=T. The restriction of λ_J has weight 32 on seven bits, degree at most two and residual polar Q. By the quadratic weight formula it has rank two, so

    λ_J = (z₁ + ℓ₁(c,d))(z₂ + ℓ₂(c,d))     at t=1,

with affine ℓ₁,ℓ₂. Indeed a minimum rank-two word is the product of independent affine forms. Their residual linear parts span precisely the z₁,z₂ plane by equality of the residual polar. An invertible recombination, with constants adjusted to preserve their common one set, gives the displayed form.

Put δᵢ(c,d)=ℓᵢ(c,d)+ℓᵢ(0,0). At t=1 the coefficient of cd in Δ is the determinant of the two slopes δ₁,δ₂, namely the coefficient of cd in δ₁δ₂. Since Δ is quadratic this coefficient must be the same at t=0. The coefficients of c and d times each residual variable must also agree.

## The three required signs

At t=0 we have λ_J=0. Comparing the mixed coefficients just described, and using λ_F(0,0,0,y)=0, gives

    λ_F = cV + dW + δ₂ z₁ + δ₁ z₂ + k(c,d)     at t=0,

with k(0,0)=0. Fix (c,d) nonzero. The radical bit then has weight sixteen and the active set also has size sixteen. Write b for the size of their intersection. On the radical one set we have

    T = z₁z₂ + δ₂ z₁ + δ₁ z₂ + k
      = (z₁+δ₁)(z₂+δ₂) + k + δ₁δ₂.

Every z pair occurs four times there, so b=12 if k=1+δ₁δ₂ and b=4 otherwise. The class price above baseline is at least

    7(16−b) + 5(16−b) + 6(16−b) = 18(16−b)

because K=1. Replacing 12 by 4 thus costs an additional 144 over the 72 already charged. Only 80 units remain, forcing k=1+δ₁δ₂ at all three nonzero (c,d).

Consequently on all four settings

    k(c,d) = c+d+cd + δ₁(c,d)δ₂(c,d).

The cd coefficient is one plus the determinant from t=1. This contradicts the quadratic degree bound for Δ. Thus no three-dimensional variation remains at weight 1088.
