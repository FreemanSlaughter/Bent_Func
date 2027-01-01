# Eliminating the remaining pair (4,5) at t=1056

Continue the [joint cell bound](r10joint.md). This completes its remaining case **(i,j)=(4,5)** at t=1056. We now use the Z side only. Write f,u,v=f+u for the three quartics and m=L. Their fourth parts are Γ(Q), Γ(P) and the sum. Let a,b,c be their weights on m=0, respectively. We have wt m=480 and w=480+2a≤628, so a≤74.

The previous calculation gives a budget for

    2048a + 1536b + 1536c.

In the [checker](check_r10last.py) let a₀,b₀,c₀ be the individual Gram floors. The budget is the remainder from [the joint checker](check_r10joint.py) plus the same combination of these floors. Among the 27 normal form records, nine have negative remainder. In all remaining records b₀=40.

## The four-point fibers

Take a basis r,s of the two-dimensional radical of P and corresponding bits z,t, using y for the eight remaining coordinates. Since wt m=480 is unbalanced, m is constant on each fiber. On y it has rank eight and weight 120. Let Ω be its 136 zeros.

Write Δ for the binary sum on a four-point fiber, or equivalently the coefficient of zt. Then Δu is affine, since Γ(P) involves neither z nor t. If Δu is nonzero then b≥64. Indeed a nonconstant affine word is one at least 64 times on Ω, by the quadratic weight formula. This exceeds the budget in every remaining record with a≥a₀ and c≥c₀. Hence Δu=0.

Put d=wt(Δf on Ω). Since Δv=Δf, we have a,c≥d. If u varies along any fiber over Ω then b≥56. In fact the coefficient of z or t is a quadratic or lower word H, nonzero somewhere on Ω. It has at least 28 ones on Ω. To see this use

    2 wt(H on Ω) = wt H + wt(H+m) − 120.

The two polar ranks sum to at least eight. If either vanishes, the associated affine word cannot be zero identically, giving at least 64 ones on Ω. Otherwise the smallest lower sum of the two weights is 64+112 or 96+96 by the rank formula. Each of the 28 fibers contributes two to b.

If u is constant on every fiber over Ω, on the b/4 fibers where it equals one the words f,v have complementary values. Thus

    a+c ≥ 2d + b/2.

Indeed each fiber of odd parity contributes at least two, and each complementary fiber contributes four. In this case the cost is at least 512 max(a₀,d)+1536(2d+20+40).

## Lower bounds for d

If Q(r,s)=1, choose the remaining coordinates in the Q-orthogonal complement of r,s. Then Δf is quadratic with polar the eight-bit restriction of Q, by expanding its divided square. Both this restriction and its sum with the polar of m are nonsingular since Q and Q+P have rank ten. The weight identity above gives d≥(120+120−120)/2=60.

If Q(r,s)=0, let A,B be the independent linear coordinates given by pairing with r,s under Q. Now Δf=AB plus an affine term. Let 2h be the rank of its polar plus that of m, necessarily six or eight. If the affine term is independent of A,B in its linear part, Δf has weight 128 on eight bits. The weight identity gives d≥60 for h=3 and d≥64 for h=4. If Δf is one on three of the four (A,B) cells the same lower bounds follow immediately. The single-cell possibility is excluded below.

The checker finds eight records with Q(r,s)=1 and ten with Q(r,s)=0 among the eighteen surviving records. For each, substituting its lower bound D for d exceeds the budget both with b≥56, a≥max(a₀,D), c≥max(c₀,D) and with the constant-fiber bound. This leaves the single-cell test.

## When Δf is one on just one cell

By shifting A,B put the odd cell at 11. Let Y be the six-dimensional space cut out by vanishing A,B on the quotient by r,s. Write P′,Q′ for the induced forms on Y, obtained by taking any complement to the span of r,s in its Q-orthogonal space. The form Q′ is nonsingular. The checker verifies ranks four or six for P′.

Write nᵢⱼ for the sizes of Ω on the four cells. If P′ has rank six, the sizes are 28,36,36,36 in some order by the quadratic weights and their total 136. If P′ has rank four, they are 40,32,32,32. Indeed the two-dimensional radical of P′ pairs nonsingularly under the eight-bit polar of m with the quotient by Y. Thus the four restrictions of m give all four linear parts on that radical, and three are balanced.

On each of the three even cells, f is affine in z,t. As functions of the six remaining bits the coefficients of z and t are quadratic or lower and have polars

    R + A Q′,     S + B Q′,

for two forms R,S independent of the cell. This follows by writing the quadratic of polar Q as zA+tB plus a word independent of z,t and expanding Γ(Q). The lower cubic terms can only add fixed quadratic parts and cell-dependent affine terms. On each fiber the sum of the two coefficients and their binary difference, counted as three indicators, is two if they are not both zero and zero otherwise. This is a lower bound on the number of ones of f there.

For an alternating form R on six bits, let dₙ(R) bound below the weight of any such quadratic on a cell of size n inside Ω. Put α=rank(R)/2, β=rank(R+P′)/2. Use

    dₙ(R) = max(0, (n − 2^(5−α) − 2^(5−β))/2).

This follows by applying the same two-weight identity on six bits. When n=32 and α+β=rank(P′)/2, replace the two powers by just the larger. Indeed the common radical of the two forms is then exactly the radical of P′, by dimension and inclusion. The restriction of m has a nonzero linear part there, so at least one of the two quadratics is balanced.

Write dᵢⱼ for d with n=nᵢⱼ. Summing the three indicator bounds gives

    a ≥ n₁₁ + X(R) + Y(S) + Z(R+S),
    X(R) = d₀₀(R) + d₀₁(R) + d₁₀(R+Q′),
    Y(S) = d₀₀(S) + d₁₀(S) + d₀₁(S+Q′),
    Z(H) = d₀₀(H) + d₀₁(H+Q′) + d₁₀(H+Q′).

All 2¹⁵ six-bit alternating forms are tabulated. The checker tries all pairs still able to give less than 80 after using the separate minima of Y,Z, trying S in order of increasing Y. All give a≥80, contradicting a≤74. This completes the exclusion.

Run `python3 check_r10last.py` with the two earlier Python checks in the same directory.
