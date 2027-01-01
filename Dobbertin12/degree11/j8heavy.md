# Balanced varying rank eight at 560 with large V and D=P

In the [rank-eight model](rank8_560.md), suppose wt V≥192, wt P≥216 and U=D+P=0. Use L=σ₂(x), Q=y₁y₂, b=1+σ₃(x)+σ₄(x), T=q+z with q=L+Q+η and Δ_z F=L+φ. Here η is affine on x,y and φ is affine on x. Put W=V₀+V₁. Writing η+φ=L(x)+L(x+h)+s+β(y), with s constant and β linear, the two core formulas give

    P=D=b(x+h)+Lβ+Qφ    modulo quadratics,
    W=Qφ                modulo quadratics.

Indeed F₀=b+LQ modulo quadratics and D=F₀+q(L+φ). Compare with P=b+L(η+φ)+W modulo quadratics. The cubic part of b(x+h)+b(x) equals that of L(x)(L(x)+L(x+h)), as follows by contracting the divided square of the polar of L.

In fact wt P≥252. By the [fixed cubic table](quartic8.md) every y section is either b(x+h) or has weight at least 66. If the four sections all have weight at least 66, this suffices. Otherwise compare each with a minimum section. The difference is affine in x or is L plus an affine word. In the latter case two sections have this form and weigh at least 94 each. If all differences are affine, at least one is nonzero since wt P≥216. That section weighs at least 114 and the other three contribute at least 138. These two bounds use the absolute Walsh maxima of the signs of b+L and b, respectively 68 and 28 with the zero frequency omitted for b only. Translating x just adjusts the affine part.

The [integer checker](check_j8heavy.py) uses [the common inequalities](j8base.py) to verify

* wt V≤249,
* if W=0 then wt P≤242,
* if wt W=128 and wt P≥252 then wt(W on L=0)≤59.

Choose one coordinate of x whose affine span with the constants contains φ. On the remaining seven coordinates each of the eight sections of W has the same quadratic part. If nonzero, each section contributes at least 32, impossible since wt W≤wt V≤249. If it vanishes, the remaining linear coefficients are affine in the three fixed coordinates. Any nonzero coefficient then forces at least four sections of weight 64. Thus W depends only on those three coordinates, and the bounds leave just one occupied triple. In particular wt W=128 and W is supported at one y over an x hyperplane. Since L is bent with 136 zeros, any hyperplane contains at least (136−8)/2=64 of them. This contradicts the last bound.
