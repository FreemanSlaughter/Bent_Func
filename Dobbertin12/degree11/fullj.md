# The weight of J under full matrix variation

Use the [full-variation comparison](detthree1024.md) for weight 1024 at polar rank eight. Let j=wt(J)/8 and number the rows of [the earlier list](open1024.csv) from 1 through 21, omitting the header. The following bounds exclude **all four representatives of residual rank four**. At residual rank two they exclude rows 1, 4, 5, 6 and 9.

| Residual rank | Dimension of the residual label polars | Rank of the nonzero polar if unique | Lower bound on j |
| --- | --- | --- | --- |
| 4 | 1 | 2 | 74 |
| 2 | 0 | — | 76 |
| 2 | 1 | 2 | 74, 74, 75 for types 10, 11, 12 respectively |
| 2 | 1 | 4 | 76 |

## A change of basis for J alone

The bound concerns the weight of J, so we may change the basis of all three internal coordinates, including the graph bit. This need not preserve the graph convention used in the separate estimates for F. Class coordinates transform dually, since the alternating matrices on three bits are identified with their radical vectors via contraction with a volume form. The resulting changes to the linear internal labels are affine in the class variables. In particular, the span of the residual polars is unchanged.

Put the class origin at the zero matrix in J. In class coordinates a=(b,c,t), residual variables y on five bits and internal coordinates u,v,z, write

    J = tuv + z(bu+cv) + Lᵤu + Lᵥv + Mz + B.

The labels have degree at most two and B has fourth part Γ(q), the divided square of the nonsingular index polar on eight bits. Let Q be the restriction of that polar to y. At class zero, a nonzero label vector contributes one half, and a wrong constant with zero label contributes one. At each other class the price is

    8 + wt(λ)/4 + wt(D on λ=0)/2,

where λ=cLᵤ+bLᵥ+tM+bct is the radical bit and D the completed constant for a choice of paired variables. The seven nonzero matrices thus contribute a baseline 56. These formulas follow by counting the values on the internal cube.

## One nonzero polar

Choose the basis so only M has nonzero residual polar S. Let m be 8 or 12 according as S has rank two or four. Class zero contributes at least m/2, increasing to at least eight if Lᵤ or Lᵥ is nonzero there. Each t=1 class pays at least m/4 above its baseline. On the three nonzero t=0 classes, λ is affine, so a nonzero λ costs at least four above baseline. When Q has rank four and λ vanishes, each of those classes still costs at least one extra. Indeed the paired labels can be chosen to include an affine label, leaving Γ(Q) as the nonzero fourth part of D. Thus the five-bit weight of D is at least two.

At rank four all the incoming rows have m=8. We already have 56+4+8+3=71. A nonzero affine label Lᵤ or Lᵥ on class zero adds at least four, and a nonzero λ on a t=0 class adds at least three. At rank two we have 56+3m/2, which likewise reaches the stated bound if either departure occurs.

In the remaining case Lᵤ=Lᵥ=0 on class zero and λ vanishes on the whole t=0 half. By the [two-bit shear](mv8.md) we may kill the two labels throughout this half by translating z by an affine word. Explicitly, on each nonzero (b,c) the two labels are a multiple of (b,c), all three multipliers have the same residual slope by affinity of the slopes and their vanishing at zero, and the three constants interpolate affinely. Now translate v and u by affine extensions of the two labels on t=1. This clears both on the paired half without changing the zero labels on t=0. All the shears preserve the fourth part of B, since every added term has degree at most three.

On t=0 the z=0 slice contributes wt(B on t=0)/2 above the matrix baselines. On z=1 the nonzero matrices supply those baselines by balance in u,v. The seven-bit polar on t=0 has rank six, so B has weight at least sixteen there by splitting into two six-spaces of full rank and applying the [six-bit bound](allranks.md). Hence the extra cost on t=0 is at least eight.

On t=1 we have λ=M+bc and D=B. For m=12 the four radical minima already give twelve additional units. For m=8 the quadratic λ on seven bits has positive polar rank. Unless it has minimum weight 32, it weighs at least 48 and again gives twelve units. At minimum its support is an affine five-flat. Each of the three hyperplanes avoiding that flat retains index rank at least four, so the restriction of B has nonzero fourth part and weighs at least four. Each point off the flat is counted twice. Thus there are at least six errors at λ=0, giving at least 8+3=11 extra. In both cases the combined bound exceeds or meets the required floor.

## Sharpening the rank-two estimate for types 11 and 12

Keep residual rank two and S of rank two, with S unequal to Q. The type gives the half-ranks of S and S+Q. The case settled by the two shears already gives 75. Otherwise the bound 72 has charged only two above baseline on each t=1 class.

On those four classes D=B+LᵤLᵥ and both labels are affine in y. Consequently D has residual cubic part f+Qℓₐ, where a ranges over t=1, f is the residual cubic at class zero and ℓₐ is the linear form supplied by the class-to-residual coupling of q. Its restriction to the radical of Q varies injectively with a by nonsingularity. These four cubic parts therefore form a translate of a two-space of multiples of Q.

The cubic spaces of multiples of S and of Q meet in dimension one at type 11 and in dimension zero at type 12. Indeed both two-forms are products of independent linear forms, and their two factor planes meet in dimension one or zero, respectively. A common multiple is divisible by every factor in a basis of the sum of these planes. At least two of the four cubic parts thus fail to be multiples of S at type 11, and at least three at type 12.

Each failure gives one additional unit. A nonminimum radical bit weighs at least sixteen, which suffices. At the minimum its support is a three-flat defined by two affine equations whose normals span the factor plane of S. If the cubic part restricted to both avoiding hyperplanes vanished it would be divisible by both normals, a contradiction. Some avoiding four-flat therefore has at least two errors. This proves the improved bounds 74 and 75.

## Sharpening for type 10

Here S=Q. Suppose j<74. Again the two-shear case is impossible. If either affine label at class zero is nonzero, the zero-class cost is at least eight, and all three nonzero classes in t=0 must have zero radical bit. Also the two zero-class affine labels span at most one dimension, since two independent affine words have union of size at least 24. Choose the u,v basis so Lᵤ vanishes at zero. It vanishes also on (b,c)=(0,1) by the radical condition. Thus on t=0 it is b times an affine word. Clear it by translating z by this affine word. On b=1 both labels now vanish, so both completed constants there are B. Their cubic parts differ by a nonzero multiple of Q by nonsingularity as above. One class therefore has at least four errors, adding two units to 72.

Otherwise there is exactly one nonzero radical bit on t=0. Choose it at (b,c)=(1,0). It is nonconstant affine and all four radical bits at t=1 are minimum, as any larger weight adds two. Their residual slopes thus lie in the factor plane of Q. Summing all eight radical slopes gives zero since the slope is quadratic or lower in the class bits. The exceptional affine slope also lies in that plane. Clear Lᵤ as above. Then Lᵥ vanishes at (0,0) and (1,1), so its slope at (0,1) is the exceptional slope. At (1,1) and (0,1) the completed constants are B and B+LᵥM. Since this slope multiplies Q to zero, the correction has degree at most two. Again one of the two cubic parts must be nonzero and gives the missing two units.

## No nonzero polar at residual rank two

All labels are affine in y on each class. Let f be the residual cubic of B at class zero. On class a the cubic is f+Qℓₐ where ℓₐ is linear in a and its restriction to the three-dimensional radical of Q runs through the full dual. This follows from the coefficient with one class variable in Γ(q) and nonsingularity of q. Consequently at most one of the eight cubics vanishes. The same cubics occur in the completed constants since both paired labels are affine. A nonzero cubic on five bits forces at least four ones.

A nonzero label vector on class zero gives j≥56+8+6·2=76, since each nonzero class with nonzero cubic costs at least two even if λ is nonzero. Hence assume zero class labels vanish. If λ vanishes identically, the [alternating-slope argument](mv8.md) yields j≥56+46/2. Otherwise λ is a nonzero cubic or lower word on eight bits, hence has weight at least 32. Write k for the number of nonzero classes with nonzero λ. They cost at least max(8,4k) above baseline. If f is nonzero we also have four units on class zero and at least 2(6−k) on the rest, giving 76 or more. If f=0 the other classes supply 2(7−k). This suffices unless k=2.

For k=2 take a linear form t on the class coordinates with value one at both exceptional classes. Change internal coordinates accordingly. Then λ vanishes on t=0 and the class-zero labels still vanish, as the matrix there is zero. The two-bit shear from above applies, giving eight units on t=0 in place of six. This proves j≥76.

## Finite comparison

Run `python3 check_fullj.py` from this directory. The [checker](check_fullj.py) uses the previous C++ functions verbatim, replacing only their driver. For each applicable row it tries all the same polar orbits and every required relabeling with the indicated floor inserted before the joint test. A zero in the final column means at least one required ordering is impossible for all actual polar triples. The surviving rows only pass these necessary conditions.
