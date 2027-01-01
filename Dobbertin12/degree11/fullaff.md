# Projected slopes for the free label of rank two

This excludes rows **7, 8 and 9** of [the 21 representatives](open1024.csv), numbered starting at one. Row 9 is already covered by the [J bound](fullj.md). We use that bound and the [shared coefficient test](detthree1024.md). The new ingredients are the linear terms forced across the four classes of the affine half and a contraction in the last equality case.

## Coordinates

Use the [balanced notation](balvar8.md). Write the free labels of F as V in v and U in u, and the graph label as M in z. The residual polars in this order are 0,R,0 with R of rank two. The matrix terms are

    tuv + z(bu+cv).

Use the same convention in J with the class origin at its own zero matrix. Each function uses classes numbered a=b+2c+4t. The two origins may differ. The change of a label's residual linear term along a class direction is independent of the origin since the label is quadratic or lower. These changes are the same in F and J by the affine differences of the labels.

Write the five residual coordinates as d,e,X,Y,Z. We can take

    Q=de,     q=de+bX+cY+tZ,     T=q+z.

Indeed the three-dimensional radical of Q must pair nonsingularly with the class directions. Clear the couplings to d,e by translating them by linear functions of the class bits, then absorb the remaining class products into X,Y,Z and the affine part into z. This last shear changes neither the residual label polars nor the equality of label slope changes. Further changes of basis on d,e and additions of linear forms in d,e to X,Y,Z preserve the normalization after the same compensating translations. Thus we need only

* R=Q for type 10,
* R=dL with L any nonzero form on X,Y,Z for type 11,
* R=LK for a basis L,K of any plane of forms on X,Y,Z for type 12.

Indeed the image of R meets the image of Q in dimension two, one or zero respectively. Throughout, when used as words, these polars have their fixed squarefree quadratic lifts. A **projected slope** is the linear term on X,Y,Z after subtracting that lift. This convention ensures that adding words adds slopes even in type 12. These three coordinates have masks 1,2,4.

## Linking the classes

Let subscripts on labels now denote the projected slopes of the class restrictions. Set

    A=V₁+V₀,   B=U₂+U₀,   D=V₂+V₀+U₁+U₀.

These are common to F and J. On t=0 the inactive labels N=V+cq and W=U+bq of F have polars cQ,R+bQ. Their four projected slopes must sum to X and Y respectively, by the term bc in each. Moreover

    A=N₁+N₀,   B=W₂+W₀,   D=A+B+N₃+W₃+N₀+W₀.

The projecting convention includes no additional terms, since V has zero residual polar and U has the same residual polar on each class.

Use unscaled units for j=wt(J)/8. Put i,h for the projected slopes of V,U at class zero of J. Let λₐ now denote the projected slope of the radical bit in class a. Then

    λ₁=A+i,     λ₂=B+h,     λ₃=A+B+D+i+h,
    λ₄+λ₅+λ₆+λ₇=D.

Indeed the radical bit is bV+cU+tM+bct. The last identity is its mixed bc difference in the projected slope on t=1. The affine labels and the radical bits with c=0 have zero residual polar. The four radical bits with c=1 have polar R.

Write m(P,i) for the minimum weight of a five-bit quadratic of polar P and projected slope i, enumerating the eight remaining affine corrections. The class-zero cost is at least

    s=[m(0,i)+m(R,h)+m(R,i+h)]/4

by the size of the union of two supports. Above the baseline 56 use also the seven lower bounds m(polar,λₐ)/4, minimizing subject to the displayed identities. In all cases use j≥74 by [the weight calculation](fullj.md).

## An improvement at R=Q

Here m(Q,h) is 8 if h=0 and 16 otherwise. Put p=λ₁, r=λ₄+λ₅. With brackets denoting indicators the preceding estimates give

    j ≥ 64 + s + 4([p≠0]+[r≠0]) + 2([λ₂≠0]+[λ₃≠0]+[r+D≠0]).

For p=r=0 one can replace s by at least eight, or by twelve when s≥10, with one separate case as follows.

* If V and M vanish identically on class zero and all three radical bits on the nonzero c=0 classes vanish, the [two-shear argument](fullj.md), with u now in the role of graph bit for J alone, gives j≥75. This alternative requires A=0 and is budgeted independently.
* Otherwise a nonzero radical bit there adds four to s. A nonzero V or M at zero makes the class cost at least eight. For s≥10 and no such nonzero radical bit, i must be nonzero. The union of V and M on class zero has size at least 24 if their affine words are independent, which already gives twelve. In the dependent case use the type 10 shear argument of [the J calculation](fullj.md). The two affine labels can be arranged to vanish simultaneously on two nonzero c=0 classes. Their completed constants have different cubic parts, so at least one weighs four or more, adding two.

### If A≠0 and D=0 then j≥76

Suppose j<76. For i≠0 one has s≥10. Either a projected affine radical slope costs four or the preceding improvement gives twelve. Thus i=0. Then p=A and r=0, since two nonzero slopes would already cost eight above s≥4. Also h=0 since otherwise s=8. Exactly one of λ₂,λ₃ must be nonzero, since their sum is A and each nonzero slope costs two. Consequently just one of them equals A. These charges give at least 74.

In particular class zero must have V=M=0 and U of weight eight, as any departure there adds four. Classes 4,5 have identically zero radical bit and both 6,7 have minimum radical weights. The seven projected radical slopes therefore lie in the line of A. Modulo this line the projected slopes of the three labels form a linear map of b,c,t with zero value at class zero. Its scalar product with the class vector vanishes identically by the radical slope condition. Thus in each of two complementary coordinates the matrix of this map is alternating. Translate the three internal bits by residual linear forms to clear these matrices. Indeed the matrix term is the contraction of the internal volume by the class vector, so translation realizes precisely the three independent off-diagonal entries. The fourth part of the constant is unchanged.

Change basis on X,Y,Z to make A the first covector and retain the names Y,Z for the other coordinates. Now every label ignores Y,Z. The YZ coefficient of the constant on a class is affine in d,e and the first coordinate. Its linear part is the same in all classes since the residual cubic changes only by multiples of Q. At class zero this affine word must vanish. Otherwise it is nonzero on at least two of the six settings outside the minimum U support. Each forces a weight of at least one on its Y,Z plane and costs one unit of j, contradicting the allowance of less than two.

The resulting constant coefficient of YZ is quadratic in the class bits with nonzero polar. Its quadratic part is the product of the two independent class partners of Y,Z in Γ(q). Hence it is one on some nonzero class. There the completed constant has the same YZ coefficient. The radical bit is zero on at least four of the eight settings of the three other residual variables, since the paid minimum weights and the allowance force weight at most sixteen. This gives at least four discrepancy errors, again costing two. This proves the claim.

## Affine prices with prescribed slopes

Apply [the full-variation comparison](detthree1024.md) in units of 1/504. For each surviving choice of the residual slope L of U₁, residual polar H of U₀ (restricted to ker L when needed), and the class values of U₁ when L=0, repeat the affine test keeping the projected slopes of N,W. Here U₀ and U₁ are the mixed-coefficient corrections of that comparison, distinct from the label U. The checker tries all 64 affine corrections of each label and records its two slopes. For L=0 it tries all 64 affine corrections of the inactive mixed coefficient with polar H+U₁Q. For L≠0 it tries both assignments of values to the levels of L. On the U₁=i level, the inactive mixed coefficient has polar H+iQ restricted to ker L. All affine corrections there are allowed independently. For fixed active weight p only the least inactive count d is required, since the comparison increases with d. Then minimize the same local cost as before. The fourth pair of projected slopes is forced by the other three pairs. For each assignment add the appropriate J floor.

Finally, on t=1 the cubic part of the paired discrepancy xor δ from [the plane formula](detplane1024.md) takes the form

    cR + bcD′ + (Q+bX+cY)(L+βb+γc),

where D′ projects to D and β,γ are the b,c coefficients of b+c+U₁. Vanishing would require QL=0, so L belongs to the span of d,e. The b term then requires XL+βQ=0, forcing L=0 and β=0. The c term forces R=Q and γ=1. The bc term forces D=X. Except in this one possibility the nonzero cubic gives at least 16 ones, hence a paired cost of at least 16·126 above the matrix baseline. Use the larger of this and the previous paired cost.

## Reproduction

Run **python3 check_fullaff.py**. The [checker](check_fullaff.py) imports the earlier C++ source and replaces the two early returns on successful mixed comparisons by the test above. Its type 10 form leaves five mixed choices before the slope test. The seven forms of type 11 leave one each and the seven of type 12 leave none. No assignment survives.
