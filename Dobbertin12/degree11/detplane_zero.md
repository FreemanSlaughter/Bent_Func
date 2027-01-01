# Two-dimensional variation at 1088 when both matrices reach zero

Continue the [coupled comparison](detplane1088.md). This excludes the remaining rows where J reaches zero. Number the classes 0,1,2,3 with x the low bit and y the high bit. Here a=0, b=Q and the third polar is p. Use the following commands after compiling the first checker.

    /tmp/detplane < /tmp/detplane.rows > /tmp/detplane.first
    g++ -std=c++17 -O3 -march=native check_detplane_zero.cpp -o /tmp/dz
    /tmp/dz < /tmp/detplane.first | python3 check_detplane_zero.py

## A seven-flat comparison

On F classes 2 and 3 use the [paired argument](planeoff1088.md) on u,w at v=0,1. Its two parity words have the same fourth part

    Γ(S)+M₁ M₃+S R,    S=Q+xU,

where products here use the quadratic parts. R is the polar of H, the sum of M₁,M₃ and the coefficient of uw in X at v=0 with four added and divided by eight modulo two. This is the paired formula applied after fixing y=1. If that top is nonzero the two classes together pay at least 112 beyond their matrix baseline, replacing their F prices. If the top is Γ(S), increase this to 224 by two six-bit sections per word. The top is nonzero when p=0 or p=z₁z₃ (integer 2), since the product is divisible by x and its product with S is zero, whereas SΓ(S) is nonzero.

The restrictions of L₁ on J give three cases.

* L₁ vanishes on both 0 and 1.
* L₁ vanishes on 0 only.
* L₁ does not vanish on 0.

In the first case clear L₁ by the shear used for 021111. Then M₁ is affine globally, so the 112 bound always applies, by the odd sum of coefficients on whole pairs. These shears are common changes in the internal coordinates and preserve the parity target, which is determined by the sum of P over the internal bits.

The [next checker](check_detplane_zero.cpp) retains the first comparison's slope differences and uses eight class-constant K assignments (there was no surviving varying K). It applies the two bounds for classes 2,3, using in the second one J radical prices 168 plus 56 for a slope nonzero on U,V. The only remaining case is the first, M₁ has zero residual slope and p is 0, z₁z₂ or z₁U (integers 0,1,8).

For a word whose residual polar is 0 or Q call the coefficients of U,V its **radical slope**, a number from 0 through 3. The second pass retains m,l the radical slopes of M₂,L₂ on their zero classes, and u,v those of the F radical bits in classes 2,3. The corresponding J slopes must be j=u+m+l and h=v+m+l (binary addition). Enumerate the possibilities, minimizing the two zero prices over labels with these slopes. Minimize the class prices with these same restrictions, using also the 112 bound. The output consists of 91 lines, with p,c,K,0,m,l,u,v,j,h, price and allowance.

## A parity transfer

On J classes 0,1 put Y equal to the coefficient of uw at v=0 in Z divided by eight modulo two, and use Y′ at v=1. They are defined since that pair coefficient vanishes in J. By [order-four divisibility](off1088.md#coupling-with-the-odd-half), Y is quadratic or lower and Y+Y′ is constant within each class. Its two values differ by one if K is identically one, by the parity formula with a=(x,y,0). Also H has the polar of Y+L₃ on this seven-flat, since M₁ is affine, corresponding labels differ by affine terms, and taking parallel halves preserves second derivatives. On any fixed v slice where J vanishes for all u,w a nonzero Y or Y′ respectively costs six extra.

When H is affine, both paired words on F have fourth part Γ(S). Besides the total price 224, we can use the sum of the two individual F prices each raised to at least 56. Indeed if λ differs from T this difference is affine and already costs at least 160. If λ=T and K=0 throughout the class we pay at least 192. Otherwise the two words coincide there, each has top C, and their four or more ones cost at least fourteen each.

## The nine tests with p nonzero

Here l=0 and j,h are 2,3. The zero-class J union has size at least 28 or 32 for p=1 or 8. Suppose K is one throughout. The allowance is at most 72 or 16 respectively. On class zero Y=Y′, since a difference would require a charge of at least six per uncovered point of the zero-label set (constant errors there cost 28). Thus on class 1 we have Y+Y′=1. At v=L₃ the J slice is identically zero off the paired constant discrepancies. Hence Y+L₃ vanishes there as a function on the whole class, since a nonzero quadratic or lower would cost at least 16·6 for p=1 or at least (16−4)·6 for p=8, allowing the four discrepancies already priced in the latter case. This makes Y+L₃ affine on the seven-flat. At class zero a nonzero affine value costs twelve on each zero-label point in its support, with errors costing more. The [final checker](check_detplane_zero.py) tries the 127 nonzero affine words and all third labels at the given union bound. It uses Q for L₂, possible by translation as the other biased sign costs too much. Thus Y+L₃ vanishes on both classes. H is affine, and the price 224 suffices.

Otherwise p=1 and nothing is left. The paired discrepancy in J class 1 must vanish identically, so B=L₂L₃ there. On classes 2 and 3 the constant B must vanish on the zeros of the respective radical bits. Write

    B=B⁰(z)+U A(z)+V D(z)+UV E(z)

on each class. The tops of A,D are quadratic, changing only by multiples of Q between classes. E is affine with a common slope. On class 1 this slope vanishes by B=L₂L₃ and the two residual polars Q,p. Let τ(R) denote the coefficient of C in QR. Thus τ(Q)=0. For class 2 its radical slope is 2, so substituting V=Q+affine and U=0 gives τ(D)=1 from the fourth part. Substituting U=1 as well and subtracting gives A equal to E times Q at second order, hence τ(A)=0. On class 3 the radical slope is 3, so substituting V=U+Q+affine similarly gives τ(A+D)=0. The three requirements contradict one another.

## The 82 tests with p=0

In class zero L₃ vanishes. A nonzero affine L₃ would increase the union price by at least 224 when l=0, or at least 168 otherwise by the two other projections. The allowances in these groups are at most 184 and 128 respectively. For l=0, L₂ has minimum weight 24 since weight 40 costs 224 more. Shear v by an affine residual word to clear L₃ on class 1. This leaves L₁ clear, and L₃ is now affine on the entire eight-space because it vanishes at y=0. Consequently H has the polar of Y.

Let a,b,d,e now count the errors of B on class 0 outside L₂, on all of 1, and on classes 2,3 outside their respective radical bits. The extra J cost beyond the first comparison is at least

    14(2a+b+d+e−4).

If Y is nonaffine, augment this by at least the minimum of the following expressions, where brackets with subscript + denote positive part and α is four if l=0 and zero otherwise.

    12[α−a]₊ + 6[16−b]₊,      6[24−b]₊,      12[8−a]₊.

Indeed Y=Y′ on 0 as before. If its residual polar has rank two, Y has at least sixteen ones on 1 and for l=0 at least four outside L₂ on 0 by the weights of Y,Y+L₂. At higher rank use the second bound on 1. With residual polar zero one class must have nonconstant affine restriction. On 0 this has at least eight ones outside L₂ by quadratic weights. These comparisons are increasing functions of the four error counts. When Y is affine instead use the stronger F bounds above.

Here are the lower bounds on the counts in the last checker. Use the same decomposition of B as in the nine tests. If E has nonzero slope, b≥8 by odd parity on the eight core settings where E is one. For any of the other classes with radical slope zero, there are at least four such settings off a minimum Q label. A nonminimum label on 2 or 3 costs an extra 112, so the same lower estimate can be used. For nonzero radical slope, the difference along the nonzero radical direction preserving the bit, restricted to its zeros, has cubic top equal to Q times the slope of E. This is nonzero on the four-bit core and supplies at least two errors.

Otherwise the four values of E are constants with odd sum by the xyUV coefficient. Try all 64 quadratic parts of each of A,D on class zero, adding xQ and yQ respectively elsewhere. If E=1 on class 1 count sixteen, and if zero use at least four and twice the minimum weight for either A or D by internal differences. With radical slope zero on another class use ten when E=1, otherwise twice the analogous minima on the zeros of a minimum Q word. Translation allows the homogeneous Q, and again the weight-40 alternative is covered by its extra price. With radical slope 1,2,3 substitute respectively U=Q+affine, V=Q+affine or U=V+Q+affine. The difference in the free radical coordinate has quadratic part D, A or A+D, plus E times Q. Its minimum weight bounds the count below. Also each of the two sections has fourth coefficient 1+τ(R), for R=A,D,A respectively. If nonzero count at least two errors. All 82 possibilities exceed the allowance, finishing J reaching zero.
