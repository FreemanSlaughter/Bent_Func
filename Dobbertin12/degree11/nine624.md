# Five cubic classes at weight 624

Let T be an eleven-bit cubic of weight 624, nonconstant on every affine hyperplane. There are exactly five affine classes. This classifies the residue T alone. All five fail the additional degree-nine phase conditions.

For the first four write T=zP+uQ+zuL. Letters are independent coordinates with unused bits free.

| Class | Minimum section | P | Q | L | Exclusion |
|---|---:|---|---|---|---|
|A|128|ab|cd+ef+gh|1|[Seven cuts](phase624.md)|
|B|128|ab|ab+cd+ef+gh|i|[Seven cuts](phase624.md)|
|C|128|ab|ac+bd+ef+gh|i|[Seven cuts](phase624.md)|
|D|192|ab+cd|ef+gh|0|[Four sections](nine624d.md)|

For E the minimum is 224. With δ the zero indicator on a triple take

    T=δ(x)+δ(y)+u[gh+(1+x₁)(1+y₁)].

The [disjoint-triples calculation](nine624e.md) and [final incidence test](last624e.md) exclude E.

## Completeness

By the [two hyperplane cuts](nine632.md) a lightest ten-bit section has weight below 256. By [Kasami–Tokura](cubicfactor.md) it has an affine factor or is the sum of disjoint triple indicators. The latter case gives E by the calculation linked above.

With a factor we have a nine-flat of zeros. Put it at z=u=0. The other three sections have degree at most two and nonzero weights, since joining a second zero section would give a zero hyperplane. Their polars are P,Q,P+Q in exterior notation and their order is arbitrary. Quadratic weights on nine bits are 256, 256±256/2ʳ for rank 2r with 1≤r≤4, and the constant weights. The [checker](check_nine624.py) uses the triangle inequalities on ranks to obtain these possibilities.

| Weights | Polar ranks |
|---|---|
|128,224,272|2,6,8|
|128,240,256|2,8,6 or 8|
|192,192,240|4,4,8|

Translate the three sections independently as in [the 608 argument](nine608.md). Their translations interpolate affinely in the labels and do not change the zero section. Away from weight 256 the polar and weight fix each section up to translation. At 256 one also specifies a nonzero linear term modulo the polar image.

In the first and last rows the rank sum is attained, so the images are disjoint and paired bases give A and D. In the middle row take P=ab. The plane of P meets the eight-space of Q in dimension two or one.

* If contained and nonsingular for the inverse form of Q, take Q=ab+cd+ef+gh. The balanced section allows L=a or i, according as the slope lies inside or outside the joint image. These yield A and B. For L=a substitute z+u for z and b+u for b, then exchange z and a.
* If contained and isotropic, take Q=ac+bd+ef+gh. The sum has rank eight on that same image, so L=i. This is C.
* In the line case take Q=ac+de+fg+hi. The sum has rank eight, leaving just L=b modulo its image. Substituting a+u for a gives zab+u(ac+de+fg+hi+c). This is B after substituting z+u for z in B and renaming coordinates.

The checker computes distinct absolute Walsh histograms for the five words. Their largest nonconstant magnitudes are 736,736,736,480,352. The minimum section weight is (1248−peak)/4. Each section therefore has both levels since no section contains more than 624 ones.
