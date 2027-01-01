# Nine affine classes at weight 608

Let T be a cubic on eleven bits of weight 608 that is nonconstant on every affine hyperplane. This is the [degree-nine residue problem](progress592.md) before imposing phase compatibility. There are **exactly nine affine classes**. All fail compatibility, by [the first five exclusions](phase608.md), [the two middle exclusions](nine608fg.md) and [the last two exclusions](nine608hi.md).

## Representatives

Write T=zP+uQ+zuL. Use independent bits for all letters, with any unused bits free. Rows 1,3,4,6,7,10,11 give the representatives A through G.

| Row | P | Q | L | Class |
|---:|---|---|---|:---:|
|1|ab|cd+ef|1|A|
|2|ab|ab+cd+ef|a|A|
|3|ab|ab+cd+ef|g|B|
|4|ab|ac+bd+ef|g|C|
|5|ab|ac+de+fg|b|B|
|6|ab|ac+de+fg|h|D|
|7|ab|cd+ef+gh|i|E|
|8|ab|ac+bd+ef+gh|0|D|
|9|ab|ac+de+fg+hi|0|E|
|10|ab+cd|be+af|0|F|
|11|ab+cd|ef+ag|0|G|

For H,I use triples x,y, the zero indicator δ on a triple and ε=0,1 respectively. Put

    T=δ(x)+δ(y)+u[z(1+x₁+y₁)+ε(1+x₂)(1+y₂)].

## Completeness

By [the two hyperplane cuts](nine632.md) a lightest ten-bit section has weight less than 256. By [Kasami–Tokura](cubicfactor.md) it either has an affine linear factor or is the sum of two disjoint triple indicators of total weight 224. The [disjoint-triples analysis](nine608hi.md) gives H and I in the second case.

In the first case T vanishes on a nine-flat. Label its translates by z,u, with zero the inactive label. The other three restrictions are quadratic or lower since the cubic part on the common direction is zero. They are nonzero since T is nonconstant on every hyperplane. Their polars are P,Q,P+Q in exterior notation. Permute the three labels freely. The quadratic weight formula and the rank triangle inequalities give the following possibilities.

| Ordered weights | Corresponding ranks | Rows |
|---|---|---|
|128,192,288|2,4,6|1|
|128,224,256|2,6,4 or 6 or 8|2–7|
|128,240,240|2,8,8|8–9|
|192,192,224|4,4,6|10–11|

As in [the 576 classification](nine576.md), translate the three sections independently by a vector affine in the labels. For a specified polar a weight different from 256 determines the word up to translation. At weight 256 specify also a nonzero linear part modulo the polar image.

In the first nine rows P=ab. For Q of rank four the images must be disjoint, and the last section is the complement of the paired sum. For rank six the plane of P can be contained in the image of Q, meet it in a line, or be disjoint. In the contained case the inverse symplectic form on that plane is either nonsingular or zero. Take the paired bases displayed in rows 2–4. In the line case pair the common covector a with c as in rows 5–6. The disjoint case is row 7. For the last section a linear term outside the joint image can always be taken as a fresh letter. Inside that image and modulo the image of P+Q it can only be a nonzero covector on the plane in row 2, equivalent to a, or the class of b in row 5. For Q of rank eight the sum must retain rank eight, leaving the contained isotropic and line cases in rows 8–9.

For two rank-four polars with sum of rank six their images meet in a plane or a line, by the dimension of their sum. For a line, symplectic bases through the common covector give row 11. For a plane, take the direct sum of the two four-dimensional images with their nonsingular bivectors. Passing to the joint image quotients by the diagonal copy of the common plane. The quotient bivector is nonsingular precisely when the inverse alternating form restricts nonsingularly to this diagonal plane. Indeed the radical of the projected form corresponds to the intersection of the kernel plane with its orthogonal complement. Its restriction is the sum of the two inverse restrictions, so exactly one is nonsingular. Interchanging the labels if necessary gives row 10. The displayed sums on the third label have the desired weights.

## Identifications and separation

In row 2 substitute z+u for z and b+u for b to get zab+u(cd+ef+a), equivalent to row 1 by swapping z,a. Substituting z+u for z in row 3 gives zab+u(cd+ef+zg+g). Substituting a+u for a in row 5 gives zab+u(ac+de+fg+c), the same up to renaming. Interchanging z,b in row 6 and z,a in row 7, then renaming, gives rows 8 and 9 respectively.

Run **python3 check_nine608.py** with NumPy. The [checker](check_nine608.py) finds distinct absolute Walsh histograms for all nine representatives. For the nonconstant frequencies the respective maxima in the three groups are 704,448,320, giving minimum hyperplane intersections 128,192,224 by the identity max |W|=2 wt T−4 min wt(section). All nine meet the required hyperplane condition.
