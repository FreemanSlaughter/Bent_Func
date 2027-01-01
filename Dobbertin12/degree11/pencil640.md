# The 23 classes with minimum 192 at weight 640

Let T be a cubic on eleven bits with weight 640 and lightest hyperplane section of weight 192. By [Kasami–Tokura](cubicfactor.md) that section contains a zero nine-flat. Conversely any zero nine-flat under the nonconstant-hyperplane condition forces the minimum to be 128 or 192. Indeed on its three other translates we have nonzero quadratic or lower words whose weights sum to 640. If all three are at least 192 then the only possibilities are (192,192,256) and (192,224,224) by the quadratic weight formula. The smaller minimum is handled [separately](small640.md).

Use T=z(ab+cd)+uQ+zuL with letters independent and ordered z,u,a,b,…,i from the low bit. Number labels by z+2u. The list uses U14 as a skipped index, as one of the initial spectral groups had minimum 128.

| Class | Q | L |
|:---|:---|:---|
|U0|ef+gh|i|
|U1|ag+ef|b|
|U2|ag+ef|h|
|U3|af+be|g|
|U4|ab+ef|a|
|U5|ab+ef|g|
|U5b|af+ce|g|
|U6|af+ce|b|
|U7|ae+bc|b|
|U8|ae+bc|f|
|U9|ab+ce|a|
|U10|ab+ce|d|
|U11|ab+ce|f|
|U11b|ab+ad+bc|e|
|U12|ad+bc|a|
|U12b|ab+cd|e|
|U13|ad+bc|e|
|U15|ab+eh+fg|0|
|U16|ah+cg+ef|0|
|U17|ag+bf+ce|0|
|U18|ag+bc+ef|0|
|U19|af+bd+ce|0|
|U19b|ab+ad+bc+ef|0|

## Exhaustion and equivalence

Let P,Q also denote the polars on labels 1,2, so label 3 has polar P+Q. The nonzero labels can be permuted, and translations on their three fibers can be chosen independently by affine interpolation. Thus fix P=ab+cd. For rank r=4 or 6 of Q let S be the intersection of the polar images, s its dimension and d=4+r−s. For r=6 the sum has rank six, forcing s≥2 since identifying the two copies of S in the direct sum lowers rank by at most 2s.

Choose S in the first four covectors as the first s axes, or a,c when s=2 and the inverse form on S is zero. This covers subspaces by the symplectic basis theorem. Use fresh axes for the other r−s dimensions of the Q image. Enumerate nonsingular alternating forms on these r axes. Keep one for each restriction of the inverse to S, since equal restrictions give an isometry fixing S pointwise by Witt extension. It extends by identity on the P image.

At weight other than 256, the polar determines the word up to translation. At 256 enumerate all slopes relative to P+Q modulo the image of its polar on the d axes, together with one fresh covector for any slope outside. Check balance directly since a homogeneous expression can already be balanced. The constant can be flipped by a translation in the radical. These choices give 157 words. Of them 15 have smaller minimum, detected by the largest nonconstant absolute Walsh coefficient, equal to 1280 less four times that minimum.

Run **python3 check_pencil640.py** with NumPy 2. The [checker](check_pencil640.py) verifies a match for each remaining word to the table by isometries of inverse forms agreeing on S. For r=6 it suffices to find the isometry on the P image and check its restriction on S for the second inverse. For r=4 the code extends the map explicitly to the joint space and compares the slope on the balanced label modulo the image of its polar. It adds the linear terms obtained from products under substitution. A fresh covector can absorb any difference inside the joint space.

## Separation

The absolute Walsh and autocorrelation histograms separate all but U5 versus U5b and U19 versus U19b. In those four models the zero nine-flat is unique. The checker sums the four signed Walsh coefficients on each candidate dual plane and requires 2048. A plane with a missing coefficient away from zero cannot qualify since 768+2·512<2048. Thus the unordered three polars with their label weights are intrinsic. In U5 the two rank-four inverses restrict with rank two to their common plane, in U5b with rank zero. In U19 the two rank-six inverses restrict with rank two to the rank-four image, in U19b with rank four. This proves inequivalence.
