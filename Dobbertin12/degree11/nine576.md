# Ten affine classes at the degree-nine boundary

**Subsequent result.** The [new exclusions](progress576.md) raise the degree-nine lower bound to 592 and the balanced degree-eleven lower bound to 564.

After [excluding 544](nine544last.md), the first remaining weight is 576. Exactly ten affine classes of eleven-bit cubics have this weight and are nonconstant on every hyperplane. This classifies possible residue words only. Further constraints from the two Walsh halves remain to be applied.

## Models

For the first thirteen entries put

    T = zP + uQ + zuL.

Each displayed letter is an independent bit. Adjoin unused bits to reach eleven coordinates. Rows with the same class letter give one model up to affine equivalence.

| Row | P | Q | L | Class |
|---:|---|---|---|:---:|
|1|ab|cd|1|A|
|2|ab|ab+cd|a|A|
|3|ab|ab+cd|e|B|
|4|ab|ac+bd|e|C|
|5|ab|ac+de|b|B|
|6|ab|ac+de|f|D|
|7|ab|cd+ef|g|E|
|8|ab|ac+bd+ef|0|D|
|9|ab|ac+de+fg|0|E|
|10|ab+cd|ab+bc+ad|0|F|
|11|ab+cd|bc+ae|0|G|
|12|ab+cd|ce+af|0|H|
|13|ab+cd|ab+ef|0|I|

Class J has two triples x,y and a bit u, with

    T = δ(x)+δ(y)+u(1+x·y).

## Derivation

Apply the [light hyperplane argument](nine544.md). For the disjoint-triple section the four unused bits cannot occur on the other section. Thus T=δ(x)+δ(y)+uR for a quadratic or lower R. Translate x,y independently on the second section only, removing all quadratic terms in R internal to a triple. Indeed contraction of a triple gives all three pair coefficients. Independent changes in the triples reduce the cross term to the first r matched products for 0≤r≤3. On the six coordinates the second sign sum must be 20. At each nonzero frequency the two section coefficient magnitudes sum to at most 16, since the full magnitudes are bounded by 2·576−4·224=256 and sixteen copies are present. The [checker](check_nine576.py) tries the four r and all 64 linear terms with constant chosen by the sign sum. Only J remains.

In the other case the three nonzero labels 10,01,11 carry quadratic or lower words of respective weights in the following table. We may order them freely by permuting the three labels. Their polars are P,Q,P+Q. Here a polar is identified with its exterior two-form. For a given polar, every weight below half with that rank is realized by one translation class, the sum of independent paired products. Above half take its complement. For half weight one needs a linear term outside the image of the polar. Modulo that image its value as a covector determines the translation class, as a translation in the radical can adjust the constant. The three independent translations extend affinely over the labels, preserving the zero section.

| Weights | Rows |
|---|---|
| 128,128,320 | 1 |
| 128,192,256 | 2–7 |
| 128,224,224 | 8–9 |
| 192,192,192 | 10–13 |

In row 1 the first two polar planes are disjoint since their sum has rank four. In rows 2–9 the first plane is ⟨a,b⟩. Compare it to the image of the second polar by the dimension of their intersection.

* If the plane lies inside, it is either nonsingular or isotropic for the inverse symplectic form. In a symplectic basis this gives Q=ab+cd or ac+bd for rank four, with one more independent pair for rank six. Adding the first polar decreases the rank by two in the nonsingular case, hence for rank six only the isotropic case applies.
* In intersection dimension one take a as the common covector and pair it to c, completing the second polar by unrelated pairs. The sum has the same rank as Q. For disjoint images the ranks add, possible only in rows 2–7.

For half weight in the third label, if the linear term uses a new direction take it as the next coordinate. Within the joint image the only possibilities modulo the image of the sum are a nonzero combination of a,b for Q=ab+cd, equivalent to a, or b for Q=ac+de. This gives exactly the listed choices. In every row the displayed P,Q and P+Q without the indicated correction are sums of independent paired products, as one can check directly.

In the final four rows let d be the dimension of the joint image of P,Q. With intersection dimension t, the rank of their sum is at least 8−2t, by first taking disjoint copies and identifying t pairs of covectors. Thus 4≤d≤6. Fix P=ab+cd. The checker tries every alternating Q on these d coordinates, retaining rank four for Q and P+Q and requiring joint dimension d. It identifies Q under symplectic transvections on the first four covectors and additions of any other basis covector to an outside one, all preserving P. In the binary mask encoding a,b,c,… correspond to 1,2,4,… . The four orbits have sizes 12,720,2880,5120. Their representatives give rows 10–13.

## Identifications

For row 2 replace z by z+u and b by b+u. The result is zab+u(cd+a), equivalent to row 1 by exchanging z,a. Row 3 after z is replaced by z+u becomes zab+u(cd+ze+e). Row 5 after a is replaced by a+u becomes zab+u(de+ac+c), the same up to renaming. Interchanging z,b and renaming the other letters identifies rows 6 and 8. Interchanging z,a and renaming identifies 7 and 9.

The checker verifies all weights and ten distinct absolute spectral distributions, so no further identifications are possible. All restrictions to hyperplanes are nonconstant. A constant restriction would imply that T or its complement is supported in a hyperplane. The checker verifies that every nonconstant Walsh frequency has magnitude below 1152, excluding such containment.

Run with Python 3.10 or newer and NumPy, assertions enabled.

    python3 check_nine576.py
