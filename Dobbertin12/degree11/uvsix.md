# Weight 1024, varying uv on a plane with six residual coordinates

Use the [balanced comparison](balvar8.md). We reduce d=2 when the uv coefficient varies. For residual polar rank six the finite check leaves fourteen rows, all excluded below. For residual rank four we retain 313 numerical rows. These are necessary conditions only. Number the labels in v,u,z order as before. On each six-dimensional matrix class let P,R,S be the polar forms of those three labels and let Q denote the restricted polar of q. Write C₃ for its divided square. The two offsets j',k are zero or two. On each F class the matrix terms are

    t uv + z(bu+cv),      c=k/2,

with independent class bits t,b. The J classes have the analogous form with the same linear parts and possibly different offsets.

## Simultaneous enumeration

Run [check_uvsix.cpp](check_uvsix.cpp) next to check_balvar8.cpp.

    g++ -O3 -std=c++17 check_uvsix.cpp -o uvsix
    ./uvsix
    ./uvsix 4

First retain the 1427 or 5939 assignments from the old screen for residual rank six or four respectively. Enumerate triples P,R,S on six bits giving the required seven rank pairs. The program loops over all 32768 choices of S and reduces the first two forms under transformations preserving Q. It finds the orbits of P under nine coordinate substitutions. For rank six these are the symplectic transvections in the six coordinate directions and the directions encoded by 5,20,21. For rank four use the first four transvections and mask 5, add the first paired coordinate to either extra bit, swap the two extra bits, or add the first extra bit to the second. Within each orbit keep a transformation f from the representative to each point and its inverse b. For a generator g taking point x to point y, the composition b_y g f_x fixes the representative. The program checks this directly and reduces R using at most 28 such transformations. Any subset suffices. No reduction of S is required.

Two-forms use fifteen bits for the coordinate pairs in increasing mask order. The product function gives a quartic in the complementary pair coordinates, so its pairing with a two-form is just the parity of the common set bits. For a quartic top D let w(D) be zero for zero top and otherwise two plus the rank of this complementary matrix, by the [Gram argument](../spectral/zero.md).

For J use at least the old price. On a zero class count at least w(C₃) by the quartic bound and at least the sum of the seven minimum scalar weights divided by eight. On a nonzero class the radical polar L is given by its matrix mask. The paired discrepancy has top D=C₃+PR if t'=1. At t'=0 with nonzero matrix it has top C₃+RS for b'=1 or C₃+PS otherwise. Add to the baseline 16 one quarter of the scalar minimum for L. When L=0 add w(D)/2, since a nonzero affine radical label already costs eight. Otherwise if LD is nonzero add 1/2 because multiplying the discrepancy by the complement of the radical bit then gives an odd weight.

For F put

    V_b=(P+cQ)(R+bQ),     D_b=C₃+QS+V_b.

On t=0 the active parity coefficient on uv has top V_b, adding 3w(V_b)/14 to the previous price. On t=1 the inactive discrepancy and active parity coefficient both have top D_b, as in [the varying line](uvline.md). Write m for the sum of w(D_b) for b=0,1. Thus their price above the paired baseline is at least m/2 and the old paired frequency estimate gains 3m/14. A further alternative is one quarter the smaller quadratic minimum for P and P+Q. Indeed the sum of these two discrepancy functions on t=1 has degree at most two on each class. Its polar changes across b by P up to addition of Q. Set U=(X_{uv}+4t)/8 modulo two. This follows by expanding the sum as

    λ + M_u + M_v + (q+1)(b+c) + U(x,q+1),

where λ=M_z+bM_v+cM_u+bc and U is quadratic or lower. The only extra possible polar difference from the substitution into U is Q times the change of its z slope. Taking the xor over b thus gives the bound by the triangle inequality.

For each rank assignment minimize the combined price over actual triples. The surviving 14 or 313 rows report the two offsets, prices for J and F scaled by 504, then the seven pairs.

## Further tests in rank six

All fourteen printed rows for rank six have J offset zero. The first row, with no residual label polar, has allowance below two. On class zero a nonzero affine component costs sixteen instead of eight. On any other class a nonzero affine radical label costs eight instead of four. Thus all these labels vanish. The [two-bit shear](mv8.md) clears the two labels on the paired side of the common factor of the matrix generators. The J price is then at least 48+46/2+8/2=75 by the global quartic bound with an additional half charge on the zero class.

Eight rows have one independent polar of rank two. For these the J price on class zero is at least eleven. A nonminimum or additional affine label costs at least sixteen. Otherwise the support is a four-flat. The three avoiding hyperplanes give at least two constant errors each by rank four of Q on them, with multiplicity two. On each of the three nonzero classes a zero radical polar costs at least four above baseline since the paired polars have exterior product zero. A nonzero radical polar costs at least 5.5. Indeed a nonminimum costs eight. For a minimum the paired discrepancy still has top C₃ so contributes three errors off the radical support, each costing one half. Two radical polars are nonzero. Hence j≥11+48+4+2·5.5=74. All these rows fail except possibly the one with F price 18672/504.

That row and the row priced 17136/504 with the first three pairs all 03 have the same simple F refinement. On each affine class t=0 the inactive label vector N on u,v has the form (b,1)q plus an affine vector. The affine price printed is fourteen, the sum of the two inactive union bounds from 36 common zeros per class, since the frequency terms there vanish. If a label vector is not a single minimum scalar times (b,1), the loss of at least eight common zeros adds two, sufficient in both rows. Otherwise on each class at least one inactive constant error occurs. Indeed D=A+qM_z multiplied by the complement of that scalar has full degree-six coefficient since Q(C₃+QS)=QC₃. This adds one in total, enough at 18672/504.

At 17136/504 the paired price printed is sixteen plus four, and the allowance above j+f is below two. The affine parity coefficient on uv must vanish on both classes. It has degree at most three, since the active labels there are also multiples of a single quadratic. Hence a nonzero coefficient would add at least 3·8/14 besides the additional one. It follows that U(x,q+1) on either affine class has polar zero or Q, since the product of the active labels has such a polar. The same holds on the paired classes. Indeed the affine z coefficient of U must be constant on each residual direction since multiplication by Q on linear forms is injective, and the quadratic part at fixed z is common to all four classes. The displayed sum of discrepancies on each paired class therefore has polar S or S+Q, with S of type 21. Its weight is at least sixteen on each. Thus the paired price beyond sixteen is at least eight, a contradiction.

The analogous row with all first three pairs 03 and F price 17192/504 has k=0. The allowance is below 3·8/14, so again the affine parity coefficients must vanish. To check this without any new assumption, the active labels are affine plus (b,0)q, so their product has degree at most three. On b=0 the active labels are both affine. If nonconstant, the inactive price is at least eight instead of the printed separate price 512/72. On b=1 an additional independent affine component costs at least four more than the printed seven. Thus on b=1 there is no such component, since on b=0 the bound 512/72 applies independently by testing the sign of M_z. Consequently the active labels on b=1 are multiples of one scalar of polar Q. The same argument for U and the paired price excludes this row.

Three rows require additional arguments, with printed J,F prices (36288,19944), (39312,16688), and (38304,17136) where the latter has list 03,30,30,12,12,21,21.

## Completion for residual rank six

All prices in this part are divided by 504, so the ceiling is 3128/28. The order of the labels is v,u,z. We use only the classwise prices, so no equality assumption on the optimizing choices of forms is needed.

**First row, with J price 72.** Here c=1, P=S=0 and R has type 21. The zero class of J costs at least 12. The other three radical polars are zero and all three paired discrepancies retain C₃, so each costs at least 20. On each t=0 class the three inactive label polars have half-ranks 3,2,1. The minimum weights 28,24,16 give union at least 34. Thus the two classes cost at least 17 in total before active parity. The active coefficient has top QR on each class. Split Q=R+K with K a complementary pair. The complementary dual of QR has rank four, giving at least six active errors per class. On t=1 both discrepancies have top C₃+QR, the four-bit volume for R. Each has weight at least four per class. No frequency estimate has been used, so each active parity error costs the full quarter. The total is at least

    72 + 17 + 12/4 + 16 + 2(4+4)/4 = 112.

**Second row, with J price 78.** Here c=0, P=0, and R,S,R+S all have type 21. The zero class of J costs at least 18 from six minimum weights of 24. The other classes cost at least 16,22,22 by their radical polars. The two t=1 classes of F together cost at least 20 since their discrepancy tops C₃+QS are four-bit volumes. On t=0 the [affine estimates](balvar8.md) give, for b=0,1 respectively,

    6 + 128/72,      4 + 96/72.

Indeed s is 40 or 48, with B₀=4 in the first bound and B=6 in the second. These two estimates use different free frequencies, and retain 3/14 per active parity point. The remaining allowance is 304/504.

On either t=0 class M_v must vanish. At b=0 a nonconstant affine M_v would leave at most 24 common zeros, since the other polar has rank four and restricts to rank at least two. At b=1 it leaves at most 32. Constant one gives none. Using only the resulting inactive cost on the offending class and the unchanged bound on the other exceeds the allowance in either case. Thus the active uv coefficient is U(x,1+q) on these classes. It must vanish by the degree-three minimum of eight. As above its polar on either paired class must be zero or Q. The sum of discrepancies there consequently has polar S+R or S+R+Q, of rank four or two. Each sum weighs at least sixteen. With the full quarter charge on these paired classes their combined cost is at least 16+32/4=24, a contradiction.

**Third row, with J price 76.** Here c=1, P=0, R=Q and S has type 12. For J the zero class costs at least 17 by summing the seven minima. The nonzero class with zero radical polar costs at least 18 by the top C₃+QS. The other two have radical polar S and paired top C₃. Since SC₃ is the volume each costs at least 20+1/2. Thus j≥76.

The affine classes have inactive label polars Q,(1+b)Q. Each costs at least seven by the quadratic minimum. Both paired classes have top C₃+QS in their two discrepancies, so they cost at least 20 together. This leaves less than two. Therefore each affine class must attain 36 common zeros. Indeed the first label is nonsingular with 28 or 36 zeros, and any nonzero affine difference between the second and 1+b times the first leaves at most 32 zeros, in fact at most 20 by restricting the first label to a hyperplane. The active labels on such a class are consequently a scalar plus a constant in each coordinate, or a constant. Their product has polar zero or Q. No frequency term has been used. Thus a nonzero uv coefficient of degree at most three would cost at least 8/4=2. Its vanishing again forces the substituted U to have polar zero or Q on both paired classes. The sum of discrepancies now has polar S or S+Q. Once more the paired cost is at least 24. This proves the exclusion.

Together with [the zero-pair argument](balzero6.md), this rules out two-dimensional variation with residual rank six at weight 1024.

The [last comparison check](check_uvend.py) matches the three rows to the scan and enumerates all affine shifts on six coordinates to verify the common-zero bounds and the final arithmetic.
