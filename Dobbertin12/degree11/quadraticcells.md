# A cubic must remain cubic on the four index cells

In the rank-two, weight-1536 case of [the degree-eleven analysis](cubic11.md), **the restrictions of F and J to each of the four nine-dimensional cells must have degree three**. This excludes all cubics whose cubic monomials use at least one index bit. In particular the zero cell has at least 64 points with F=1.

Assume otherwise. Write the index as \(i=0,1,2,3\), with bitwise addition, and the remaining coordinates as \(w\in\mathbb F_2^9\). Both F and J have degree three, their sum is quadratic, and \(T=[i\ne0]\). By degree, the cubic part in w is common to all eight restrictions. We are assuming it vanishes. Denote their alternating quadratic forms by \(B_i,L_i\), respectively, and their **half-ranks** by \(f_i,j_i\). Thus
\[
 \sum_i B_i=\sum_i L_i=0,\qquad B_i+L_i=K\quad\text{independent of }i.
\]
In particular for each nonzero index shift h, all \(B_i+B_{i+h},L_i+L_{i+h}\) are equal. Their half-rank must lie in every interval \([|u-v|,u+v]\) from the respective pairs of half-ranks.

## Cell weights

Let \(C(B)\) denote the divided square of a two-form, the sum of the products of distinct paired monomials in symplectic coordinates. We use the same notation for the divided square of a four-form. In arbitrary coordinates these are the sums over unordered partitions into two disjoint monomials, with their coefficients. They commute with changes of basis, by checking elementary shears. For a four-form A let \(n(A)\) be the smallest weight of any Boolean polynomial on nine variables with A as its degree-four part and no higher terms.

For half-ranks \(t=0,1,2,3,4\) the least quadratic weights and divided-square norms are
\[
 w_t=(0,128,192,224,240)_t,\qquad m_t=n(C(B))=(0,0,32,64,92)_t.
\]
The latter lower bounds follow from the rank-six moment argument of [ranktwo11.md](ranktwo11.md) and the eight-variable bound 46 in [the quartic refinement](../spectral/rank2.md), repeated on parallel slices. Attainment follows by counting the ones of \(\sum_{p<q}y_p y_q x_q(1+x_p)\) over paired variables, as checked in the script.

For degree at most four on nine bits, positive weight is 32 or at least 48, and weight 32 gives an affine five-flat, hence decomposable top. Here is a quick proof of the weight gap. For degree at most r in n bits write \(D_*=2^{n-r}\). We claim positive weight below \(3D_*/2\) forces an affine flat of size \(D_*\). Induct on n, with \(r=0,n\) immediate. A disjoint hyperplane lets one factor out a linear or affine term and apply induction with parameters \(n-1,r-1\). Otherwise every hyperplane meets the support. One of two parallel sections has weight below \(3D_*/4\), hence is a flat of size \(D_*/2\) by induction. Choose a codimension-two flat in that hyperplane disjoint from this section. The three hyperplanes through it then count disjoint contributions of at least \(D_*/2\) each, a contradiction. All weights in the nine-bit quartic case are multiples of four by expanding the Boolean sum as an integer polynomial. Averaging translates of minimizing representatives gives
\[
 n(A+H)\le n(A)+n(H)-n(A)n(H)/256.
\]
Applying this also with the larger norm on the left gives
\[
 n(A+H)\ge\frac{256|n(A)-n(H)|}{256-\min(n(A),n(H))}
 \tag{1}
\]
when the smaller norm is below 256.

Set \(N=2048,\ r=(-1)^T,\ \phi=T(-1)^F\). Define Boolean functions
\[
 P=(X-2T-4F)/8+TF\bmod2,\qquad Q=(Z-r-4J)/8\bmod2.
\]
On each cell these have degree at most four, with degree-four parts
\[
 P_i^{(4)}=A+C(B_i),\qquad Q_i^{(4)}=A+C(L_i).
\]
Indeed coefficients of order d in X and Z are divisible by \(2^{d-1}\), and in \(X+Z\) by \(2^d\). Thus the contributions of the fourth-order coefficients divided by eight coincide, independently of the index. The integer lifts of F and J contribute the divided squares. Write \(a=n(A)\).

Use the shifted costs \(d_X=256-(X-2\phi)^2,\ d_Z=256-(Z-r)^2\) and their means \(d_0,d_1\). Directly from the residues,
\[
 Nd_0\ge112|D|+256+192\sum_{i=1}^3 p_i,\qquad
 Nd_1\ge112\,\mathrm{wt}(J)+192\sum_{i=0}^3 q_i,
\]
where \(D=\{i=0,F=1\},\ p_i=\mathrm{wt}(P_i)\) and \(q_i=\mathrm{wt}((1+J_i)Q_i)\). The 256 counts the origin. Each one of \(P_0\) outside D costs an additional 192. We use \(|D|\ge w_{f_0}\). When \(f_0=0\) the total zero-cell cost is at least \(256+192\min(a,92)\), since either D is empty or it has at least 256 points.

We bound the odd cost as follows.
* If \(j_i=0\), either \(J_i=0\), giving \(q_i\ge a\), or its weight is at least 256. If \(A=C(B)\) of half-rank t at least three, the nonzero affine case costs at least \(112\cdot256+192m_{t-1}/2\). Indeed on the complementary hyperplane the half-rank drops by at most one. Constant one costs more.
* If \(j_i=1\), either the weight is at least 256 or it is 128, the indicator of an affine seven-flat. In the latter case \(Q_i^{(4)}=A\). If A is not divisible by the wedge of the two defining forms, namely \(L_i\), then \(q_i\ge16\). Indeed either the restriction of A to the seven-dimensional direction is nonzero, giving at least eight on each of three parallel flats, or in coordinates with \(L_i=uv\) there is a term with just one of u,v. In the second case two of the three complementary flats have distinct cubic parts and at least one contributes 16. Divisibility requires \(a\le56\), by multiplying uv by a minimum-weight quadratic representative on the other seven variables. If \(a>32\) the possible divisor \(L_i\) is unique, since three independent linear factors would make A decomposable.
* Also, if \(A=C(B)\) of half-rank \(t\ge3\) and \(J_i\) has weight 128, each pairwise union of the three complementary flats gives at least \(m_{t-1}/2\) ones. Hence \(q_i\ge3m_{t-1}/4\).
* For larger \(j_i\) use just \(112w_{j_i}\). Enforce \(\mathrm{wt}(J)\ge256\) since J is cubic. In this accounting the only way that the credited weights sum to less than 256 is if all \(j_i=0\) and all \(J_i=0\). Indeed one nonzero polar form alone is impossible.

## Finite rank and weight check

Here and below a slack is in **total cost** units, before division by N. We detail the check in [check_cells.py](check_cells.py), which uses only integer arithmetic.

Sort the three active half-ranks \(k=(f_1,f_2,f_3)\), permissible by index symmetry. For the unnormalized transform put \(h=|\widehat\phi|/32\). On each active cell the internal Walsh support is an affine flat of size \(4^{f_i}\), with scaled magnitude \(16/2^{f_i}\). For any internal frequency let b,c,d be these three magnitudes, taking zero for absence. Across the four index frequencies h takes the values
\[
 b+c+d,\quad |b+c-d|,\quad |b-c+d|,\quad |-b+c+d|.
\]
This follows from the four-point transform of three arbitrary signs and a zero. Enumerate the three pairwise support intersection sizes and the triple size. For two flats of sizes u,v an intersection is zero or a power of two between \(uv/512\) and \(\min(u,v)\). Use this rule for the triple by intersecting the first pair with the third flat. Discard negative region sizes and unions larger than 512. Extra histograms can only weaken the bound.

By [the Fourier budget](largecells11.md), \(d_0+d_1=4\mathbb E[\phi X]+2\rho-4\) and the support size of the Fourier mask of X is \(1024+4(d_1+1-2\rho)\), where \(\rho\le1\). Thus for a lower bound \(b\le Nd_1\),
\[
 Nd_0\le64(S-64)-b,
 \qquad S=\max\sum_{\text{largest }1020+\lceil b/512\rceil} h .
\]
Indeed each mask entry contributes at most \(64h\). The squared sum of h is 3072, so all entries past the first 1020 are at most one. Interpolating the top sum linearly, replacing \(\rho\) by one and \(Nd_1\) by b can only increase the bound, then rounding the count up is safe. In particular an added odd cost c reduces the continuous bound by at least \(7c/8\). For multiples of 512 this holds also with the displayed rounding.

Enumerate all compatible half-ranks. Branch on \(A=0\), on \(A=C(B_i)\ne0\) for some active i, or on no such equality. For the last branch try \(a=32,48,52,\ldots,92\), truncating larger values to 92 since all lower bounds are then nondecreasing. Lower-bound each \(p_i\) by (1) with \(H=C(B_i)\), rounding up to an allowed weight and requiring positive weight when the forms differ. In the equality branch, \(C(B_i)=C(B_n)\) of rank-six or higher type implies \(B_i=B_n\) by [injectivity of the divided square](../spectral/cubic.md). In rank-four type, equality forces both forms supported on the same four-space, so their sum has half-rank at most two. Use these necessary conditions on all pairs with the same index difference. The script compares the resulting even cost with the Fourier bound using the odd costs above.

Here is the complete surviving list grouped by ranks and a. Write f in cell order, j sorted, and list the largest slack in each row. An interval for a runs in steps of four.

| f | j | a | slack |
|---|---|---|---:|
|1333|1111|48–56|3840|
|2224|1111|32|0|
|2333|0111|48–56|1792|
|2334|1111|56|512|
|3333|0000|0, 64|3328, 256|
|3333|0011|0, 32, 48–56, 64|3328, 256, 3328, 256|
|3334|0111|52–56|64|
|3344|0011|56|128|
|4334|0011|48–56, 64|2560, 2944|

Every surviving a=64 is an equality branch of half-rank three. Every surviving a=32 except 2224 is a no-equality branch.

## Eliminating rows with nonzero odd polar forms

For \(a\le56\), a half-rank-one cell with \(L_i\) not dividing A adds at least \(192\cdot16=3072\) to the odd bound, counting also the alternative of a nonminimal weight. This removes at least 2688 slack.

* In 1333 at most one of the four \(L_i\) can fail to divide A. Uniqueness of the divisor and zero sum then make all four forms equal, impossible since the \(B_i\) have different ranks. In 2333 and 3334 all three nonzero \(L_i\) must divide A, violating zero sum.
* In 2224 all four \(L_i\) divide the decomposable \(A=C(B_n)\) for some active n of half-rank two. Hence all \(B_i=B_n+L_n+L_i\) are supported on that same four-space, impossible.
* In 2334 and 3344 all nonzero \(L_i\) must divide A. Write one of them as \(uv\). On an active cell of half-rank four, restrict P to each hyperplane \(u=0,1\). Its top is the divided square of a form of half-rank at least three, giving \(p_i\ge64\) instead of the 48 in the table calculation. This exceeds the slack.

In the remaining rows with \(j=0011\) the two nonzero forms are the same \(L=uv\), and the even forms take two values \(K,K+L\). Consider first \(48\le a\le56\). The two added odd charges if L fails to divide A are impossible. We use this fact about half-rank three:

> If B has rank six, L divides A, and \(C(B)+A\) is nonzero decomposable, then \(B+L\) has rank four.

To see this, reduce modulo u. The image of \(C(B)\) is decomposable or zero, so u belongs to the six-dimensional covector support of B. Otherwise its rank would stay six and its divided square would be nondecomposable. Likewise v belongs to that support. If u and v are symplectically paired in this support, write \(B=uv+cd+ef\), as desired. Otherwise write \(B=uc+vd+ef\) in a basis. The decomposable four-form \(C(B)+A\) would reduce modulo u to \(vdef\), and modulo v to \(ucef\). The image of its supporting four-space modulo both u,v would then be both \(\langle d,e,f\rangle\) and \(\langle c,e,f\rangle\), impossible.

Thus in 3333 and 4334 each active half-rank-three cell has \(p_i\ge48\) instead of 32. Indeed weight 32 would make its top decomposable and force a rank-four form among the two even forms. The added even cost of at least \(2\cdot16\cdot192\) suffices.

For 4334 with \(a=64\) write \(A=C(B)\) of rank-six type. The other even form \(B+L\) has rank eight, hence the two-space of L is disjoint from the support of B. Each of the two half-rank-one odd cells of minimum weight now gives \(q_i\ge48\) instead of 24, because the restriction of A to each complementary seven-flat still has rank-six type. The nonminimum alternative costs even more than the improved estimate. This also exceeds the slack.

## Small slack with f=3333

For \(a=32,64\) the slack is at most 256. The zero-cell polynomial \(P_0(1+F_0)\) has degree at most six. Any nonzero value would give at least eight ones, already impossible. Therefore its leading product vanishes:
\[
 (A+C(B_0))\wedge B_0=0 .
\]
Write \(H=A+C(B_0)\). We claim its divided square \(C(H)\) vanishes.

* For a=64, \(A=C(B_n)\) for some active n, and \(B_n+B_0\) is zero or a decomposable two-form L. Thus H is zero or \(B_0\wedge L\), with a linear factor.
* For a=32, A is decomposable. Now \(A\wedge B_0=C(B_0)\wedge B_0\) is the nonzero volume form on the six-space supporting \(B_0\). All four linear factors of A divide this volume form, hence lie in that six-space. Thus H uses at most six coordinates.

On the zero cell consider the bit
\[
 R=1+(X_0-4F_0-8P_0)/16+F_0P_0\bmod2.
\]
Its degree is at most seven. Indeed the integer expansion of the lift of \(4F_0\) modulo 32 has degree at most six, and that of \(8P_0\) has degree at most eight with eighth-degree contribution after division by 16 equal to \(C(H)=0\). The X term contributes degree at most five. This bit equals one at the origin, giving at least four ones. Outside D, \(P_0=0\), so a one requires \(X_0=0\). On D a one requires \(|X_0|=4\) instead of 12. Thus every additional one costs at least 128, exceeding the slack.

## The last rows with A zero

Here \(f=3333\), and \(P_0(1+F_0)\) has nonzero sixth-degree part \(C(B_0)\wedge B_0\). This adds at least \(8\cdot192\) to the even cost, leaving at most 1792 slack. Each active \(p_i\) is at least 64.

For each active cell let \(h_i=(-1)^{F_i}\) and consider the Fourier transform of \(1_{\mathrm{cell}\ i} h_i\) normalized on the whole space. It has 256 nonzero coefficients, each of magnitude \(1/32\). On these positions let \(e_i\) be the sum of one minus the product of each coefficient sign and the ternary mask s of X. Summing separately over the cells, even if their supports overlap, gives
\[
 d_0+d_1\le46-\sum_i e_i/16.
\]
The table for A zero used this same upper bound 46 with no discrepancy penalty, since the sum of the three separate absolute spectra can be attained in the relaxed histogram check. Consequently \(\sum e_i\le1792/128=14\).

If \(P_i\) is not invariant under some direction of the three-dimensional radical of \(B_i\), its derivative along that direction has degree at most two, since the quartic top omits this direction. On the eight-dimensional quotient its support has at least 64 points. The difference in weights on two complementary transverse sections equals a Walsh coefficient of the signed indicator of this support, as the sections vary. Indeed changing the section by a linear function interchanges the pair of values wherever this function is one. Parseval gives a difference of magnitude at least eight for some choice. Each section has weight at least 32 from its rank-six top, so \(p_i\ge72\). The remaining slack allows at most one such cell.

For either invariant cell choose a radical coset where \(P_i=1\). On it \(h_iX_i\le10\), by the residue defining P. Yet the average of \(h_iX_i\) on this coset is at least \(16-e_i/2\). Indeed \(h_i\) restricts to a signed character on the coset, and averaging selects exactly the internal frequency flat of \(h_i\), with all four index frequencies. Perfect sign agreement there would invert to \(16\cdot1_{\mathrm{cell}\ i}h_i\), and the discrepancy changes the average by at most \(e_i/2\). Thus each invariant cell requires \(e_i\ge12\), contradicting the total bound of 14. This finishes the exclusion.
