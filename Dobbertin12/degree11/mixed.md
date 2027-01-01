# A single triple with varying mixed matrices

Use [the single-triple normalizations](triple.md). Assume both pure u matrices vanish, and the common direction of the quadratic class maps has dimension d≥2. We exclude this case. In either bit a cell has form

    δ(v) + vᵀM(x)u + l(x)·v + y(x)·u + C(x).

Here v has three bits, u has four, δ is the indicator of v=0, and x is the four-bit index. M is affine in x and the F and J matrices differ by a constant. The vectors l,y are quadratic or lower and the corresponding differences affine. The constants C have odd weight. We write αβ for a rank-one mixed product. Use the unshifted units of [triple.md](triple.md), with 5808 available after the origin. Let c(n), n=0,…,10, be

    0,16,16,24,32,32,38,40,43,48,48.

These bound the absolute sum over the sixteen characters of any signed sum on n distinct indices, by the parity secant argument in [ellfact.md](ellfact.md). For each internal frequency the corresponding sum of absolute normalized X coefficients over the n cells is at most c(n)/2. Set θ(n)=32 max(0,9n−c(n)).

## Active costs

At ranks 0,1,2,3 use the minimum weights 16,32,48,56 on the odd and inactive sides. On active cells charge 176 at rank zero and 32 at rank one. Both use 32 times the mean deficit 18−(−1)^F X. For the rank-one charge, on α=1 the sign is a character and the absolute normalized coefficient of X on the half-cell is at most 16. This half alone supplies 32. On α=0 the sign restricted to the two free v coordinates has four coefficients of magnitude 1/2. With the half-cell indicator included the sign has eight coefficients of magnitude 1/4 over the v frequencies at u frequency y. Hence n rank-one cells with the same y give the additional charge θ(n) on their α=0 halves, since the sum of these half-cell correlations is at most 8·c(n)/8. The forms α need not be the same.

The active quartic of P is

    Ω + ∧²M + abc·y,

where Ω is the shared fourth-order term from X/8. Indeed products involving δ and any term containing a v variable vanish in the Boolean ring. A nonzero quartic costs at least 96 in addition to deficit charges, or 112 by itself.

Let a,b,c count active F ranks zero, one and at least two. Write low for Ω lying in the subspace abc times a linear form in u, and high otherwise. The following charges are additional to 176a+32b.

* Low. Charge 112c plus the minimum of 96(b−i)+θ(i) for 0≤i≤b. Only one y can give a zero quartic on rank-one cells.
* High. Charge 96(a+b)+112 max(0,c−5). Indeed the high-rank cells where the quartic vanishes must have the same compound and y. A rank-three matrix is recovered by its pairwise exterior products, so can occur on at most four indices. In rank two the row and column spaces are fixed by the compound. Each sign has sixteen coefficients of magnitude 1/4. To see their distribution, sum first over u. The four u frequencies are the same coset for all these cells. At each, two v points differing by the same kernel vector contribute. The four v frequencies are one of the two cosets annihilating or evaluating to one on this vector. The coset depends on l evaluated on the kernel vector, toggled exactly at u frequency y because of δ. Thus among n matches the eight v frequencies split into multiplicities i and n−i, each four times, with the same unordered split for all four u frequencies. Their deficit charge is at least

      32(18n−2 maxᵢ(c(i)+c(n−i))) ≥ 112(n−5)     for n≥6.

  In a high case any zero matrix on an inactive F or odd J cell costs 48 extra. For a minimum bit δ there is a hyperplane of v off the center where Ω restricts nontrivially, since otherwise it is divisible by all three coordinate forms. The next parity there has at least four points. A nonminimum bit pays more.

## An odd cost increase

Let j be the number of zero J matrices and m the number of J matrices of rank at least two. When m=0 the increase over the minimum weights is at least 448 except for d=3,j=2, where we use 224. Use the maximum with the preceding odd parity charge.

At M=αβ the minimum 32 needs y=β and l=Cα. Taking y=0 costs at least 16 extra points, other wrong y at least 32. With correct y, any l outside the line costs 32 extra and a wrong constant on the line costs 64. These follow by the two α sections. At M=0 any nonoptimal correction adds at least 32. Let Y be the desired y, zero on zero matrices.

A rank-at-most-one image containing zero has a fixed left or right factor by taking sums in the linear image. The same holds for d≥3 with zero absent. Otherwise a difference of rank two pairs all matrices into decompositions of that fixed sum. Both factors must lie in its two-dimensional spaces and there are only six rank-one summands of an invertible two-by-two matrix with rank-one complement. The remaining possibility d=2, zero absent, needs no fixed-factor hypothesis.

For d=2 the function Y on the four parallel index classes is quadratic or lower. For d≥3 with fixed α it is affine. A departure costs at least 4·16 points in these cases, by quadratic minimum weight. For fixed β and d=3 the α map attains zero on a pair. Y has degree three and even support of size 14. A component of degree three must have at least two departures from a quadratic by parity, giving the claimed 224.

Assume y=Y and an increase below 448. At most one index can fail optimality. With fixed α, project l modulo the α line. It vanishes by minimum distance. Its scalar along α must equal C even on zero matrices. Indeed if C differs there with scalar one, C is zero and the cost there is 80−16=64 extra points. With scalar zero and C one it is 112−16. Both are impossible. Thus C is quadratic, a contradiction.

For d=2 without fixed α, take the four planes of the common kernel. The sum of l on a plane is independent of the plane by degree. It must be zero. Indeed a fully optimal zero plane forces this, and otherwise among the three fully optimal planes there are two distinct nonzero left factors, forcing it as well. Three equal nonzero left factors would force a common factor by summing the matrices. Every plane therefore has l in the required line throughout, or zero on a zero plane. No isolated constant error is affordable. The sum of C is then even on each plane, a contradiction.

## Counting matrices

[check_mixed.py](check_mixed.py) records d,j,m,z,h,k,l, where z and h count zero and rank-at-least-two F matrices, with k and l the corresponding counts on the six inactive indices. Each value occurs 16/2^d times. If both images contain zero they agree. The high sets are unions of supports of quadratic minors. Their sizes, if positive, are at least four and cannot equal five, since two distinct weight-four supports have union of size at least six. If one set is empty the other minors are affine, so their union has size 0,8,12,14,15 or 16. The parallel classes use the [index counts](elliptic4.md), relaxing sums for selected classes to the interval between their extremes. The table below lists all survivors with remaining allowances in the two cases.

    d j m z h k l     low  high
    2 4 0 0 8 0 2    −272    32
    2 4 0 4 0 3 0     144  −352
    2 4 4 4 4 2 0      48  −240
    2 4 4 4 4 3 1      80  −272
    3 2 0 0 8 0 1    −208   160
    3 2 0 0 8 0 2    −272    32
    3 2 0 2 0 2 0      80  −272

The first row fails because at most two of the four zero J cells can be nonminimal within the entire 448+32 increase. At least two minimum cells therefore add 48 each, independently of the weight increase of at least 448.

In rows three and four every J cell is optimal, since the smallest increase is 112. On the four index planes the J matrices have ranks 0,1,1,2. The y vectors are constant on the first three, and zero on the first. Every linear coefficient is affine on each plane by vanishing on the first. The four linear parts along the plane direction sum to zero by degree two, so y is constant on the last plane as well. For a fixed matrix and fixed y, a minimizing constant C is affine in l on the available minimizers. Indeed summing the sign over u leaves the affine fiber Mᵀv=y. On the rank-two plane this fiber has two points with equal minimizing signs, so evaluate at one fixed point. For ranks zero and one use the explicit optima above. Thus C is even on every plane, impossible.

Rows five and six have a direction space of dimension three with a common left or right factor. In a distinct parallel image containing both ranks one and higher, there are at most two matrices of rank one. For a fixed left factor, project modulo it. The common projection must have rank one, and the varying row has only two choices in that row space. Transpose for a fixed right factor. These rows require four such matrices.

For the last row the common right factor β is fixed, since the other case pays 448. The only allowed y errors in J are two indices with nonzero J matrix taking y=0, by the 224+80 allowance. The inactive y values of F are optimal, so all lie in the β line. As y_F+y_J is affine and the inactive indices span, the same holds throughout. The ten active rank-one cells split into two secondary groups. Their extra charge is at least θ(i)+θ(10−i)+96 min(i,10−i), which always exceeds the available 784.

In the second row the two images are the same plane through zero. Label its points by two bits. Up to permuting the six inactive indices, the F labels there are 0,0,0,1,2,3. Any five of these indices form an affine basis and the sixth is their sum, so we may take them to be 0,1,2,4,8,15. J labels are obtained by a constant shift. The desired y is either the label itself in a two-dimensional row basis, or the indicator of a nonzero label times a fixed vector. Call these desired maps Y_F,Y_J.

Within the total J increase of at most 448+144, y_J+Y_J is either zero or supported on four points with the same nonzero value. This follows by degree two, even weights, and the union bound for distinct weight-four supports. Each failure costs at least 112, at least 336 at zero matrices, and at least 224 for y outside {0,Y_J}. Thus no zero matrix can fail and at least three failures have y=0. The fourth has the same desired value as those three because the failure plane has label sum zero. It too has y=0. On the inactive side y_F must equal Y_F with at most one change to zero at a rank-one matrix. The affine difference y_J+y_F is fixed by these six values if consistent. The checker tries the two maps, four shifts, all allowed error planes and inactive changes, charging 112 for the latter. On active cells it sums θ over equal y groups of rank one and adds 96 for each cell outside the most frequent y among all ten. The minimum allowed by the initial estimate was 608. Every choice exceeds 608+144 after including the inactive change. This completes the comparison.
