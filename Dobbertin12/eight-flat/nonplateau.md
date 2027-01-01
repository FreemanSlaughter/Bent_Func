# The eight-flat obstruction when the restriction is not plateaued

Let A be an affine eight-flat in F₂¹², and suppose a balanced sign function agrees with a bent sign function outside A and has Walsh peak at most 72. Translate A to be linear and identify it with F₂⁸. Let B be the restriction of the bent sign and G the restriction of the balanced sign. Normalize the global bent Walsh coefficient at zero to 64 by negating both signs if necessary. Put

    u=(B−G)/2,   U=hat(u),   P={a : |hat(B)(a)|=64},   p=|P|,   H=span(P),   h=dim H.

All Fourier transforms are unnormalized. The restriction transform hat(B) is the average over the 16 global Walsh frequencies above each restriction frequency. So hat(B) takes multiples of 8 in [−64,64]. Over zero frequency in A, balance requires U(0)=32, so no global bent coefficient above zero can be −64, as that would give −128 after modification. Thus 0∈P, hat(B)(0)=64 and hat(G)(0)=0. Off P both global signs occur, implying |U|≤4 there. On P the new global values all equal hat(G), so |hat(G)|≤72. Parseval gives p≤16. We assume p≤15 and derive a contradiction. The independent plateaued case treats p=16.

## 1. Six-dimensional sections

On every linear 6-space T of the dual, and on the whole dual,

    ∑_{a∈T outside P} U(a)² ≤ 12 |T|.                                      (1)

Indeed U is even and U/2 modulo 2 is linear, as follows by expanding each Walsh character into a product of (1−2a_jx_j). If that form is nonzero on T, half the positions have |U|≤2 or belong to P, giving the stronger bound 10|T|. Otherwise U/4 mod 2 is quadratic on T, vanishing at zero. This follows from the same expansion in coordinates adapted to T, since every monomial coefficient of degree j is divisible by 2^j and all coefficients are divisible by 4 by finite differences. Its weight is ≤3|T|/4 by applying the Reed–Muller minimum distance to its complement. Where that quadratic is zero, U off P is zero.

For a 6-space T the character sums of U restricted to T are multiples of 64 by orthogonality. Removing U(0)=32 makes every sum an odd multiple of 32, so the sum of squares of the remaining U is ≥1024 by Parseval. By (1), T meets P outside 0. Call a nonzero point a in P critical if some such T meets P exactly at 0 and a. Subtracting any multiple of 64 at a before using the same argument yields

    dist(U(a),64ℤ)² ≥1024−768=256.

Since U(a)=(±64−hat(G)(a))/2 and |hat(G)(a)|≤72, every critical point has |hat(G)(a)|≤32.

## 2. Projection estimate

On the 2^h cosets of H-perp, of size M=2^{8−h}, write J_i,g_i,s_i,t_i for the sums of B,G,u,u², respectively. Then J_i−g_i=2s_i, |J_i+g_i|≤2M−2|s_i| and t_i≥|s_i|. For any subset I of the cells,

    ∑_{i∈I} |J_i²−g_i²| ≤4∑_i (M t_i−s_i²) = (4/2^h) ∑_{a outside H} U(a)²,   (2)

using Parseval on H and the whole space. Hence, subtracting the H outside P terms from both sides, and using (1) globally,

    ∑_{a∈P}(hat(B)(a)²−hat(G)(a)²) ≤12288+16 ∑_{a∈H outside P}|hat(B)(a)|.     (3)

Indeed hat(B)²−hat(G)²=4 hat(B)U−4U². Every critical point contributes ≥3072 to the left-hand side, zero contributes 4096, and each remaining point contributes ≥−1088.

## 3. Small binary blocking sets

The case p=15 is impossible. For X=∑_{a∈P} sign(hat(B)(a))χ_a, E(4B−X)²=16−p=1. The difference is odd, so it is always ±1. Its residue modulo four determines its sign and depends up to a constant on the character at the xor of P. Thus 4B−X is a signed character orthogonal to the characters of P, forcing another saturated coefficient.

Assume p≤14. If P contains no linear 3-space, the finite check in check_blocking.cpp gives p≥11, h≤p−7 and at least 10 critical points. Here are the details of the enumeration. Put n=p−1. The n nonzero points span H. If h≤3 the blocking property forces h=3 and all seven points, and h=n is impossible since a linear form can take value 1 on an independent set. For n≤6 one can extend a maximal avoiding subspace until it has dimension 6, since at each stage of dimension j≤5 at most 6 of the 2^{8−j}−1 possible nonzero cosets are forbidden. So only 7≤n≤13, 4≤h≤min(8,n−1) need testing.

Put the n points as columns of [I_h | A] by a choice of basis. Permutations of rows and columns of A preserve the geometric type. Enumerate A or its transpose with d=min(h,n−h) columns. Encode a row as an integer, bit 0 first. A lexicographically least tuple of row integers among row and column permutations has nondecreasing rows. Within columns tied on all preceding rows, bits must appear in nonincreasing order starting at bit 0, or swapping two columns would decrease the tuple. These rules suffice for exhaustive coverage without requiring uniqueness. Discard repeated columns and columns of A of weight below two. Discard sets containing the seven nonzero combinations of three independent points.

Represent a linear form by the mask of nonzero points where it vanishes. The intersection of any pair of masks must be nonempty, and singleton intersections give critical points. This test is exact since maps H→F₂² extend to the ambient dual and every independent pair of forms on H extends to an independent pair. A mask containing at most two positions already precludes blocking, by choosing a second form taking 1 on these positions. The code tests all independent pairs until one violates blocking. The surviving (n,h) are (10,4), (11,5), (12,5), (12,6), (13,5), (13,6), (13,7). In each case the minimum critical count is ten.

By Cauchy and Parseval the right side of (3) is ≤12288+1024√((2^h−p)(16−p)). For p=11,12,13,14 with h≤p−7 this is strictly smaller than 4096+10·3072−(p−11)·1088. Thus P must contain a 3-space L.

## 4. The consequences of a 3-space

Now use the eight cells of L-perp, of size 32. Sums of B on them are 8 times the Walsh transform of a three-variable sign. The latter is bounded by 4 in absolute value, and all its entries have the same residue modulo 4. Parseval therefore forces exactly four ±4 and four zeros. The four full cells where B is constant form an affine plane in the quotient: the autocorrelations of the Walsh vector vanish at nonzero shifts, so the sum of any two support points must be repeated by the other two. The remaining four cells form the parallel affine plane R, and B is balanced on each.

For y outside L, the coefficients at y+L are Walsh combinations of the four row Fourier values C_i(y) of B on the cells in R. Use a fixed linear splitting to identify the eight cells with copies of F₂⁵. The full cells contribute nothing. Thus adjoining the nonzero z in L annihilating the direction of R preserves the absolute value of these coefficients. P is a union of z-pairs. Each saturated pair in a coset y+L gives an equation

    ∑_{i∈R} σ(i) C_i(y) =64,

where σ is a signed character on R. Distinct pairs in the same coset give characters distinct up to sign.

There cannot be exactly three extra pairs (p=14). If two of them have the same y mod L, their signed characters agree in two cells. Adding their equations forces |C_i(y)|=32 on both, so B is a signed y-character on both. If the third pair has different y, those two rows contribute zero, forcing the remaining two rows to be signed characters of the new frequency. Both cosets then have two saturated pairs because two distinct signed characters of R can agree on two prescribed cells. If the third pair has the same y, its signed character relative to the first has opposite signs on those initial two cells, forcing the remaining two to saturate as well, and the fourth pair saturates by Parseval in R.

If the three y are distinct and independent modulo L, add their equations. In each row the absolute maximum contribution is 48, the sum over 32 points of the absolute value of three independent signed characters added together. Thus equality is forced and each row is their majority sign. Its coefficient at the sum frequency is −16 times the product of the three row signs. That product is itself a signed character on R, giving another saturated pair. If the three distinct y are dependent, choose representatives summing to zero. In each row the three signed characters sum to either 3 and −1 or −3 and 1 with multiplicities 8 and 24. Subtract the more frequent value using balance of the row. Each row contributes at most 32, impossible.

There remain p=8,10,12. If all extra pairs have independent images modulo L, all seven nonzero points of L are critical. Indeed send L onto F₂² with prescribed one-dimensional kernel and send each extra representative to a value avoiding 0 and the image of z. Extend the map to the whole space. For p=8 or 10 (h=3 or 4), (3) is immediately impossible using |hat(B)|≤56 outside P.

For p=12 with two independent images, h=5. Inequality (3) requires ∑_{H outside P}|hat(B)|≥560. Let a_i be the ten values of |hat(B)|/8 on the z-pairs outside P in H. Then ∑ a_i²≤128 by Parseval, whence ∑ a_i≤35. But hat(B)/8 mod 2 is quadratic, since the dual fiber gives divisibility by 8 and the order-three terms of the Walsh expansion have coefficients divisible by 16 (each is a sum over a five-dimensional cell, multiplied by 8). The polynomial descends to the four-dimensional quotient H/〈z〉, vanishes on P, and has even weight, so ∑ a_i is even. This gives ∑_{H outside P}|hat(B)|≤16·34, a contradiction.

## 5. The final twelve-point case

The two extra pairs are in one coset of L, so h=4, and P is H minus one affine plane. In coordinates H=K×F₂² it is K×{0,1,2}, where K is a two-space, the direction of the missing coset. Each nonzero point of K is critical: a plane containing it and one point of the missing coset meets P in zero and the given point. Extend by a complement of H.

Arrange the 16 coset sums J_i,g_i from (2) as 4×4 arrays dual to this splitting. Let c_{ib} and d_{ib} be their row Walsh transforms divided by four. Each row satisfies |c_{ib}|+|c_{ib'}|≤16 for b≠b', and likewise for d, by averaging the sum or difference of two characters. The vertical Walsh values of each of columns 0,1,2 of c are ±16, so each such column is either four ±8 or one ±16 with three zeros. If one is four ±8, all three are. Then the fourth column must have magnitude at least 8 in every row, since the first three terms align up to common sign at some inverse Walsh coordinate of each row and 24 must be reduced to at most 16. This exhausts Parseval on H, forcing the fourth column also to have all four entries of magnitude 8. Its vertical Walsh values would then either all have magnitude 16 or one would have magnitude 32, both impossible for the missing coset. Thus the first three columns of c consist of single ±16 entries on distinct rows I, and c_{i3}=0 on these rows.

Every one of the twelve cells in those three rows has |J|=16. Therefore (2) gives

    4 ∑_{i∈I,b} d_{ib}² ≥ 12·256−768=2304.

On the other hand, ∑_i d_{i0}²≤48 by the critical point bound and balance. Also ∑_{i∈I} d_{i3}²≤4 by |hat(G)−hat(B)|≤8 on the missing coset. The remaining two columns of d restricted to I have pairwise absolute sums ≤16 in each row and ≤18 in each column by the vertical Walsh bound. Their total square is ≤520. Indeed each column maximum is ≤16. If one maximum is ≤9 its energy is ≤243 while the other is ≤264 by maximizing t²+2(18−t)² on 9≤t≤16 or using the same 243 bound. Otherwise the two maxima occur in distinct rows. The other entry on a maximum's row is ≤16−t and the third-row entry of its own column is ≤18−t, so use t²+(16−t)²+(18−t)²≤260 on [9,16] twice. This yields ∑_{i∈I,b} d_{ib}²≤48+4+520=572, contradicting 576. This completes the nonplateaued case.
