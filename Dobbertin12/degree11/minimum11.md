# Exclusion of the minimum cubic weight in degree eleven

Use the notation of cubic11.md. The remaining degree-eleven case with T=x+y+xy has cubic F and J on eleven variables, with F+J=U quadratic or lower. We prove that J cannot have weight 256. Consequently the first possible weight is 384 by the Reed–Muller weight gap.

The proof uses the integer check in check_minimum11.py. It uses only NumPy and the standard Python library, and should be run with assertions enabled. Write N=2048 and use normalized Fourier coefficients.

## Defect variables

Suppose that wt(J)=256. Then J is the indicator of an affine eight-flat. Put

    D={T=0,F=1},   h=|D|,
    P=(X−2T−4F)/8+TF mod 2,       R=(Z−r−4J)/8 mod 2,
    a=wt(P outside D),           b=wt(R outside supp J).

Off D the parity P equals (X−2φ)/8 mod 2, where φ=T(−1)^F. On J=0 the parity R equals (Z−r)/8 mod 2. As in the preceding proofs, the defects d₀,d₁ are the mean values of 256−(X−2φ)² and 256−(Z−r)². Hence

    128d₀ ≥ 7h+12a+16,              128d₁ ≥ 1792+12b.           (1)

The extra 16 counts the origin. The 112 per point of D or J follows from the residues giving absolute value at most 12. The 192 per parity-one point off those sets follows from absolute value at most 8.

To check degrees, take linear coordinates adapted to the three defining forms of J. Its indicator is then an integer polynomial of degree three, using factors z_i or 1−z_i. Modulo four the lift of F=U+J has degree at most five, by the identity F=U+J−2UJ and expansion of the quadratic U. By using those simultaneous coordinates T is simply x+y−xy over the integers. The integer Walsh coefficients of X and Z of orders at least five are divisible by 16. Thus P has degree at most five, and R at most four. Since the indicator of D is F(1+T) of degree at most five, both a and b are even by summing polynomials of degree less than eleven. The size h is even by summing F on nine bits.

If b>0 then b≥64, by restricting R to a ten-flat through a nonzero position disjoint from the support of J. If b=0 then R is supported on the affine eight-flat and is affine on it, by factoring out its three defining indicators. With ψ=(−1)^R on that flat, ψ(Z−r) takes values −12 and 4. The conditional mean of ψZ has magnitude ≤4 by the Fourier coefficient bound 1/2 for Z and codimension three. The mean of ψr has magnitude ≤1. Therefore at least 7/16 of this flat has |Z−r|=4. Each such point adds 128 to the minimum cost 112 and so d₁≥21 when b=0. Finally b<512, since d₀+d₁≤4·18√(3/4)−2<61 by Cauchy and (1).

## Averaging the quartic bounds

For any translation t, replace the odd spectrum by Z(·+t) and multiply both spectra by the signed character γ=r(·)r(·+t). This is an allowed frequency shear followed by translation and complementation on the input. The new F differs by Tℓ where γ=(−1)^ℓ and ℓ depends only on x,y. The new J equals J(·+t). The set D and P off D are unchanged, and R off J is translated. The added Tℓ is quadratic or lower with only a possible xy term in degree two.

In the new coordinates write U' for the sum of the two new bits F,J. Its polar form is that of F+J(·+t), up to the possible xy toggle. On a hyperplane disjoint from the translated support of J the two functions

    P_new+R_new,        P_new+R_new+1_D

have degree at most four and quartic parts the divided squares of U'+T and U', respectively, restricted to that hyperplane. Indeed there F_new=U', so the first expression there is

    (C_new−1−4U')/8 + TU'  mod 2,

where C_new=X_new+Z_new is half a Boolean Walsh spectrum. Its order-four and higher integer coefficients are divisible by 16, also in adapted coordinates. Expanding the lift of U' modulo four gives the divided square, the product with T adds the mixed term, and the divided square of T vanishes. The second expression differs by (1+T)U', as required.

For half-rank j=0,1,2,3,4,5 of the restricted polar form use the respective ten-bit weight bounds

    W(j) = 0, 0, 64, 128, 184, 232.

They follow by partition into nondegenerate slices and using respectively the monomial bound, the six-variable moment bound of degree9.md, the strengthened eight-variable bound 46 in the degree-nine rank-two argument, and the ten-variable quartic lemma. For clarity, the improvement from 44 to 46 holds because the zero-cubic case of that lemma has at least one rank-four fiber, by the nonzero degree-four coefficient of the Pfaffian. The nonzero cubic case already gives 46.

Let L be the sum of these bounds over the eight distinct translates of the support of J, the two polar forms, and the seven hyperplanes disjoint from the respective translate. Every point outside that translated flat belongs to four such hyperplanes. Thus the average half-sum of the two ordinary weights off the translated flat is at least L/64. On D the half-sum at a point off the translated flat is 1/2. Outside D the two values are equal, and there they give the XOR of P and the translated R. Averaging over all translations yields

    (7/8−2b/N)(a+h/2)+b ≥ L/64.                              (2)

In detail the average is 7h/16+a(7/8−2b/N)+(1−h/N)b, giving (2).

## Spectral budget

Let S(m) denote the sum of the m largest unnormalized absolute Fourier coefficients of φ, interpolated linearly between integer arguments and continued constantly beyond N. The relations in cubic11.md give

    d₀+d₁ ≤ S(M)/1024 +2ρ−4,        M=1024+4(d₁+1−2ρ),   ρ≤1.

For m≥1020 all slopes of S are ≤56 by Parseval, since the sum of squares is 2048·1536. Thus the right side is increasing in ρ, and after subtracting d₁ is decreasing in d₁. Put D₁=1792+12b+896[b=0]. Replacing ρ by 1 and d₁ by D₁/128 gives the necessary inequality

    (7h+12a+16+D₁)/128 +2 ≤ S(1020+D₁/32)/1024.             (3)

If h₀ is an even lower bound for h, we can replace h by h₀ and a by a+(h−h₀)/2 in (2)–(3). This leaves (2) unchanged and weakens the left side of (3) by (h−h₀)/128. In particular it preserves any lower bound for a. The verifier enumerates b=0 or 64≤b<512, using the least integer a≥0 allowed by (2) with h=h₀. It evaluates S using integer eighths of frequency slots.

## Exact normal forms

Let m denote the number of the three defining linear forms of J independent modulo the two index forms x,y, so 1≤m≤3. Choose simultaneous coordinates in which the combined n=m+2 variables ξ consist of x,y and m internal bits. Among these, the three J forms span the first 3−m index bits and all m internal bits. Changing basis on the index bits preserves T. Let J* be the product of the three specified coordinates. The actual J differs from J* by a quadratic in their span, so F=J* plus a quadratic. Its contribution to L through F+J(·+t) is computed with J*: the omitted quadratic of J is, up to lower degree, the difference of two translates of J*. Thus its addition simply permutes the eight translations in the sum. Equivalently, the indicator of a point in three bits is a translate of the product of the three bits.

On the remaining 11−n variables split off the 2k nonsingular quadratic coordinates and complete squares to remove their cross terms with ξ. We obtain, up to affine terms,

    F=J*(ξ)+Q(ξ)+l(ξ)·w+q_k(u),

with q_k a sum of k paired products, and l a linear map of rank l₀ into the 11−n−2k radical coordinates w. Up to a change of w its kernel K determines this map. By a linear shear of w by ξ we can absorb every term of Q involving a coordinate of a fixed complement to K. Thus Q is an arbitrary homogeneous quadratic on K, extended constantly along this complement. Affine terms of F do not affect L or the magnitudes for S. They are allowed in estimating h₀.

The verifier enumerates all K, all Q and all k such that 2k+l₀≤11−n. Subspaces are enumerated by adjoining independent vectors and taking the greedy basis, giving 16, 67 and 374 subspaces for n=3,4,5. The following details describe the numerical quantities used.

* For L, on a hyperplane direction H in ξ-space of dimension n−1, let r be the dimension of K∩H. The coupling contributes half-rank n−1−r. The remaining half-rank beyond k is that of the reduced quadratic on K∩H. This follows by the same completion of hyperbolic pairs as above. Its value is obtained from the peak Walsh magnitude 2^{r−j} for half-rank j.
* For S, sum (−1)^{J*+Q} T times every linear sign on each coset of K. Each absolute value s contributes an unnormalized coefficient 2048s/2^{n+k} with multiplicity 2^{l₀+2k}. Indeed summing over w selects the coset, the transform of q_k gives normalized magnitude 2^{−k}, and each internal character extends to 2^{l₀} index characters.
* With 1−T in place of T let s₀ be the maximum of the same absolute coset sums. Then h₀=256−1024s₀/2^{n+k} bounds h below by allowing an arbitrary linear character and either overall sign on that zero cell.

## Remaining profiles

The 15,571 normal forms give 126 different triples (spectrum, h₀, L). Only two pass (2)–(3), with exactly the following possibilities in the verifier. Each spectrum entry lists unnormalized magnitude followed by multiplicity.

* A has spectrum (64,512), (32,1024), h₀=240 and L=20608. Either m=2,k=2 or m=3,k=1.
* B has spectrum (96,256), (32,768), h₀=240 and L=17472. Here m=3,k=1, K consists of the two index directions and Q depends only on them.

For m=3,k=1 the polynomial P has on each active cell a nonzero degree-five term. In fact X/8 contributes no such integer coefficient modulo two, while the integer expansion of F/2 contributes the product of the three internal J* coordinates with the paired u coordinates. Thus each active cell contributes at least 16 ones to P and a≥48.

For m=2,k=2 the three active cells have quadratic restrictions of F, with polar forms differing by the product of the two internal J* coordinates according to the first index bit. The quartic part from X/8 is common to all cells by divisibility of order-five coefficients. The divided squares of the two polar forms differ by a nonzero term, since the paired u coordinates give a product disjoint from the internal coordinates. Thus at least one active cell has P nonzero of degree at most four, giving a≥32.

The verifier shows that A fails with a≥32, and that B requires a+(h−240)/2+b≥199 with a≥48. The full absolute sum for B gives d₀+d₁≤46. Thus for every h:

    12(a+b)+7(h−240)+896[b=0] ≤ 2400.                       (4)

Here we used 7·240+16+1792=3488. Since a,b are even, (4) and the rounded lower bound permit h=240 or h larger by a few units. To see the exact conclusion, recall that K consists precisely of the two index directions in B. Hence the zero-cell sign of F consists, up to an affine character, of J* on the three internal coordinates plus their pairing with three radical coordinates and one more independent paired product on u. This is a bent sign on eight variables, independent of the ninth. Thus h is 240, 256 or 272. The bound 12·199+(h−240)≤2400 excludes h≥256. Now a+b≥199 and even gives a+b=200. In particular equality in the defect budget and all Fourier bounds is necessary.

Finally φ in B is, up to an affine character, the product of this eight-bit bent sign and a sign on three of the four index points, extended by zero at the fourth. Its spectrum is supported on an affine hyperplane, with all signs there equal to the signs of the transform of a ten-bit bent function. Indeed complete the missing index point by the unique sign making the product of all four signs negative. The completed two-bit sign is bent, and deleting one term from each Walsh sum ±2 cannot change its sign. Multiplication by the eight-bit bent sign gives the stated ten-bit sign pattern.

Equality in the Fourier bound forces the Fourier coefficients of X to be exactly one half these signs on that hyperplane. Projection onto it therefore gives a function of constant magnitude 16 by inversion. But in the spatial domain projection is the average of X and a signed translate by the normal direction, here the ninth internal coordinate. On the zero index cell every value has magnitude at most 16, and at the 240 points in D it is at most 12. This contradicts constant magnitude 16, completing the exclusion.
