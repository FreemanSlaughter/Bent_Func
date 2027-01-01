# Biased rank ten at 532 when the two radical differences use the same coordinates

Take t=992 or 1056 and w=532. In the [boundary model](boundary532.md), write e=(x₁,x₂), L=x₁x₂ and M=Δ_z F. We exclude every case where M depends only on e. Equivalently wt M is 256 or 768, since M+L is affine. The other cases have weight 512.

## Aligning T and M

Use the y coordinates of [the balanced analysis](cells532.md), but here put Q=σ₂(y), of weight 120. Write A(y) for the indicator of the weights 0,1,2,7,8. Then T has the form Q+L+affine, and

    J₀=A+LQ+Lσ₁(y),    F₀=J₀+U,   deg U≤2.

We can translate X on the core by b while leaving J fixed, by multiplying both X(·+b) and Z by the signed character with exponent T(·+b)+T. This is an affine change of all twelve frequency coordinates followed by signed character modulation. It preserves the spectra conditions, divisibilities and a zero of X. The new T is T(·+b), the new J is still J, and M is translated since the correction to F from the sign does not use z. Choose the e part of b to make M=L or M=1+L, and its y part to remove the y-linear terms in T by nonsingularity.

Thus each of four eight-bit sections has T=Q+εᵢ of weight nᵢ=120+16εᵢ. The sum n=t/2 is 496 or 528. We may permute the first three sections (L=0) arbitrarily since any permutation of the four labels is affine. On the first three sections F₀ differs from A by a quadratic with common polar and independent affine corrections. On the last section add Q to that polar, with another affine correction.

## Charges

Set Xᵢ=X(·,i), Zᵢ=Z(·,i) and r=(−1)^T. Put

    D=(X₀−X₁−4M)/8,    D′=(Z₀−Z₁−4L)/8,    K=F₀+D

modulo two. By the integer character expansion D,D′ are cubic or lower, with D+D′ quadratic or lower. Indeed order-four differences are multiples of sixteen, as are order-three differences in the sum of the two halves. Both M and L depend only on e.

Write p for the number of active (T=1) indices with M=0, v for the number of inactive indices with M=1, k for the number of F₀ ones at inactive indices with M=0, and h for the number of K ones at active indices with M=1. On every section the restrictions of F₀,K have the given fourth part Γ(pol Q). Each weighs at least 46 and at most 210. Each has at least ten ones on each level of T by the [eight-variable moment bound](../spectral/zero.md) applied to the product with the level indicator, whose sixth part is the third divided power of the nonsingular polar.

Let d count D ones where M=0, i the number among these counted by k, and B=J₀. Let W be the unnormalized ten-bit transform of T(1−M)(−1)^F₀, where 1−M is the indicator of M=0. Use the [even-channel estimate](aff528.md) with the present w=532, writing

    Δ=64p−4 Σ (|W|−16)₊ ≥ 0,
    b=136n+63488−112·532−256−112v−80p.

It gives

    224(k+h) + 192(d−i) + Δ + Zcost ≤ b,                        (1)

where Zcost is the excess defect on Z after subtracting 112 per J one. In detail, active X on M=0 contributes the even-channel test plus 192 per odd active correction. On M=1 the active parity difference is K and costs 224. Here we use X₀−X₁ in defining D, so this K is the same as F₀+1+(X₁−X₀−4M)/8 on that section. At T=M=0 with F₀=0, each D one costs at least 192 separately from a possible X zero. Similarly D′ ones at L=B=0 cost at least 192 in Zcost. No assumption of radical independence of J enters (1).

## Three small section tests

For a quadratic correction of A with polar g define a(g),c(g) as its minimum weight, varying the affine terms, on Q=0,1 respectively. We have a≥10, c≥20. At g=0 or pol Q one has a=10, attained only by the zero affine correction in the squarefree monomial convention, and c=36. At every other g we have a≥24. Adding pol Q does not change the minima, since Q is constant on each level.

The [C++ checker](check_biascells.cpp) verifies these assertions for all 12346 unlabeled graphs g on eight coordinates, using all 512 affine terms. It obtains representatives by adjoining one vertex at a time and canonically ordering vertices within equal degrees as in the [section moment calculation](cells532.md). This suffices since A,Q are symmetric. Its other finite tests are described below.

## Weight 256 of M

Here M=L. Use h≥10 and drop both the 192 term and Zcost from (1). For the three M=0 sections take all common polars and affine corrections within the k budget. The sections of equal T weight may be sorted. For a y frequency let a,b,c be the corresponding transform values of the three signed active words. The four magnitudes entering Δ are the absolute values of a±b±c, regardless of the three sign choices. Thus the affine slopes only shift transform entries.

Of 317890 three-section tests, 26 survive. The remainder b−224(k+10)−Δ is always strictly below 192(32+max(0,64−k)). Hence D must vanish outside L=1. Indeed if D′ is nonzero there it has at least 64 ones there. A common cubic in y costs at least 32 per section. Otherwise a nonzero quadratic or lower restriction costs at least 64. At least half these ones are outside B since on each such section B=A and A+D′ weighs at least 46. The same minimum 64 holds for nonzero D outside L=1. This proves the claim in that case. If D′ vanishes there, D′ is L times an affine word. Thus outside L=1, D agrees with a quadratic. A nonzero y polar costs 3·64, already impossible since 192·192 exceeds every b. Otherwise a nonzero affine restriction costs at least 128. Taking that restriction alone, at least twenty of the k ones lie on the other two sections. Consequently the charge is at least 224(k+10)+192(128−k+20)>30656, the largest b here.

Now D is L times an affine word. Hence h is bounded below by the corresponding minimum a(g) or c(g) on the last section, since the added Q changes no minimum. Only two tests survive. They have n=496, last T weight 136, k=30, Δ=10240 and F₀ equal to A or A+Q on all three outside sections. They are handled in the final norm argument.

## Weight 768 of M

Here M=1+L. Let d′ count the D′ ones outside the last section. The [Python verifier](check_biascells.py) checks the following bounds using [integer multipliers](biascells.json). The entries are upper bounds. A dash denotes impossibility.

| n | Last T weight | d′ | d if d′≥64 | k+h if d′≥64 | d | h if d≥64 |
|---:|---:|---:|---:|---:|---:|---:|
|496|120|51|–|–|51|–|
|496|136|41|–|–|35|–|
|528|120|92|38|64|92|54|
|528|136|83|29|56|76|40|

For reproducibility, the comparison uses the following rows. Each side selects 1024 states with repetitions. On X take a pair X₀,X₁ with the required residues and T value. On Z take rZ₀,rZ₁ with the required residues, keeping the exact layer counts for B,J₁. Require a zero on X, the four section sizes and T weights, and the section bounds above on F₀,K. Use also the 46 and 210 bounds for B and B plus the difference digit computed on the rZ pair. Indeed that digit differs from D′ by TL, which is at most quadratic in y on each section.

For either slice sum or slice difference, denote the indicated channel values by Xc,Zc, where Zc includes the factor r. Use Parseval and 32ΣZc≤ΣZc² as in the [two-channel comparison](r10pairs.md). Impose absolute sum bounds on Zc and (−1)^L Zc of 32·1024 and 16·1024 respectively from the polar ranks 10 and 8. With any e character, the corresponding bounds on Xc and (−1)^L Xc are 1024 and 2048. Multiplying Zc by the sign of Q+σ₁(y) leaves the sign of L times a character on the original Z channel. Thus in the same order the bounds are 2048 and 1024, unchanged on multiplication by the parity sign of y, multiplied by eight on multiplication by the sum of the eight coordinate signs. All bounds follow from the absolute sum of the normalized test spectrum. Apply the [local maximum formula](bal10.md) with the supplied nonnegative multipliers. No optimizer is needed.

If d′ is nonzero it must now be exactly 64 on a single section. Indeed the common y cubic is excluded, and the next weight after 64 for quadratics on eight bits is 96. Thus D also has no y cubic, so d<64 forces d=0. The y polars of the quadratic corrections to A in F₀ on the last section and in K on the exceptional section agree up to adding pol Q. On the other two sections they are both shifted by the same nonzero rank-two form. To see this, the y polars of D′ vary affinely with e, so its last polar equals the exceptional one. Those of D differ by a constant from those of D′, and D vanishes on the last section. For last T weight 120, all four costs use a(g). At least two are at least 24 because a rank-two shift cannot preserve the pair {0,pol Q}. This gives k+h≥68. For last T weight 136 two costs use a(g) and two use c(g), giving at least 60. Both contradict the table. Therefore d′=0.

When d=0 as well, both D,D′ have affine y restrictions since D′ is supported on L=1, D+D′ is quadratic and D vanishes on the last section. Use a common polar for the corrections to A in K on the first three sections and F₀ on the last, up to adding Q there. Test all four affine corrections independently in (1), omitting Zcost. For Δ only the last section is needed and its transform magnitudes occur four times. The 1870 records all have n=528 and last T weight 120. Two have k+h=40. In these, on the last section F₀ has polar correction zero or pol Q and zero affine correction. All others have k+h≥88 with remainder at most 3264.

If d>0, then d=64, since D on the last section is quadratic or lower. The last column of the table leaves only n=528 with last T weight 120. Indeed at last weight 136 the three h contributions require two a(g) and one c(g), costing at least 56 by the common polar and the two alternatives for g. At last weight 120 three a(g) contributions costing at most 54 must all be ten. Indeed the other polars would cost at least 72. For polar zero or pol Q a nonzero affine change has at least 64 ones on Q=0, by the rank-eight quadratic spectrum, leaving at least 54 in that section alone. Thus h=30 and the polar correction in K on the outside sections is zero or pol Q. On the last section let P denote the six-flat indicator D. Then F₀=A+P+affine up to adding Q. This follows from D+D′ quadratic with D′ affine there and zero elsewhere. Adding Q changes neither k nor i and only negates the signed active transform. The checker enumerates all 43180 affine six-flats by their three ordered nonzero normal covectors and four choices of level, and tries all affine corrections. The 43180 passing records have remainder at most 3264 in (1) before Zcost.

## The small remainder

In both lists with remainder at most 3264, T=Q+1+L. Write l=wt y, p₀=l mod 2, χ=(−1)^p₀, σ=(−1)^z, and

    d₈=l+p₀−5,   Z′=−χZ,    Z*=−d₈−2Lσ,    V=(Z′−Z*)/8 mod 2.

The divisibility follows on the nine layers by the identities of [the four-section analysis](cells532.md), also on z=1 since the change is 4L modulo eight. V is quartic or lower by coefficient divisibility. Except at the unique point G=−7 defined below, each V one outside J costs at least 192 since there rZ is 9 or −7. Thus at most 18 occur outside J and at most 17 occur outside J on the first three sections. On the first three sections V is independent of z by d′=0. Some such section therefore has at most two ones outside A. By the [eight-bit kernel and syndrome test](check_cubicplanes.py), a quartic or lower word with at most two ones outside A is zero or A. The other two sections are then identical. Indeed they have the same fourth part and at most eight ones each outside A. For a cubic C the minimum 46 of A+C implies at least half of C is outside A. Since a nonzero cubic costs 32, neither 0 nor A can be changed by a nonzero cubic here.

To compare with the signed transform, define

    G=−χr Z*,       rZ ≡ G+8V modulo sixteen.

The values G on J are −3 or 5. On its complement they are 1 or −7, the latter at just one point. Use the [correlation loss notation](tenone.md), with s=hat r/32 on the core and the normalized even channel of the original Z equal to s(1−δ) at each frequency (here the channel is the slice sum). Thus δ is 0,1,2 and δ=1 exactly at occupied X frequencies in this channel. Put

    S=32−r(Z₀+Z₁),   D_E(a)=s(a) Σ_{x in E} r(x)(−1)^(a·x).

Then Σ_E S=Σ δ D_E. The unshifted budget gives 64Σδ≤25536+80·120=35136 by dropping the X charges apart from 112v and the zero.

If V equals A outside the last section, take E to be the 135 core positions there with G=−3. At each corresponding z value rZ is −11 or 5, the latter costing 128. Therefore Σ_E S≥54·135−16·25. But D_E≤15 by the Python verifier, so Σ_E S≤15·35136/64. This is impossible.

Now V is supported on L=1 and is quadratic or lower there in y,z. Its restriction on z=0 vanishes. Otherwise the weight is 64 or at least 96 and it meets B of weight 94. In the latter case B+V still has weight at least 46, so at least (96+46−94)/2=24 points of V lie off B. A six-flat meets B in at most (94+2·34+6)/4=42 points by the nonconstant character sums of B on this section, whose nine magnitude-34 slopes contain no triple adding to zero. Both alternatives contradict the limit 18. The restriction on z=1 is then affine. A hyperplane meets the 162-point complement of B in at most (162+34)/2=98 points, so this restriction also vanishes.

Consequently 1+(Z′−Z*)/16 modulo two has degree at most five. Its ones require Z′=Z*, each costing at least 128 in excess. The minimum 64 forces it to vanish. Now at G=5 we must have rZ=−11 and at the unique point G=−7 the cost is at least 192. For E the core set where either slice has G=5, both do at three positions and one does at 45. Thus

    Σ δ D_E ≥ 3·54+45·26=1332.

The checker uses the exact values of D_E, verified on all slopes by the Python script. For any integer λ≥0 the test 80p+Δ in (1) can now be replaced by

    144p + 1332λ − Σ max(0,4|W|−64+λD_E,2λD_E−128).

Indeed before optimizing, this part of the charge is at least 144p+64Σδ−4Σ W u with u the normalized X slice-sum spectrum. Subtract λ(ΣδD_E−1332) and minimize independently at each frequency over δ=0,1,2, using u=±1 only for δ=1. The C++ program tries λ=0,…,20 and uses Zcost≥192. This rejects every small-remainder record.

## The four sparse records

In both weight classes of M we have T=Q+M, with M=L or 1+L. Negating X adds T to F and preserves all required spectral and lifting conditions. We may therefore arrange

    F₀=A+L(Q+p₀)+U,

where the restrictions of U in y are affine, their slopes sum to zero, and U is quadratic or lower on the core. For M=L the three outside U restrictions are zero, hence the last is constant. For M=1+L the last U restriction is p₀, since the affine correction in F₀ is zero there after removing the full quadratic term Q. In that case write hₑ=Uₑ+p₀ on the first three sections. Their three slopes sum to zero.

Let b be 0 or 1 according as M=L or M=1+L. Recall that l is the weight of y and p₀ its parity, χ=(−1)^p₀ and σ=(−1)^z. Put X′=(−1)^b χX, Z′=(−1)^b χZ, and d′₈=l−p₀−4. We have modulo eight

    X′ ≡ X*= d′₈ + 2σ H,        Z′ ≡ Z*=−d₈−2Lσ.

Here H=±L for M=L. For M=1+L take H=−(−1)^hₑ on the first three sections and zero on the last. These formulas follow from χ(2Q+4A)≡d′₈ and the identities above. For H, each e indicator is quadratic and the sign in y is affine in the exponent. Hence both comparison words have coefficients divisible by sixteen in orders at least five.

Let a count the odd entries of the two integer quotients (X′−X*)/8, (Z′−Z*)/8 together, c the zeros, and f the entries of magnitude three. On X the last requires |X*|≥6, possible at most 30 times since l=0,1,8 in at most three sections and at most one z value at each point. On Z the only possible position has |Z*|=7, at y=0, L=1, z=1. Hence f≤31. All magnitudes are at most three. If a is nonzero it is at least 128 by the quartic minimum. If a is zero then f=0, and c≥1 from the zero of X. Write B₀ for the mean of X*²+Z*² and C₀ for the mean of X′X*+Z′Z*. The quotient square identity gives

    2048 = 4 mean(X′²+Z′²) = 2048−4B₀+8C₀−3a/8−c/2+f.

Here B₀=7 or 9 respectively. The z-even comparison spectra share ten characters with magnitude 1/2, contributing at most 5/2 to C₀ by disjointness. At each z-odd frequency at most half the larger comparison magnitude can contribute. For M=L the odd spectra coincide in absolute value on four frequencies of magnitude 1/2, giving C₀≤7/2. For M=1+L the odd normalized absolute sums are at most six and two respectively by expanding the section indicators. Hence C₀≤13/2. These bounds force a=0 since 3·128/8>16+31. The case M=L now contradicts c≥1.

For M=1+L, the three slopes cannot span a plane. Otherwise write the slopes as u,v,u+v. The coefficient of e₁e₂yᵢyⱼ in X*+Z* equals eight times uᵢvⱼ+uⱼvᵢ modulo sixteen, by expanding the three indicators and signs. This is eight for some i,j, impossible since the sum agrees with X′+Z′ modulo sixteen and the latter has order-four coefficients divisible by sixteen. If all slopes vanish, the X* odd magnitudes are 3/2,1/2,1/2,1/2 on the same four frequencies used by Z*. If two equal a nonzero slope and one vanishes, the latter contributes magnitude 1/2 at all four Z* odd frequencies. The two equal slopes contribute two additional magnitudes one. Thus C₀≤9/2 in either case, again contradicting c≥1. This completes the proof.

Run check_biascells.py with biascells.json and check_bal10.py, and compile check_biascells.cpp using GNU C++17 with assertions enabled. The earlier check_cubicplanes.py supplies the eight-variable syndrome test.
