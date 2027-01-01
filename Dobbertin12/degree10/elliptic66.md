# Elliptic parity with two phase ranks six

In degree ten with elliptic parity and quadratic or lower odd phases, the triples **(6,6,0), (6,6,2) and (6,6,4) are impossible**.

Use the [elliptic notation](elliptic_one.md). The odd polars A,B have rank six, C has rank 2c with 0≤c≤2. The even polar S=A+B+C belongs to T=X/2 mod 2. Write t=wt T, K=(X−2T)/4 mod 2, k=wt(K on T=0). Use the fourth parts

    K : D+Γ(S),       Hᵢ : D+Γ(i),   i=A,B,C.

Here and below calculations in top degree use exterior algebra. Let n₀ count the zeros of X and nᵢ the positions where Yᵢ=rᵢ. Use the support deficits Δᵢ from [the preceding exclusion](elliptic844.md). The [four-sign comparison](elliptic.md) gives

    7t/16 + 3(k+h_A+h_B+h_C)/4 + n₀+n_A+n_B+n_C + L ≤ b,          (1)
    L = Δ_A+Δ_B+2^(3−c) Δ_C,       b = 224,240,272 for c=0,1,2.

The origin contributes one to n₀. If a rank-six phase correction vanishes, its nᵢ is at least 16. Indeed 1+(Yᵢ−rᵢ)/8 mod 2 is its zero indicator. In paired coordinates for the phase, the sign rᵢ modulo sixteen has sixth part eight times the product of the six paired coordinates and no higher terms. The coefficients of Yᵢ in order at least six vanish modulo sixteen. Thus the indicator has degree six. We also use that Γ determines a rank-six polar uniquely, by the [divided-square argument](../spectral/cubic.md).

## Nonzero T

Here t≥256. For c≤1 any sum h_A+h_C or h_B+h_C is at least 128 by the divided-square minimum. If H_C vanishes then h_A,h_B≥128. If all three are positive their sum is at least 192. If only H_A vanishes then h_C≥128 and h_B≥64, and similarly with A,B exchanged. The sole remaining possibility is H_A=H_B=0. Then n_A+n_B≥32, giving a cost of at least 112+1+96+32=241.

Let c=2. The two sums h_A+h_C and h_B+h_C are at least 96. For t≥384 the allowed total of the three corrections is at most 137. Thus H_A=H_B=0. But 168+1+72+32>272.

Hence t=256 and S has rank two. Write R for its two-dimensional polar image, using its two coordinates to label four eight-flats. Three are inactive, since T is unbalanced. The total k+h_A+h_B+h_C is at most 212. If k<32, then D is divisible by vol(R), and k=0, by observation 1 of the [one-large-rank analysis](elliptic_one.md). In detail, the fourth part on each inactive flat must vanish since otherwise k≥48. Each cubic coefficient there is affine in the label, and a single nonzero cubic on an inactive flat costs 32. The three inactive labels span, forcing all cubic coefficients to vanish. The remaining nonzero restrictions would each cost at least 64.

If H_A=H_B=0 then A=B, contradicting S=C. If only H_A vanishes among the two, n_A≥16, h_C≥96 and h_B≥64 give k<32. Then Γ(A)=D is divisible by vol(R), impossible since Γ(A) for rank six has no linear factor. Likewise for H_B.

Suppose all three are nonzero. Then each weighs 64 by the gap to 96, and k<32. Write D+Γ(A)=vol(P) for a four-space P. For each nonzero x in R, reduction modulo x kills D. If x were outside the support of A this would equate a rank-six divided square to zero or a volume. Thus x is in the support of A and Γ(A) projects to a nonzero volume. It follows that P is disjoint from R and contained in the support of A. Indeed for any such x the projected P lies in the projected support and x belongs to the latter support before projection. Thus H_A is a cell supported on coordinates from the six-space of A.

If H_C=0 then D=Γ(C), h_A,h_B≥96 and k<32. The four-space supporting C is contained in the six-space supporting A. Otherwise killing an extra covector of C while preserving the rank of A gives h_A≥128 and h_A+h_B≥224.

In both cases k=0 and the three odd corrections have total weight at least 192. The indicators 1+X/8 mod 2 on the three inactive eight-flats have degree at most five and the same fifth part by coefficient divisibility. A nonzero common fifth part gives at least 3·8 zeros. If it vanishes then the origin flat has at least 16 zeros. Hence n₀≥16, attaining equality in (1). In particular the three weights total exactly 192, h_A≤96 and L=n_A=n_B=0.

Choose six coordinates for A and let z be the other four. H_A is independent of z because its fourth part uses only the six coordinates and a nonzero z derivative would be quadratic or lower of weight at least 256, exceeding twice h_A. Multiply all slices by a common character so q_A has no z slope. The binary word

    P_A = 1+(Y_A−r_A−4H_A)/8 mod 2

vanishes outside H_A since n_A=0. Its terms involving z have degree at most five since r_A,H_A ignore z. Any coefficient of a z monomial of degree at least three is quadratic or lower in the six coordinates and supported on at most six positions. Thus it is zero. On every H_A row the z word P_A has degree at most two, so its weight is divisible by four by the quadratic weight formula. But zero deficits on S_A require the sum of Y_A r_A over this row to be 64 by inversion on the six coordinates, since hat(Y_A)=4 hat(r_A) there. On the row Y_A=r_A−4(−1)^P_A. The required sign sum has magnitude twelve, which would require weight 2 or 14. This is impossible.

## Zero T

Now k is the whole weight of K and C=A+B. If c≤1 then b≤240. If D=0 then h_A,h_B≥128, so K=H_C=0 since a nonzero cubic costs a further 96 units. The indicators 1+X/8 and 1+(Y_C−r_C)/8 modulo two have the same fifth part. Hence n₀+n_C≥64 by the minimum weights and the origin, impossible. For D nonzero, k,h_C≥64. If all corrections are positive, k+h_A≥160 since two weights of 64 would violate the [averaged distance](elliptic_one.md) 128, and similarly h_C+h_B≥160. Together with n₀≥1 this is too much. Thus we may assume H_A=0, giving D=Γ(A) and k,h_C≥128. When c=1, A and B differ so Γ(A)≠Γ(B), forcing h_B≥64, impossible. When c=0, n_A+n_B≥32 since H_B must vanish as well. Again the origin exceeds the remaining allowance.

Take c=2. The four correction weights sum to at most 361. Let U be the sum of the supports of A and B, of dimension m. Thus 6≤m≤8 since the rank of A+B is at least 2m−12. Indeed the kernel of the sum on the m-dimensional quotient injects into the intersection of the supports, of dimension 12−m, by taking either contraction.

Here are the required [multiplication tables](check_elliptic66.py). For a fourth part on U take any eight-dimensional direction retaining all m coordinates. Each entry gives its support dimension, number of independent linear factors and ten-bit Gram bound.

| m | Γ(A)+Γ(B) | Γ(A)+Γ(C) and Γ(B)+Γ(C) |
|---|---|---|
| 8 | 8,0,144 | 8,0,152 |
| 7 | 7,0,128 or 7,1,112 | 7,0,128 |
| 6 | 6,2,96 | 6,2,96 or 6,0,128 |

For completeness take A=12+34+56 in paired notation. The intersection of the support of C with the six-space of A has dimension 10−m. Under the inverse symplectic form on that six-space its possible ranks are 0,2 in dimension two, 0,2 in dimension three, and 2,4 in dimension four. Choose paired coordinates for its nonsingular part and extend its radical vectors to pairs. Complete by coordinates outside the six-space in the support of C. This gives six coordinate sets for C, namely 1278,1378,1237,1357,1234,1235. Try all 64 alternating forms on each set, retaining C and B=A+C of the required ranks. The case with both last-column bounds 96 has support of C on 1234 and

    A = P + A₀,    B = P + B₀,     P=56,

with A₀,B₀ nonsingular on those four coordinates. Thus Γ(A)+Γ(C)=P∧A₀ and similarly for B.

## When D uses only U

In the m coordinates and remaining z directions define ζᵢ and the Sᵢ as in [the preceding exclusion](elliptic844.md). For each direction d in z the four differences of the corrections are quadratic or lower. Their polars sum to

    ((ζ_A+ζ_C)·d) A + ((ζ_B+ζ_C)·d) B                           (2)

by the same carry relation and C=A+B. In particular when ζ_A≠ζ_B a suitable d gives a rank-six sum. Any nonzero difference costs at least 128 in that correction, by counting disagreements on the nine-bit quotient, and a polar of rank at least four costs at least 192.

If D=0 then h_A,h_B≥128 and h_C≥64. Hence K=0, so n₀≥32. Equality throughout is necessary. But H_C is a single cell of weight 64 and the [cell estimates](elliptic_one.md) (4),(5) force n_C+2Δ_C≥8. This contradiction treats D=0.

Suppose D=Γ(A), allowing interchange with B. Then k≥128,h_B,h_C≥96. This forces H_A=0 and n_A≥16. For m≥7 even the lower bounds on k,h_B,h_C and n_A exceed the budget. For m=6 at most two corrections weigh at least 128, and none weighs 192. Thus (2) forces ζ_A=ζ_B, giving S_A=S_B and L≥128, impossible.

Suppose D=Γ(C). We have k≥64 and h_A,h_B≥96, so H_C=0 by the cubic minimum. If k<128 it is 64 by the derivative argument, since K has fourth part a volume on four coordinates. In this case n₀≥16 by taking a nine-flat through zero avoiding the cell. Consequently h_A,h_B<192, since otherwise 3(64+192+96)/4+16>272. Also k<192. When k≥128 all three weights are again below 192 by (1). At most two reach 128. Thus m=6 is impossible as before. At m=8 the three weights already total at least 368. At m=7 the two last-column bounds give k=64 and h_A,h_B≤149. These corrections ignore z. In fact if one has a nonzero difference its weight is at least 128. For a rank-two difference of weight 128 on the nine-bit quotient, a hyperplane of its zero set still carries nonzero fourth part by the absence of linear factors. This gives at least 16 agreeing ones in each section, increasing the weight to at least 160. Other positive differences cost at least 192. Hence all ζᵢ coincide by (2), so the two large supports meet on 32 points and L≥64, impossible.

Finally suppose all four corrections are nonzero. At most one weighs at least 128, and all weigh less than 192. Thus (2) always vanishes and all ζᵢ coincide. The S_A,S_B intersection has size 2^(12−m), giving L≥2^(13−m). This is enough for m=6. For m=7 the table gives h_A+h_B+h_C≥184 by adding the three distance bounds and halving. If k≥96 then the total is at least 280, which together with L≥64 contradicts (1). Also k=64 forces h_A,h_B≥96 by their divided squares plus a volume, giving a total at least 320.

For m=8 the three distance bounds give h_A+h_B+h_C≥224. With k≥96 the sum is at least 320. With k=64 the preceding argument gives the same bound. In either case this is impossible by L≥32 and the origin.

## D involving a covector outside U

All four corrections are nonzero and at least one has weight 64 since 4·96>361. Its fourth part is the volume of a four-space V not contained in U. Choose a direction retaining U and killing one form of V outside U, then take all its parallel translates for lower bounds.

* If k=64 then h_A,h_B≥128, giving a total at least 384.
* If h_A=64 then k≥128, h_B,h_C≥96 by the table, again too much. Likewise for h_B=64.
* Thus h_C=64. Here D=Γ(C)+vol(V). We have k≥96 and h_A,h_B≥96 by projecting away the extra covector. Since 64+96+96+112>361, all three are 96. The table forces its special m=6 case.

The factor space of D now has dimension two by Kasami–Tokura. Therefore V meets the support of C in dimension two, since for two volumes with intersection dimension at most two the factors are precisely the intersection, and an intersection of dimension three would give a volume. The latter possibility cannot occur at weight 96.

The fourth part of H_A is F+vol(V) with F=P∧A₀ of support U as above. This sum has support dimension six by weight 96. Choose a complement J to U containing representatives in V of a basis of V modulo V∩U. Put r=dim(V∩U), which is two or three. Projection along J sends the sum to F. Thus the six-dimensional support of the sum projects isomorphically to U. In particular the sum equals F with its covectors replaced by x+f(x) for a linear map f from U to J.

In this substitution the coefficient of each single J coordinate in exterior degree one on J is a contraction of F by the corresponding component of f. At r=2 all these coefficients vanish, forcing f=0 since F has support U. This would remove the nonzero vol(V) term. At r=3 one such coefficient is a nonzero volume on V∩U. But every nonzero decomposable contraction of F contains the pair 56 among its factors. Indeed contracting nontrivially on 56 gives ℓ∧A₀ plus 56 times a linear term, with ℓ a nonzero combination of 5,6. Reducing modulo the other independent coordinate in that pair can be chosen to leave ℓ∧A₀, which uses five coordinates. Contracting only on A₀ leaves the asserted pair. Consequently V∩U contains the plane on 5,6, so V meets the support of C in at most one dimension, contrary to the two factors of D. This completes the exclusion.
