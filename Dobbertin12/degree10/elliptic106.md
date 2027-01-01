# Larger elliptic phase ranks with a small third rank

Continue the [elliptic argument](elliptic_one.md) for three quadratic or lower odd phases. The triples **(8,6,0), (10,6,0) and (10,6,2) are impossible**.

As before, write A,B,C for the three odd polar forms, S=A+B+C for the even polar, t=wt T and n₀ for the number of zeros of X. Let nᵢ count positions with Yᵢ=rᵢ on odd slice i. Retain the four correction weights k,h_A,h_B,h_C, with k counted only at T=0. Put

    d* = 7t/16 + n₀+n_A+n_B+n_C + 3(k+h_A+h_B+h_C)/4.

We have n₀≥1 and d*≤352 for (8,6,0). For (10,6,0) and (10,6,2) respectively the [rank-ten estimate](elliptic_one.md) gives

    d* + 3h_A/44 ≤ 3056/11 + 96    or    3056/11 + 112.

In each case h_A+h_C≥184 or 232 according as A has rank eight or ten. Indeed H_C has fourth part D since Γ(C)=0. If H_B vanishes then D=Γ(B), h_C≥128 and n_B≥16 by the [rank-six indicator](elliptic66.md).

For a word with fourth part Γ(A)+Γ(B) the weight is at least 112 at rank A=8. To see this restrict to four parallel nonsingular eight-flats for A. On eight variables multiplication by Γ(A) in exterior degree two has rank 28. The corresponding rank for Γ(B) is at most 14. At rank six split off two unused bits. On the other six variables the multiplication ranks in degrees two, one and zero are 1,6,1 respectively, giving a total 1+2·6+1=14. At lower rank the divided square is a volume or zero. Thus the sum has multiplication rank at least 14 in degree two, and hence at least six in degree one, since three independent factors would force a volume. The Gram bound gives 4(2+12+14)=112. At rank A=10 the weight is at least 160 by fixing a nonzero coordinate of the polar image of B. The restrictions have ranks eight and four respectively, so the earlier divided-square-plus-volume estimate applies on the two hyperplanes.

## Weight t at least 384

If H_B is nonzero it adds at least 48 units to the charge. This gives 169+138+48>352 at rank eight and 169+174+48>3056/11+112 at rank ten. If H_B vanishes then at rank eight the cost is at least 169+3(112+128)/4+16>352. At rank ten it is at least 169+3(160+128)/4+16>3056/11+112. This treats (10,6,0) completely since S then has rank at least four.

## Weight t equal to 256

For both remaining triples S has rank at least two. Consequently the only case left is t=256, with S of rank exactly two. In both cases equality in rank subadditivity for A=B+C+S makes the nonzero summand supports a direct sum. Use the two S coordinates as labels for four eight-flats, of which three are inactive. B still has rank six on their common direction. A has rank six for (8,6,0) and eight for (10,6,2). The fourth part of K is D since Γ(S)=0.

If the restriction of D to this direction is zero, then h_B≥128 and h_A≥128 or 184 by summing the bounds on the four flats. If H_C is nonzero this gives at least 320 or 376 total odd weight respectively, too much since 7t/16+n₀≥113. Otherwise D=0 and h_A≥184 or 232. For (10,6,2) the bound fails since 113+3(232+128)/4+3·232/44>3056/11+112. For (8,6,0) the remaining margin beyond 112+3(184+128)/4 is just six. Thus n_C=0 by the degree-five bound, and k=0 by the quartic minimum on each inactive flat. On the inactive eight-flat through zero the indicator 1+X/8 mod 2 has degree at most five and costs at least eight, impossible.

Suppose the restriction of D is nonzero. Then k≥48, so h_B≥96 would give a total correction weight at least 184+96+48 or 232+96+48, both too large. At H_B=0 we have k≥96 from the three inactive restrictions of Γ(B), and h_A+h_C≥112+128 or 160+128, again impossible. Finally h_B=64 makes D a sum of Γ(B) and a volume. On the inactive flats the previous rank-six-plus-volume estimate gives k≥3·96/4=72. At rank eight this costs at least 113+3(184+64+72)/4>352. At rank ten we also have h_A≥64 since otherwise D=Γ(A) would give h_B≥160. Hence the cost is at least 113+3(232+64+72)/4+3·64/44>3056/11+112, the final contradiction.
