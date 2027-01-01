# Large radical correction in the switching case

Use the [switching setup](switch532.md) and assume d>0 and wt H≥192. This case is impossible. We use two independent bounds on the cost of X. Define

    C = 224(c−j) + 192d + 32(I−j).

Then C+192 max(0,W−1)+Δ≤B(n,t). Also by [the sparse Z estimate](switch.md),

    C + 192(wt V−192) ≤ 136n − 112(512+t−n)/2 − 256 + 512 + 7168 − 192·192.     (1)

Indeed C=224(k+b)+192(d−i) uses only X losses, independently of the reserved spectral charge. The right side has maximum 16384 at n=528,t=480. For n=496 it is at most 10240. At n=528 and t=512 or 544 its values are 14592 and 12800 respectively.

## The projection bound

For each section e of the four y spaces let dₑ,cₑ,jₑ be the local contributions. The support of K on R=0 in that section has at least ten points, has vector sum zero and spans the affine eight-space. Indeed its indicator has degree six, with sixth part the exterior divided cube of the nonsingular polar of Q. Its constant and coordinate evaluations have Gram matrix zero in the constant row and nonsingular on the eight linear coordinates. In paired coordinates the linear block simply exchanges the pairs, by the full-degree coefficient rule. The resulting nine rows are independent with the constant in the radical, proving the bound.

If the D support on M=0 in that section is contained in an affine r-flat, project along the flat to an (8−r)-space with the flat sent to zero. The images of the cₑ points span and sum to zero, using also the evenness of cₑ. At least 9−r of the images must therefore be nonzero. In particular

    cₑ−jₑ ≥ 9−r.

Consider D on the four 7-flats with e fixed and M=0. All restrictions have the same cubic part. If nonzero then dₑ=16 or dₑ≥24 by the cubic weight gap. At 16 the support is a four-flat and the projection bound gives cₑ−jₑ≥5. Thus each section contributes at least min(192·16+224·5,192·24)=4192 to C, contradicting (1).

If the common cubic vanishes each positive dₑ is at least 32. Two positive sections with two zero ones cost at least 192·64+224·20>16384, and three positives cost still more. A single positive section with d≥48 costs at least 192·48+224·32=16384, using the projection along the whole M=0 hyperplane in this section. This leaves only d=32 or d=48, on one exceptional section.

## The shared cubic in y

Use s=v·y, with seven remaining coordinates u. Write the exceptional e value as E. On M=0 the word D equals [e=E]P(u), with P quadratic on seven bits. Its polar has rank two at weight 32 and rank four at weight 48. Thus

    D = [e=E]P(u) + M N(e,u),

where N has degree at most two as the coefficient of s in D. Cancellation of the fourth part forces N and P to have the same quadratic part on u. It follows that the cubic part h of D in the eight y variables is the product of v and the polar of P (in exterior notation). It is also the cubic part on y of H and of K+A. On each section H has weight at least 32. Since A+Hₑ has the prescribed fourth part of A, it weighs at least 46 by [the eight-variable result](quartic8.md). At least half of Hₑ lies outside A, giving W≥48 from the three sections outside S.

If d=48 then h has support dimension five and is not decomposable. A word Hₑ of weight 32 would be an affine five-flat indicator with decomposable cubic part. Thus each Hₑ has weight at least 48 by the cubic weight gap, giving W≥72. Now C+192·71≥16384+192·71>29632, impossible.

Hence d=32. The support in the exceptional section is an affine five-flat. We have c−j≥34 from the three other sections and the projection bound with r=5. This gives C≥13760. Consequently n=528, wt V=wt H=192 by (1) and the Reed–Muller weight gaps (the next weight of V is 224), and t=480 or 512. The bound on c−j is 45 or 37 respectively.

We now use the following finite facts for A+h plus an arbitrary quadratic or lower correction. The cubic h can be represented by any polynomial with its stated top. Our two levels are Q=0 (size 136) and Q=1 (size 120).

* Except for the case below, the weights are at least 16 and 12 respectively.
* In the exceptional case choose coordinates so h=y₁y₂y₃ and v is y₁ or y₁+y₂+y₃. Then the weights are at least 10 and 20 respectively. At Q=0 the only corrected words through weight 21 are A+h and A+h+Q.

For verification, use the ten-position symmetry of the setup. The normal v corresponds to a two-set or a four-set modulo complement, so we may take masks 1 or 7. After a position permutation use a translation restoring Q. As before the change in A can be absorbed by the enumerated quadratic plus R times a common affine form. This latter term has no effect on the counted level and only modulates the even sign by a character. For fixed v it suffices to enumerate the rank-two alternating forms on its seven-dimensional kernel. The product with v is independent of extension. The [program](check_switch_high.cpp) enumerates all 21-bit matrix masks, grouping them using position transpositions preserving v. It obtains 10 and 17 groups for the two masks, respectively. For each, enumerate a common quadratic polar on six of the y coordinates, giving 32768 choices. On the four sections obtained by fixing the last two y bits, the slopes on those six coordinates sum to zero. The program tries all choices within the cutoffs, pruning by the smallest possible weights on the unassigned sections. The four constants are unrestricted. This verifies both facts.

## The final comparison

For t=512 the three ordinary sections alone cost at least 40 in c−j, since their Q levels include both values. For t=480 all use Q=0. Outside the exceptional cubic the three cost at least 48. Both contradict the cutoffs. Hence t=480, R=Q, h=y₁y₂y₃. Each ordinary K section has weight at most 45−20−4=21 on Q=0. The only options are A+h and A+h+Q.

All three choices coincide. Indeed a pairwise difference of the section polars is obtained from the cubic part of H by contraction along an e direction and restriction to y. By Kasami–Tokura a ten-bit cubic of weight 192 is a linear factor times the sum of two paired products in suitable affine coordinates. Its cubic part uses only five coordinates, so such a contraction cannot yield the rank-eight polar of Q. The same conclusion for the fourth section polar follows since the polar of K+A on y is affine in e. The fourth K therefore differs from the common word by at most an affine term. A nonzero such term has support of size at least 64 on Q=0 by the quadratic spectrum. It would leave at least 64−10−32=22 points outside the exceptional D support, more than the available 15. This proves equality. For the remaining comparison use K=A+h, since adding Q merely negates the even-channel test sign.

At this stage W≥49. Indeed equality at 48 would force each section of H outside S to have weight 32. In our new coordinates these are affine five-flats obtained by fixing the first three bits, as their cubic parts are h. The weight of H on S would be 96. The H sections differ by affine terms since the K sections coincide and K+A+H is quadratic. In particular H on S differs from one of those five-flats by a word of weight 128 containing it, hence also depends only on the first three bits. Take two parallel five-flats given by those bits where H on S is respectively zero and one. On S the contribution to W is the weight of V₀+BH, where J=B+z. Indeed at each y the one z with J=0 is z=B. The restrictions of V₀ to the two flats have the same fourth part. The fourth part of B on the last five coordinates is nonzero (the sum of all squarefree quartics), even after the change of y coordinates, since the change preserves the fourth part of A. Hence V₀+BH cannot vanish on both flats, proving the extra unit of W.

Likewise all pairwise differences Dₑ+Dₑ′ are affine in y. Indeed D+H is quadratic and K+A+H is quadratic. On the ordinary sections D vanishes when s equals the prescribed M offset. These three offsets must agree. Otherwise restriction at both s values would have zero quadratic part in u, even though their sum has the nonzero polar of P. The fourth offset is opposite because M has polar L in e. Permute e to put E at 11, so M=L+s+constant. This changes the contribution of L to the even test only by a character. The exceptional five-flat is given by fixing y₁,y₂,y₃. Indeed the normals of the five-flat are s together with the two normals of P, and these span exactly the three-space of factors of h.

The checker tries both v, both offsets and all compatible five-flats with n=528. It computes the even transform using

    U = q(1−M)(−1)^(K+L+D).

In each case C+192·48+Δ exceeds 29632 by at least 64. This excludes the final possibility. Compile check_switch_high.cpp with GNU C++17 and assertions beside check_cells532.cpp.
