# Eliminating A through E at 576

Continue the [phase comparison](phase576.md). Throughout A–E, x=(z,a,b) and at u=0 we have T=zab. For each nonzero mask n on x use the cut n·x,u. Number sections 0,1,2,3 with u the high bit and shift the low label so that T vanishes on 0. Denote the B weight on 0 by m. Write b₀,β for the contributions to b at u=0,1. Then Σm=4b₀ as each x other than the active point belongs to four inactive planes. In A also use the exchanged family with z,u and their paired variables interchanged.

For the surviving records, the [checker](check_phase576.py) verifies that the spectrum has magnitudes 0 and 64 and the coupling space contains u, also z in A. Hence

    b+c+4z₁/3 ≤ 302⅔,      b+c≤302.

Every cut has phase ranks 6666,6688 or 8888 up to order. The four polars of T are 0,X,Y,X+Y with X a pair on the two remaining x coordinates. They are distinct, also checked directly. Thus the phase polars Pᵢ are distinct, and so are Γ(Pᵢ) by [injectivity at rank six and above](typei512.md).

## Derivative costs

Let h be a free direction with Δₕq=u. This is a common radical direction of the four Pᵢ. Call the cut stationary if the contraction of K by h is zero. Then the h derivatives of the B and C sections on the eight-bit quotient are quadratic or lower. Their polars Eᵢ,Fᵢ satisfy the [coupled-direction identities](nine544five.md)

    Eᵢ+Fᵢ=L+uPᵢ,         ΣFᵢ=X.

A derivative polar of half-rank 1,2,3,4 costs at least 64,96,112,120 respectively in the parent word by the quadratic weight formula. For i=2,3 the half-ranks of Eᵢ and Eᵢ+Zᵢ are both at least

    3−ρ(E₀)−min(ρ(F₀)+ρ(Fᵢ), ρ(F₁)+ρ(F₅₋ᵢ)),

where ρ denotes half-rank. Indeed Pᵢ with optional additions of X and Zᵢ is always one of the four phase polars. If t bounds both half-ranks below for both i, we obtain

    β ≥ 144−256/2ᵗ.

Expand the two indicators counting derivative ones where T=0 on the quotient. For each i the two quadratic sign sums have absolute values at most 256/2ᵗ, hence the cost is at least (512−wt Tᵢ)/4−128/2ᵗ. The two T weights sum to 448.

If m=0 then K=0, each C section costs at least 64 and two rank-eight sections would give c≥312. In uniform rank six a varying section costs at least 88 by [rigidity](last448.md), so at most one Fᵢ is nonzero. Thus t=3 gives β≥112, impossible. Hence every m≥32, b≥56 and c≤246.

Suppose 0<m<64 and the cut is stationary. Then E₀=0 and all four C weights are positive by individual comparison.

* With one nonzero Fᵢ, t=3 and c≥64+3·32, giving m+β+c≥304.
* With two or more, c≥192. At most three occur, all of half-rank one except possibly one when exactly two occur, since 96+64+64+32>246. Each partition has a side of half-rank sum at most one. Hence t=2, β≥80 and again m+β+c≥304.

Thus m<64 requires a nonzero contraction. The [small-weight argument](nine544five.md) now applies directly. At m=32 every C weight is at least 64 by [invariance](class0.md) at rank six and individual comparison at rank eight, impossible. Thus b≥7·48/4=84, c≤218. At m=48 the fourth part K has two independent linear factors. A rank-six C section below 56 would also have two factors. All these factors must lie in the image of Pᵢ since projecting away a factor outside that image leaves the other form equal to Γ(Pᵢ), which has no factor. The two factor spaces must be disjoint for the same reason, yet both divide the common nonzero cubic contraction as h annihilates the image. This is impossible. Hence c≥4·56, again too large. Thus every m≥56, b≥98 and c≤204. For m=56 or 60 the same invariance test excludes C weight 32, and rank-eight sections cost at least 64. Consequently m≥64 unless c≥192 and all four ranks are six.

## Unused directions

On any stationary cut with one zero C section, at least one other section costs 64 by ΣFᵢ=X and the remaining two cost 32 each by distinctness. A zero section forces stationarity. Thus always c≥128.

In the unused-direction case the pair moment gives c<192 since 30·98+27·192>7288. Thus m≥64 everywhere and b≥112. Class A has b≥128 by the two-group bound, contradicting 30·128+27·128>7288. Otherwise c≤145. In the pair notation D and E are cubic or lower with quadratic or lower sum. The ten-variable cubic weight gap gives wt E=0 or 128 since wt E≤c. Thus wt(T+D)≥192. Indeed, if it were smaller, both T+D and E would be zero or minimum cubic words, so the cubic part of T would involve at most six independent coordinates. The checker verifies injectivity of contraction on the d≥7 core coordinates. The two D terms on the right of the pair inequality cost at least 9·192−8b because wt(D on T=0)≤b. This would require 7288≥22·112+27·128+9·192, impossible.

## Stationary cuts cost 96

The checker now imposes the lower bounds 56 or 64 above in addition to the joint section costs and removes all cases with an unused direction. The remaining counts in A through E are 0,12,161,124,16.

Suppose a stationary cut has m<96, hence ρ(E₀)≤1. If c≥192 then β≤110−98=12. As before every partition of the Fᵢ has one side of half-rank sum at most one. Indeed two half-ranks at least two cost at least 96+96+32, and three nonzero with one at least two cost 96+64+64. Thus t=1 gives β≥16.

If c<192, then b₀≥112, β≤174−112=62. A single nonzero Fᵢ gives t=2, β≥80. Two require a zero C section, c≥160 and z₁≥8. Then K is a divided square. If m<88, rigidity gives E₀=0 and again t=2. Otherwise b₀≥(88+6·64)/4=118. Taking t=1 gives b+c+4z₁/3≥118+16+160+32/3, impossible. Thus every stationary cut costs m≥96.

## Comparisons across u

Except for seven C records, the checker verifies b≤142 and at least four good cuts. A cut is good if all four differences Γ(Pᵢ)+Γ(Pⱼ) between opposite u levels have multiplication ranks 9 and at least 22 in degrees one and two. We also admit second rank 20 when all four phase ranks are eight.

On a nonstationary cut every C section is positive with the same nonzero fourth-part contraction by h. We use the [opposite-level comparison](nine544mixed.md).

* If one weighs 32, its fourth part is a volume with a factor detecting h. Restrict to each level of that factor. The fourth part across from it becomes the projection of the corresponding difference. Since the difference ignores h, its multiplication ranks r₁,r₂ become R=r₁−1 and S=r₂−R on eight bits. Each level costs at least 2(1+R)+S by the evaluation-vector argument there. Thus each opposite section on a good cut costs at least 64, or 60 in the relaxed rank-eight case.
* Without a weight 32, at least three words have weight 48 as c≤204. Two at opposite levels have a common linear factor in their fourth parts by the common contraction. Indeed the factor planes either both lie in the decomposable cubic contraction and therefore intersect, or both contain its unique linear factor. Their difference then has multiplication rank at most eight in degree one. This rules out a good cut.

If c<192 we have b≥112. A weight 32 on a nonstationary good cut would give c≥32+32+2·64, or c≥184 with z₁≥8 at rank eight, both impossible. Hence at least four cuts are stationary, giving b≥(4·96+3·64)/4=144>142.

If c≥192 we have b≤110, so at least one m<64. On that cut every C word weighs at least 48, giving at least 96 in each u level independently of the cut. A nonstationary good cut would require one level of weight at least 120, impossible since c≤204. Four stationary cuts already exceed the budget.

## The seven C records

The coupling space is the full span of u,z,a,b, and g is a nonzero alternating form on c,d,e. Write y=(e,c,d), p for the three free partners of x and h also for the bit coupled to u. Up to affine changes all seven have

    T=zab+u x·y,        q=T+x·p+uh+cd.

Indeed GL(3,2) is transitive on nonzero alternating forms of three variables. Let F(x)=zab and choose A with x·Ax=F(x)+F(Mx), possible since the difference has no constant and degree at most two by det M=1. Use x↦Mx+(1+u)(w+Mw), w=(1,1,1), y↦M⁻ᵀ(y+Ax) and p↦M⁻ᵀp. At u=0 the active point is fixed. At u=1 the correction x·Ax preserves T. This acts by inverse transpose on the quadratic form restricted to y. Remove extra quadratic terms involving x by shearing p, and those involving u by shearing h. Drop affine terms as before.

For the six masks n other than z, call the cuts ordinary. The checker verifies that the opposite differences have ranks (8,19) with unique factor z restricted to the cut. For n=z the ranks are (7,16). Thus a nonstationary ordinary cut with a word of weight 32 costs at least 56 in each opposite section by the same projection bound. A stationary ordinary cut costs c≥144. Indeed with all sections positive ΣFᵢ=X gives c≥160. With one zero, both opposite sections cost at least 56 by the nine-bit multiplication bound, and the remaining section costs 32.

First suppose c<192. Any nonstationary ordinary cut must contain a 32 since four weights of at least 48 cost 192. Its u level must have both weights 32 since 32+48+2·56=192. If all six ordinary cuts were stationary then b≥(6·96+64)/4=160, impossible with c≥144. Thus c≥176, b≤126, and at least five ordinary cuts are nonstationary. In particular there is a fixed u level of total weight 64 on which at least five masks split the word into two minimum quartics, supported on affine five-flats. No C section on any cut can vanish since that would imply stationarity, b≥(96+6·64)/4=120 and z₁≥8, impossible with c≥176.

Among five such masks choose n,n′,n+n′. They exist since translating five masks by a member must meet the set. The two masks n,n′ divide this support into four parts of 16 points each by the three balanced counts. Each is an affine four-flat. Their directions agree along rows and columns as the two parts of a five-flat, hence all agree. Denote the common direction by W. On this u level C has degree five with fifth part zabcd. Indeed the order-five coefficients of Y₁ vanish modulo eight by Walsh divisibility. Expanding the sign of q as a product of factors 1−2M for its monomials M, only the cubic zab paired with cd gives a fifth term modulo eight. Therefore every period annihilates z,a,b,c,d by contraction, in particular every direction of W. Our four parts project to four distinct x values. Their sum is zero since the five masks span the triple and are balanced. They form an affine plane, making a C section vanish on the cut by its normal, a contradiction.

Finally let c≥192. As above both u levels cost at least 96. At least five ordinary cuts are nonstationary since two stationary cuts give b≥(2·96+5·56)/4=118. No word there has weight 32 since 96+2·56>204. Thus at least three words have weight 48 on each such cut. One fixed u level has weight 96 and both words of weight 48, with another 48 opposite. By the common-factor argument each of the two fourth parts on this level has factor z. A weight-48 quartic is supported on two fixed linear levels, whose masks span its fourth-part factor plane by the Kasami–Tokura form. Hence its support has constant z. The support on this u level therefore satisfies

    z = αₙ (n·x) + βₙ

for at least five masks. If every αₙ=1 their differences span the triple as five masks cannot lie in an affine plane. This would force x constant, contradicting the two positive sections. Hence z is constant.

On the cut n=z one C section now vanishes and its neighbor has weight 96. The two opposite sections cost at least 48 each by ranks (7,16), hence each weighs at most 60. Here K=Γ(Pᵢ) for the zero section. All four fourth parts ignore both h and the free direction p_z coupled to z. For any of h,p_z,h+p_z all C sections except the 96 are invariant, since a nonzero quadratic or lower derivative costs at least 64. The derivative polar of the 96 word must therefore equal the sum of the four derivative polars. By the coupled-direction identities, summing Pᵢ with the relevant label slope gives respectively

    X=ab,      Y=ac+bd,      X+Y.

The last two have rank four. Thus in both these directions the derivative has weight exactly 96 on the quotient. The support is disjoint from both translates. The derivative along p_z is unbalanced with h in the radical of its polar, so is invariant along h. Each four-point fiber of h,p_z therefore has even support. Avoiding both p_z and h+p_z differences then forces invariance under h, contradicting X≠0. This eliminates the seven exceptional records and completes A through E.
