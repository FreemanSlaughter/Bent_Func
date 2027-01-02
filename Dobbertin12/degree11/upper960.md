# Excluding cubic weight 968

Take the notation and [bounds through 968](upper968.md). We prove **w≤960**. At w=968 those bounds require p=512, rank Ξ two and c in {94,96,98}. There is a contradiction in all three cases. The key is to count the three derivatives along the plane V=im Ξ and then use the degree-four terms of the two smallest ones.

## Averages over three classes of normals

Write F for the unnormalized Walsh transform of the indicator C. For each of the three nonzero directions hᵢ in V let Gᵢ be the 512 normals a with Ξa=hᵢ, and let Mᵢ be the mean of F² on Gᵢ. Let Eᵢ be the binary difference of C along hᵢ on the ten-bit quotient, of weight dᵢ. These dᵢ are local weights, separate from the spectral defects. The argument at the end of [the preceding note](upper968.md) shows that none of the differences can vanish. Indeed a vanishing difference would make the phase derivative constant on every hyperplane with normal in Gᵢ by the local implication. The phase derivative itself cannot be constant by the spectral bound there. By degree at most five, either dᵢ=32, with Eᵢ the indicator of an affine five-flat, or dᵢ≥48.

For {i,j,k}={1,2,3}, Parseval for the difference of the integer indicators gives

    2dᵢ = Mⱼ+Mₖ,     Σ dᵢ = Σ Mᵢ.

Every pair of normals from different classes pairs to one under Ξ. Thus each of their four sections contains at least 20 points of C. In particular |F(a)|≤c−80 on the three classes. For a∈Gᵢ let s be the sign of F(a), with either choice at zero. Splitting the lighter hyperplane again gives

    |F(b)−s F(a+b)| ≤ c−80−|F(a)|     for all b∈Gⱼ.                 (1)

Call a large when |F(a)|≥c−88. Its lighter side has weight at most 44. At weight below 44 the local implication in [the preceding note](upper968.md) applies. At weight 44 the restricted coefficients for all b nonzero on hᵢ have magnitude at most four. By Parseval on that ten-flat, the derivative has weight at most 32, hence either zero or exactly 32 by degree. Thus a large normal has one of two properties.

* The restricted derivative is zero. As in the local implication, the phase derivative is then constant on that hyperplane. There are at most three such normals per class.
* The restricted derivative is nonzero. Then |F(a)|=c−88 and (1) is an equality for every b∈Gⱼ by the same Parseval bound. The weight of Eᵢ on the corresponding quotient hyperplane is 16.

Suppose dᵢ≥48. In the second alternative the magnitude of the indicator coefficient of Eᵢ is dᵢ−32. By degree dᵢ is even. For dᵢ≥50, Parseval bounds the count by

    dᵢ(1024−dᵢ)/(dᵢ−32)² ≤ 50·974/18² < 151.

At dᵢ=48 the [Kasami–Tokura form](cubicfactor.md) is a product of three independent affine factors with a quadratic of rank four and weight six on four further bits. The indicator therefore has exactly 15·8=120 coefficients of magnitude 16. Thus at most 150 normals per class take the second alternative.

All F(a) are congruent to c modulo four by evenness of hyperplane weights. With t=c−88, if dᵢ≥48 we have

    512 Mᵢ ≤ 359(t−4)² + 150 t² + 3(t+8)².

If all dᵢ≥48, this already fails at c=94 and 96 by summing. At c=98 it also fails if the second alternative never occurs, using 509·6²+3·18² in place of the right side. Otherwise fix a in the second alternative. Apart from at most six exceptions, both magnitudes at b and a+b are in {2,6,10}. Their signed difference in (1) has magnitude eight, so one of them is two. In the sum of the three bounds above we can therefore deduct at least 506·(6²−2²). This leaves less than 512·3·48. Consequently at least one dᵢ equals 32.

## A common zero second difference

Take a basis of V with the first direction of weight 32. Write the phase polynomial in coordinates z,t along this basis and nine remaining bits x as

    q=f(x)+z l(x)+t m(x)+zt n(x),

where f,l,m,n have degrees at most 3,2,2,1. Denote their respective top parts by R,P,Q,L, allowing zero. Since the two label normals pair to one, R^[3] is nonzero. The sixth part of C is D=A^[2], so the fifth part of E₁ along z is

    PR + t K,       K=PQ+LR,

with products of forms exterior. This fifth part is a simple volume by the minimum weight of E₁. If K≠0, a shear replacing t by t plus a linear function of x makes the volume tK. Indeed four independent factors can be chosen on x and the fifth with t coefficient one. In the new coordinates R^[3] is still nonzero because the new two label normals still pair to one. Thus PR=0 gives P=0 by the injectivity argument of [the local implication](upper968.md). Now K=LR cannot be a nonzero volume. Otherwise restricting R to ker L would give a single triple, so R would be the sum of that triple and a multiple of L, impossible for R^[3]≠0. This proves K=0.

The indicator of an affine flat uses exactly the coordinates of its top volume. Hence E₁ ignores t. Equivalently Δ_zΔ_t C=0, so C is affine on each four-point V fibre. In particular the three partial transforms on a fibre at the nonzero characters of V have disjoint supports as functions of the fibre index. Averaging F(b)F(a+b) over b in Gⱼ therefore gives zero by orthogonality on the nine-bit quotient. The mean square on the left of (1) is exactly 2dᵢ. Thus

    |F(a)| ≤ c−80−√(2dᵢ).

If only one dᵢ equals 32, on the other two classes |F|≤c−92 by the congruence modulo four. For c=94 or 96 this contradicts Mⱼ+Mₖ=64. For c=98 the other two classes have magnitudes in {2,6}. There must be a magnitude ten on the first class since otherwise Σ Mᵢ≤108<32+2·48. For such a normal, (1) has bound eight, reached everywhere by its mean square. So the two other magnitudes at b and a+b are two and six in some order, giving Mⱼ+Mₖ=40. This contradiction proves that two directions have minimum weight.

## The two minimum directions

Take these as the directions z and t. Thus PR and QR are nonzero simple five-volumes. The equality K=0 still holds. The part of A^[3] involving both labels is PQR+LR^[2]=0, since Ξ has image V. As PQ=LR and R∧R=0, we get LR^[2]=0. The six-form R^[2] has no linear factor by [the nine-flat argument](../spectral/cubic.md), so L=0 and PQ=0.

We need two consequences of the integer lift. In each formula only the indicated degrees matter. Since Y₁ has no coefficients of order five or more modulo eight, the relevant terms of C come from the sign of q. With n constant, the difference in both z,t has degree-three part

    (lm)₃+nR,

where lm now denotes the Boolean product. Indeed the sign is the product of the four signs in the displayed decomposition of q. In its zt coefficient modulo eight, the term −2n is constant, and division of the remaining terms by four gives lm+n(f+l+m) modulo two. Since PQ=0, lm has degree at most three. For the single difference along z at t=0 the fourth part is

    (lf)₄ + Γ(P).

To see this, the sign difference is −2l(1−2f), using binary values for l and f. In the integer multilinear expansion of l the order-four coefficients divided by two give Γ(P), the divided square of the polar, by the integer XOR expansion. The analogous formula holds along t. In particular if a phase derivative is affine of slope ν and the corresponding correction derivative ignores the other free bit, its fourth part on x is νR provided the slope uses only x.

Now P and Q are distinct. Otherwise the two minimum derivatives, viewed on x, would be parallel four-flat indicators with equal top PR=QR. They cannot coincide since their sum would vanish. The two distinct parallel four-flats are disjoint. Their sum, the derivative along the third direction, is therefore a five-flat indicator on x with nonzero simple fourth part. Change the basis of V to make this the first direction. Then P=0, and (lm)₃+nR=0 from the zero second difference. As l is affine, (lm)₃ is a multiple of a linear form, so n=0. The fourth part of the third derivative would now be νR, impossible for a nonzero simple volume by the argument for K.

Neither P nor Q has rank at least six. Indeed the kernel of multiplication by such a P on two-forms is its own span. In paired coordinates the coefficients containing no whole pair vanish by adjoining an unused pair, and the coefficients on whole pairs agree by taking each two pairs. This would give Q=P.

Nor can P have rank four. Let U be its four-dimensional space of covectors and choose a complement. Every term of R has at least one U factor. Otherwise the component of PR with exactly two U factors would be the tensor of P with a nonzero triple on the complement. For a simple volume the component of least U degree is a tensor of simple volumes, by choosing a basis of its factors starting with a basis of their intersection with U. This contradicts rank four. Now the component of PR with three U factors is zero or a single tensor. Multiplication by P maps U isomorphically to the three-forms on U. It follows that the component of R with one U factor has the form aD′ for one linear form a in U. In a basis starting with a, three disjoint triples of R could use this factor at most once and must therefore use at least five U coordinates. This is impossible. The same argument applies to Q.

Hence P=ab and Q=ac′ with independent linear forms a,b,c′, since the two simple forms are distinct and PQ=0. In the remainder denote c′ by d. The identity (lm)₃+nR=0 gives n=0 since the cubic top of lm only uses a,b,d and the two affine slopes, whereas R^[3]≠0. Examining abd and then ab or ad times any outside coordinate in (lm)₃=0 yields

    l=ab+affine(a,b,d),    m=ad+affine(a,b,d),    l_b+m_d=1.

The last two subscripts are coefficients of linear monomials.

Split off a,b,d from the nine coordinates and write

    R=R₀ + a Rₐ + b R_b + d R_d + ab R_ab + ad R_ad + bd R_bd + abd R_abd

on the remaining six coordinates. The triples R₀+dR_d and R₀+bR_b are simple and nonzero because PR and QR are simple. In either case below, choose two of the remaining six coordinates g,h such that the coefficient of agh is one, there is no bgh or dgh term, and the two top volumes PR,QR omit g,h.

* If R₀=0, R_b and R_d are simple pairs. Since R^[3]≠0 we have Rₐ R_b R_d nonzero. Choose the two simple pairs as the first four coordinates and take g,h to be the last two.
* If R₀≠0, it is a simple triple and both R_b and R_d are supported on its three-space. Indeed any extension of a simple triple by terms in one extra coordinate uses only its original three factors and that coordinate. A partition contributing to R^[3] must now use R₀, aRₐ and bd R_bd. Terms using R_b or R_d either overlap R₀ or require R_b R_d, which vanishes. Choose the factors of R₀ as the first three coordinates and R_bd as the fourth. Take g,h to be the last two.

Both minimum derivatives on x are independent of g,h since their top volumes PR,QR omit g,h. Let λ denote the coefficient of gh in f. In the single-difference formula the coefficient of abgh is

    0=1+l_b+λ.

Indeed the product ab·agh accounts for the one, b·agh for l_b, and ab·gh for λ. There is no bgh term. Similarly 0=1+m_d+λ. This contradicts l_b+m_d=1.

Run [check_upper960.py](check_upper960.py) with Python 3.10 or later and assertions enabled to reproduce [the numerical checks](upper960_checks.txt). They check the inequalities, the Walsh multiplicities for the weight-48 normal form and the final coefficient comparison.

## Additional restrictions at weight 960

Only two spectral types remain at w=960. In the even type with p=512 we must have

    c ∈ {100,102},   d₀ ∈ {424,426},   b ∈ {4,6}.

Indeed d₀≥424, so c≤102. The preceding argument ruling out 94,96,98 works unchanged since d₀+d₁>448, and [the earlier restriction argument](upper968.md) excludes smaller c. Thus d₁≥75 gives d₀≤426, yielding the stated bound on b.

In the even type with p=0 we must have

    c ∈ {70,72,74,76},   d₀ ∈ {422,424,426},   b=0.

Here d₀≥422, so d₁≤58. The empty hyperplane argument in [the preceding note](upper968.md) applies without change, except that for zero restricted top the allowance for Y₁=r is ten instead of four, still below sixteen. The normalized Fourier bound still contradicts d₀≥422. With full affine span and c≤76, a linear factor of D would again give two minimum sections since 32+48>76. With no linear factor the same rank bound gives c≥70. Hence d₀≤426 and b≤6. Since Ξ=0, the word of weight b has degree at most eight, forcing b=0.

Finally consider p=1024 with Ξ=0. Then d₁≤416−7·422/8<47 so c≤62. Full affine span is impossible as above. On an empty hyperplane the previous argument applies, with a slack allowance of 172 instead of 88. The quadratic section case already gives slack at least 192. For at most seven effective variables, improve the previous slack bound by using both coefficients of each pair. Since δ at x is at least max(x−2,0)²−1, convexity and the mean of |u±v| being at least |u| give

    δ₊+δ₋ ≥ 2(|u|−2)²−2 ≥ 3u²/8   for |u|≥4.

These terms carry squared mass at least 512, so total slack is again at least 192. This excludes p=1024, and the other types were excluded in [the preceding note](upper968.md).
