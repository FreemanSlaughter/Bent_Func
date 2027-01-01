# Excluding the last quadratic case at weight 1536

Continue with [the large-rank analysis](largecells11.md). We handle k=4 and l=0, the last possibility there. Thus if the eleven-bit parity T has rank two and weight 1536, the Boolean polynomial F=(X−2T)/4 mod 2 has **degree exactly three**.

Write T=x+y+xy and take F in the completed coordinates of that analysis,

    F=Q(u)+λ₀w+q(x,y),

where u has eight bits, Q is nonsingular quadratic, w has one bit and the xy coefficient of q is ν. Put h=(−1)^F, φ=Th, σ=(−1)^ν, D={T=0,F=1}, and δ=|D|/N, N=2048. Thus |D|≥240. The normalized Fourier absolute sum of φ is 24, so d≤46 by the earlier budget.

## Eliminating J

If the quadratic J=(Z−r)/4 mod 2 is nonzero, its weight is at least 512. A weight of at least 768 would cost 42 in d₁, in addition to 112δ≥13.125 in d₀. Thus J is the indicator of an affine nine-flat and has rank two.

Put P=(X−2T−4F)/8+TF mod 2, and write J'=(Z−r−4J)/8 mod 2. The two quartics P+J' and P+J'+1_D have leading terms the divided squares of F+T and F, respectively, by the coefficient calculation in largecells11.md. One underlying polar form has rank eight and the other ten. On each ten-flat their restricted ranks are at least six and eight respectively. The weight bounds there are at least 16·8=128 and 4·44=176, by partition into nondegenerate six- or eight-flats. For the first bound use the six-variable moment argument of ../spectral/degree9.md.

The complement of the nine-flat of J is three parallel nine-flats. Counting on their three pairwise unions yields a combined weight of at least 3(128+176)/2=456 outside J. This counts at most |D| on D, and counts twice at each of the remaining positions where P+J'=1. Each such point costs at least 192 in d₀ or d₁. Hence

    d ≥ 28 + [112|D|+96(456−|D|)]/2048 ≥ 51.25,

a contradiction. Thus J=0 and we use J'=(Z−r)/8 mod 2 henceforth.

## The missing cell

Extend φ to the sign Ψ=φ+σh·1_{T=0}. Its exponent is F+ν(1+T), of rank eight. The normalized Fourier absolute sum of Ψ is 16. Every normalized coefficient of X has magnitude at most 1/2. Consequently, using ρ≤1,

    d + 4σ E[1_{T=0} hX] = 4 E[Ψ X] + 2ρ − 4 ≤ 30.                 (1)

Set B=P+J'+(1+ν)1_D over the binary field. In both choices of ν, B now has divided-square top of polar rank eight and B+1_D of polar rank ten. Thus

    wt(B) ≥ 8·46 = 368,           wt(B+1_D) ≥ 2·232 = 464.

Here the bound 46 is the refinement in ../spectral/rank2.md. Denote the pointwise summand on the left side of (1) by L=d_X+d_Z+4σ·1_{T=0}hX. We claim

    L ≥ −64·1_{T=0} + 80·1_D + 144 B + 48 (B xor 1_D).            (2)

Off D, the last two terms sum to 192 B. On T=1 this follows because a one in P or J' costs 192. On T=0 off D, the values of X are 0,±8,±16. The term d_X+4σX is at least −64, and at least 160 when P=1 (then |X|=8). Also d_Z≥192 J'. These bounds prove (2) off D.

On D, (2) asks for at least 64+96 B. Here h=−1, X belongs to {±4,±12}, and d_X−4σX is at least 64. If J'=1 its cost suffices. If J'=0 and B=1 then P=ν, so σX belongs to {4,−12} by P=(X−4)/8 mod 2. In either case d_X−4σX is at least 160. This proves (2).

Averaging (2) now gives

    E L ≥ −16 + (80·240 + 144·368 + 48·464)/2048 = 30.125,

contradicting (1). This closes the quadratic case, including both values of λ₀. The remaining cubic case has not been excluded.
