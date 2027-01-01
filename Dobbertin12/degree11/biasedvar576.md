# Exclusion of the varying model at weight 576 for both biases

Use the [classification](vary576.md) with J=B+zL, L=x₁(1+x₂+⋯+x₇). We exclude t=992 and 1056. Details of the general comparisons used below are in [the 560 argument](b2scan.md) and [its simultaneous comparison](b2dual.md).

## Counts

Exactly as at 560, the polars of q₀ and q₀+L are nonsingular on ten bits and the two normals of L are orthogonal under the inverse polar of q₀. Normalize the even channel by translation and a common character as in [the switching argument](switch532.md). Write

    q₀=⌈wt(x)/2⌉−1 modulo two,  T=q=q₀+constant,  F=A+zM,
    M=L+ℓ,   R=q+M,   D=(X₁−X₀−4M)/8 modulo two,   K=A+M+D+LR.

Here ℓ is affine, A+B quadratic or lower. Put n,m,u equal to the ten-bit weights of q,M,R. Thus n,u are 496 or 528 and m is 256,512 or 768. Take

    Z* = (−1)^(q+q₀) (2⌈wt(x)/2⌉−5−4zL),   V=(Z−Z*)/8 modulo two,
    E = {(x,z) | z=L=1, wt(x)≤2},   H=V₀+V₁,   W′=wt(V+1_E on J=0).

The [template check](check_low576.py) gives Z*≡(−1)^q+4J modulo eight, with (−1)^q Z* equal to one on J=0 except for −7 on the four points E. As at 560, V is quartic or lower by the half-integral normalized Fourier coefficients of the template. The same [sum divisibility](linear11.md) gives D=H+Lℓ and K=B+Lq₀+H modulo words of degree at most two.

Define

    k=wt(A on q=M=0),   b=wt(K on q=M=1),   C=wt(K on R=0),
    d=wt(D on M=0),   I=wt(D on q=M=0),   i=wt(DA on q=M=0),   j=I−i,
    U=q(1−M)(−1)^A,   Δ=64|supp U|−4Σ(|hat U|−16)₊.

Thus j counts DK on q=M=0, and C=k+b+I−2i. The [paired estimate](switch532.md) gives

    P = 152n+63232−112·576−16m−96u
      ≥ 224(k+b)+192(d−i)+192W′+Δ
      = 224(C−j)+192d+32i+192W′+Δ
      ≥ 192C+32(k+b)+192W′+Δ.

The maxima of P are 27264,23168,19072 in increasing order of m. The [digit and restriction arguments at 560](b2scan.md) use only the above polar conditions and give Δ≥1024, k,b≥4 and k,b≥8 for m=512. The [level bound](aff528.md) gives C≥66 since the fourth part of K is the divided square of the polar of R.

## When W′≥32

At m=768 the last inequality already fails. At m=256 the possible masks of ℓ are 0,1,126,127 with constant one only at 126. For both choices of n, [the level scan](check_scan576.cpp) tests all A=B plus quadratic or lower words through

    k ≤ (P−6144−1024−224·4)/224.

Every candidate fails 224(k+4)+Δ≤P−6144. In mask order the counts before this last test are 8,0,20,4 for n=496 and 0,2072,280,40 for n=528. The scan uses [the 6+4 split](check_aff528.cpp), enumerating 32768 common quadratic parts, assigning slopes on an affine basis of the sixteen labels, bounding the remaining contributions by absolute correlations and trying all quadratic label signs up to a common negation. The cap is below half the counted set.

At m=512 only n=528,u=496 has enough budget. We need

    max(224(k+8),12672+32(k+8))+Δ ≤ 17024,

hence k≤63. Use the [twelve-position permutation reduction](b2scan.md) on (x,parity x,0) modulo complementation, with blocks {1,12}, {2,…,7}, {8,…,11}. Complementation changes B by q₀, so the change under any such permutation is q₀ times a linear form. On q=0 it can be absorbed by an affine correction and on q=1 the residual character preserves Δ. The [orbit calculation](check_masks576.py) leaves 23 masks. On M=0 fixing the normals of L gives four parallel seven-flats whose offsets form an affine basis in the quotient, since the four product values sum to one. [The scan](check_sw576.cpp) tests all 2²¹ common quadratic parts and four independent slopes, choosing the best constants for k. At each frequency on the common direction space the eight extensions give all eight sign patterns up to global negation, so Δ is independent of those constants. The least left side seen is 19200.

## When W′≤31

Label the core by (x₁,x₂+⋯+x₇), numbered 0,1,2,3 in binary order. In common coordinates on the four eight-flats the B weights are 44,48,72,68. Off label 2 the cost includes at least the weight of H outside B. On labels 0 and 1 together, B descends to the eight-bit weight-46 word by [the pair quotient](split10.md) for positions 1 and 12. Adding any cubic or lower word cannot decrease its weight of 92, by applying the [eight-bit minimum](quartic8.md) on two transverse slices. Thus the sum of H weights on these two labels is at most 2W′≤62. The common cubic part vanishes by the minimum 32 on each, and the two restrictions vanish by the quadratic minimum 64.

On label 3 any nonzero H weighs 64,96 or at least 112. The latter would cost at least 44. The first two possibilities have support a six-flat or a symmetric difference of two six-flats by the quadratic normal form. Each of the 43180 six-flats meets B there in at most 32 points by the [checker](check_low576.py). Both possibilities therefore cost at least 32. Consequently H=Lα for affine α. On label 2, J=0 specifies z=B, so W′ counts V₀+BH+1_E there with E projected to eight bits. Only E contributes to the binary Gram matrix on affine evaluations since the other terms have degree at most five. This matrix has rank four by the checker, so W′≥4.

On M=0, substituting ℓ for L makes D quadratic or lower. Translate R to Q=q₀+L plus the bit [u=528]. Translation of the fourth part of K introduces in degree three the polar of R times a linear form, by contraction of its divided square. Remove this by adding R times that form to K. This leaves C unchanged and modulates signs on R=1 by a character.

Modulo quadratic terms in K, the slope of α is taken modulo the two normals of L. Permuting coordinates 2 through 7 and 8 through 10 leaves masks 2(2ʳ−1)+128(2ˢ−1) for 0≤r,s≤3. The [same level scan](check_scan576.cpp) tests all K=B+L(q₀+α) plus quadratic or lower words through C=113 at u=496 and 110 at u=528. Below 89 it finds only 66 or 86. For C=66 only mask zero and u=496 occur, with two words. The nonconstant indicator transform of K(1+R) then has absolute peak 26. For C=86,u=496 the sum of the largest sixteen magnitudes including the constant is less than 37·16.

If d=0 we need 224C+Δ≤P−768, covered by these caps. On M=0,R=1 the signs of K and A differ by a character because L=ℓ there. Thus the checker computes Δ with K, testing all 2048 choices of M=L plus affine, recovering n as wt(R+M) and skipping only masks excluded by the budget. Only C=66 survives.

## Positive d

Write D=δ on M=0 with δ quadratic or lower. Use the [small correction bounds at 560](b2dual.md).

* At m=256 the three parallel eight-flats where M vanishes would each cost at least 64 if the common quadratic part were nonzero. Otherwise d is a multiple of 128, forcing d=128 supported on one seven-flat. There the rank of q is at least four, so j≤I≤80. This forces C≤84, hence C=66. Averaging its indicator transform on the seven-flat gives j≤(66+7·26)/8=31 and 224(C−j)+192d exceeds P.
* At m=768 the zero set of M is an eight-flat, so d=64 or d≥96. The latter fails using C−j≥b≥4 and W′≥4.
* At m=512 the two quadratic sign sums of δ and δ+M give d=64 or d≥128 as at 560. The latter exceeds the budget.

At d=64 the support of (1+M)δ is an affine six-flat by the quartic minimum. The rank of q there is at least two, so j≤I≤48. Hence C≤88, and C≤74 for u=528. In the case C=86,u=496 the sixteen-transform estimate gives j≤36, impossible since 224·50+192·64+768+1024>23168.

## Last comparison

It remains to exclude C=66, d≤64. Put Y=B+Lq₀+⌈wt(x₂,…,x₇)/2⌉ modulo two. The [checker](check_dual576.py) verifies wt(Y on Q=0)=66. Thus Y,Y+Q exhaust the two words at mask zero. Write R(x)=Q(x+h) and s(x)=Q(x+h)+Q(x)+Q(h)+Q(0). By the translation calculation above,

    K(x)=Y(x+h)+R(x)(s(x)+ε)

for a bit ε. Apply the [simultaneous comparison](b2dual.md) with g=4q(1−M)(−1)^(K+L). Changing ε only negates g. Normalize Z by the common sign so its residues are (−1)^q₀+4J modulo eight. Off L the slices agree modulo sixteen since H vanishes there.

The checker verifies the local even inequality, giving a lower bound of 224·66+112 wt(M on q=0)+144 wt(q on M=0)−32·64 on the sum of 512+136q−X₀²−X₁²+g(X₀+X₁). Multiply by the supplied positive scale l and add the pointwise minima of l(510−Z₀²−Z₁²)−f(Z₀+Z₁) over the odd residues and bounds just described. Subtract Σ max(l|hat g|,|hat f|). The result must be at most l(136n−2048) by Parseval and the complementary transform supports as at 560.

Group s by counts on {1}, {2,…,7}, {8,…,10}, permuting within each block. Each [certificate](check_dual576.json) gives l and the integer values of f indexed by weights on the selected and remaining positions in each block, in this order with the final group varying fastest. For the 56 slopes and both biases the minimum scaled excess is 20276. This excludes every case.

Run in the degree-eleven directory with NumPy 2 and assertions enabled.

    python3 check_low576.py
    g++ -O3 -std=c++17 check_scan576.cpp -o /tmp/scan576 && /tmp/scan576
    g++ -O3 -std=c++17 check_sw576.cpp -o /tmp/sw576
    python3 check_masks576.py | /tmp/sw576
    python3 check_dual576.py
