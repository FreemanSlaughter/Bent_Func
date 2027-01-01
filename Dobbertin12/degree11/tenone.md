# Biased T with constant-one derivative of F

Use the [rank-ten setting and coordinates](tenzero.md), again with w=464, 520 or 528. We exclude F=A(x)+z, where x is the ten-bit core and z the radical variable. Write n=t/2=496 or 528. Since F switches with z, h=1024−n. Above the initial charges 112(w+h)+256 the available allowance in the [unshifted estimate](allranks.md) is

    136n+63488−112(w+1024−n)−256.

We keep three additional charges, one in each of the active X defect, the Z defect, and the loss in the correlation of Z with r.

## Loss in the correlation

Use normalized transforms on eleven bits. On frequencies (a,0) write the transforms of r and Z respectively as s(a)/32 and s(a)(1−δ(a))/2. Here s is a sign and δ has values 0,1,2. Write e=Σδ. Then ρ=(1024−e)/64, so the correlation loss is 64e.

On each core point in the support of B=J, the two values of (17−rZ)/4 are positive odd integers by the residue and magnitude constraints. Their sum is

    1/2 + (1/4) Σₐ δ(a) s(a) r(x) (−1)^(a·x)

by Walsh inversion in the z average. It is at least two, hence 6 wt B ≤ Σ δ D for the signed transform D of [the ten-bit calculation](quartic10.md). Using δ≤2 and the positive tails there gives

| w | Upper bound for Σ δ D | Lower bound for e |
| ---: | --- | ---: |
| 464 | 12e | 116 |
| 520 | 32e+96 | 46 |
| 528 | 44e+96 | 34 |

## Coupled parities

Along z write ΔX=X(x,1)−X(x,0)=4+8D₀ and ΔZ=8D₁. These forms follow from the residues since F switches while T and J ignore z. The reductions of D₀,D₁ modulo two are cubic or lower, with D₀+D₁ quadratic or lower by divisibility of order-four coefficients of X+Z by sixteen. On T=1 the sum modulo two of the two active parity bits (X−2(−1)^F)/8 is

    E=A+1+D₀.

Thus each one of E on this level costs at least 224 in the active X defect. The top of E is the divided square. The [degree-six bound](allranks.md) applied to TE gives at least 66 such ones. Together with the correlation loss this already exceeds the allowance when n=496.

For n=528 consider D₁ modulo two. If nonzero it weighs at least 128. On B=0 every D₁ one forces at least one parity error (Z−r)/8 modulo two, costing at least 192. There are at least

    (128+232−wt B)/2

such ones since B+D₁ has the same fourth part and therefore weighs at least 232. This exceeds the remaining allowance in every row.

If D₁ vanishes then D₀ is quadratic or lower. Hence E differs from B by a quadratic or lower word. The [eight-bit section check](check_tenzero.cpp) for the opposite level, using n=496 there, gives the exact minimum of wt(TE) in this larger family. Indeed its cutoff and tests before the active spectral bound list every quadratic correction below or at the cutoff, and the minimum is attained within it.

| w | Allowance at n=528 | Minimum wt(TE) if D₁=0 | Charge including 64e |
| ---: | ---: | ---: | ---: |
| 464 | 27520 | 66 | 22208 |
| 520 | 21248 | 86 | 22208 |
| 528 | 20352 | 90 | 22336 |

The last two rows are impossible.

## The exceptional first row

Here T=1+σ₂ and B=1+σ₃+σ₄. The active parity charge leaves at most 12736 for the correlation loss and the Z defect above baseline. Thus 116≤e≤199 and the latter defect is at most 12736−64e. Set v=wt x, b=v mod 2, d=v+b−5 and Z′=(−1)^b Z. Then Z′≡d modulo eight by direct substitution. Put H={x: v=0,9,10}, of size twelve. Let V=(Z′−d)/8 modulo two, of degree at most four by the integer Walsh expansion.

Outside B any V one costs at least 192 in extra defect. On B outside H we have |d|=3, and a V one requires rZ=5 or −11. The former costs 128 in extra defect. For the latter, (17−rZ)/4 exceeds one by six. By summing the correlation formula above on B the total excess is at most 3e−348. Hence

    wt V ≤ 24 + (12736−64e)/128 + (3e−348)/6 = 65.5.

The quartic minimum 128 forces V=0. Now 1+(Z′−d)/16 modulo two has degree at most five. Every one requires Z′=d by magnitude and hence costs at least 128 in extra defect, since rZ is then 1, −3 or 5. Its weight is at most (12736−64·116)/128 < 64, so it too vanishes. Consequently rZ=−11 on both slices throughout H.

Let D_H(a)=s(a) Σ_{x∈H} r(x)(−1)^(a·x). The correlation formula now gives Σ δ D_H=12·54=648. But D_H takes 10, −6 and 2 with multiplicities 12, 220 and 792. This can be checked by summing the ten-bit quadratic sign and the same sign restricted to H against a character of weight j=0 through 10. For each index weight v the character sum is the coefficient of y^v in (1−y)^j(1+y)^(10−j). Hence Σ δ D_H≤2e+8·24≤590, impossible.
