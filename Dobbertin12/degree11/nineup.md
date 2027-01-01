# Degree nine: the upper bound as a function of the cubic part

Continue the [genuinely cubic phase](../spectral/cubic.md) in degree nine with its notation: Y₀, Y₁, T, q, r=(−1)^q, the common cubic part A of T and q, w=wt T, ρ=rY₁ ∈ {−7,−3,1,5,9}, v=(sign f(x,0)−sign f(x,1))/2 with Y₁=hat(v)/4 and m=wt(v)=1024+d0/2, and H=(Y₁−r)/4 mod 2. Write Ξ for the alternating two-form dual to the nine-form A^{[3]}, and 2k for its rank.

**Result (computer-verified, exact certificates).** In every case w≤1008, which removes 1016 from the [frontier](progress640.md). More precisely:

| case | invariant | w at most | previous |
|---|---|---:|---:|
| odd, A^{[3]}=0 | k=0 | 888 | 1016 |
| odd | k=1 | 888 | 1008 |
| odd | k=2 | 928 | 1008 |
| odd | k=3 | 968 | 1008 |
| odd | k=4 | 992 | 1008 |
| odd | k=5 | 1008 | 1008 |
| even, A^{[3]}=0 | p=0, 1024, 2048 | 1008, 984, 816 | 1008, 984, 816 |
| even, A^{[3]}≠0 | p=512 | 1008 | 1008 |
| even, A^{[3]}≠0 | p=768, 896, 960, 992 | 968, 944, 936, 928 | same |
| even, A^{[3]}≠0 | p=1024, 1056, 1088, 1152, 1280, 1536 | 920, 920, 912, 904, 880, 840 | same |

Here odd and even refer to the residue of the Walsh coefficients of r modulo 32, and p is the number of coefficients that are 32 modulo 64 in the even case, as in cubic.md. The column "previous" is what the inequalities of [cubic.md](../spectral/cubic.md), [minimum.md](../spectral/minimum.md), and [odd.md](../spectral/odd.md) give with the same floors for wt H. The even rows only restate them. The new content is the odd case.

## The second digit in the odd case

Suppose hat(r)≡16 mod 32 at every frequency. Expand the character as a product of factors 1−2aᵢxᵢ. This writes hat(r)(x)=Σ_I c_I x^I as an integer multilinear polynomial with c_I=(−2)^{|I|} S_I, where S_I is the sum of r over the flat aᵢ=1 for i in I. A sum of signs of a polynomial of degree at most three on a flat of dimension d is divisible by 2^⌈d/3⌉, as recalled in cubic.md. Hence c_I is divisible by 64 for |I|≥3 and by 32 for |I|=1,2. Therefore

    hat(r)(x) ≡ hat(r)(0) + 32 ξ(x)   mod 64,

where ξ is a Boolean quadratic form without constant term. Its polar coefficient at {i,j} is S_{ij}/8 mod 2, the parity of the number of partitions of the complementary nine coordinates into three monomials of A. This is the coefficient of A^{[3]} there, by the same count as in the even case of cubic.md. So the polar form of ξ is Ξ.

Put h=hat(r)/16, an odd integer at every x, and h₀=h(0). For odd n let χ(n)=1 if n≡1 mod 4 and χ(n)=−1 otherwise. Then χ(−n)=−χ(n), and the congruence says

    χ(h(x)) = χ(h₀) (−1)^{ξ(x)}.

The sign of hat(r) is therefore tied to its magnitude: sign(h)=χ(h₀)(−1)^ξ χ(|h|).

The Walsh transform of (−1)^ξ has absolute value 2^(11−k) on 4^k frequencies and vanishes elsewhere, so its absolute sum is 2^(11+k).

**Row S (self-correlation).** Σ_x hat(r)(x)(−1)^{ξ(x)} = Σ_a r(a)·hat((−1)^ξ)(a) has absolute value at most 2^(11+k). The left side is 16χ(h₀) Σ_x |h(x)| χ(|h(x)|), because hχ(h)=|h|χ(|h|). Hence

    | Σ_x |h(x)| χ(|h(x)|) | ≤ 128·2^k.

**Row Λ (correlation of v).** Σ_x v(x)(−1)^{ξ(x)} = 2^(−11) Σ_a hat(v)(a)·hat((−1)^ξ)(a), and |hat(v)|=4|Y₁|≤36. With s=v·sign(hat(r)) ∈ {0,1,−1} the left side is χ(h₀) Σ_x s(x)χ(|h(x)|). Hence

    | Σ_x s(x) χ(|h(x)|) | ≤ 36·2^k.

Both rows constrain the joint distribution of the magnitude |h| and the agreement sign s. They contain no free sign. In the even case the analogous statements, for the quadratic digit hat(r)/32 mod 2, keep the sign of hat(r) as a free variable. Added to the program below they change no optimum (command evensign of the generator, floating point).

## The linear program

Count positions by local states. On the frequency side a state is (Y₀,ρ), with Y₀ even in [−8,8]. On the spectral side of r a state is (x,s), where |hat(r)|=16x with x odd in the odd case and |hat(r)|=32x in the even case. Each side has 2048 positions. The rows are:

* Parseval, Σ(Y₀²+ρ²)=2¹⁸, and Σx²=2²²/16² or 2²²/32².
* Σρ²=128 Σ|s|, which is wt(v)=Σ Y₁²/128.
* Σρ=4Σsx in the odd case and 8Σsx in the even case. This is Σ_a r Y₁=Σ_x v·hat(r)/4.
* At least one position has Y₀=0, by balance.
* At least h positions have ρ ∈ {5,−3}. These are the ones of H. Here h=80 when A^{[3]}≠0 (cubic.md), h=68 in the odd case with A^{[3]}=0 (odd.md), and h=48 otherwise (minimum.md).
* Rows S and Λ in the odd case, with the given k.
* The number of odd x equals p in the even case. By cubic.md, p is 0, 1024, or 2048 when A^{[3]}=0, and otherwise 1024 or 1024±2^(10−k) with k≥1.

The objective is the number of positions with Y₀≡2 mod 4, which is w. The optimum is rounded down to a multiple of eight, and in the odd case with A^{[3]}=0 to a value that is 8 modulo 16, by odd.md.

Without rows S and Λ this program returns exactly the bounds of the earlier notes, for instance 1011.27 in the odd case with h=80 and 1034.78 with h=68. The effect of the two rows (floating point, command ablate of the generator):

| k | h | neither | Λ only | S only | both |
|---:|---:|---:|---:|---:|---:|
| 0 | 68 | 1034.78 | 964.78 | 1009.52 | 889.80 |
| 1 | 80 | 1011.27 | 946.08 | 992.46 | 888.49 |
| 2 | 80 | 1011.27 | 953.56 | 1002.21 | 932.90 |
| 3 | 80 | 1011.27 | 968.52 | 1011.27 | 968.52 |
| 4 | 80 | 1011.27 | 998.44 | 1011.27 | 998.44 |
| 5 | 80 | 1011.27 | 1011.27 | 1011.27 | 1011.27 |

## Limits

Three cases sit at the old value: the odd case with rank Ξ=10, the even case with p=512, and the even case with A^{[3]}=0 and p=0. In the first the two new rows are slack. For p=0 the optimal spectral profile is |hat(r)|=64 on 1024 frequencies and zero elsewhere, with v equal to the sign of hat(r) on that support. For p=512 an optimal profile uses the magnitudes 0, 32, 64, and 96. The program cannot tell these profiles from the spectrum of an actual cubic sign.

In the first two of these cases the bound is w≤(16/7)((8/7)(448−3h/4)−1), and for p=0 it is w≤(16/7)(479−3h/4). Thus w drops by 1.96, respectively 1.71, per unit of the floor h. To reach 650 through h alone one would need h near 260. The other lever is the spectral budget, the largest value of Σ v·hat(r) over functions v with values 0,±1 and support m. The program only knows the sorted magnitudes of hat(r) and the two rows above. A bound on that correlation that uses the position of the support of v, or the third digit of hat(r), would be new input.

I did not find a cubic in the odd case with A^{[3]}=0 among the random cubics of the self test or in a short annealing search. Whether that case is empty is open. The bound 888 holds in it regardless.

## Verification

    bash nineup_verify.sh          # standard library only, about two seconds
    bash nineup_verify.sh --gen    # also regenerates nineup.json, needs numpy, scipy, highspy

[nineup_check.py](nineup_check.py) reads [nineup.json](nineup.json). For each case it forms the integer combination of rows and checks at each of the 45 frequency states and each spectral state that the combined coefficient is at least the scale at a state with T=1 and at least zero elsewhere. The bound is the combined right side divided by the scale. The certificates come from [nineup_gen.py](nineup_gen.py), which solves the optimal basis system exactly. Each certified value equals the floating-point optimum to 10⁻⁶.

The self test builds 224 polynomials of degree three on eleven bits with 3 to 80 cubic monomials, computes their Walsh transforms, and checks by brute force: the residue modulo 32 is constant, the second digit is a quadratic form, its polar form is dual to A^{[3]}, the absolute sum of its sign transform is 2^(11+k), the sign rule for χ, row S, and the identity and bound behind row Λ for a random v. The sample contains the odd case with k=1,…,5 and the even case with k=0,…,5. It also feeds six corrupted certificates to the checker, which rejects all of them. The [transcript](nineup_checks.txt) records both commands.
