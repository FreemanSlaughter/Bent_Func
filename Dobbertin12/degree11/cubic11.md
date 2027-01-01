# A restriction on the remaining cubic case

Use the notation of largecells11.md for T=x+y+xy, now allowing F to be cubic. In particular J=(Z−r)/4 mod 2 satisfies F+J=U with U quadratic. The preceding exclusions imply F and J both have degree exactly three. We prove

    256 ≤ wt(J) ≤ 976.

In the original Walsh magnitudes this counts the occurrences of 12, 20, 44 or 52 on the odd half of W/4. Indeed rZ can be −15,−11,−7,−3,1,5,9,13,17. The bit J is one precisely at −11,−3,5,13. The normalization multiplies the spectrum only by signs.

The lower bound is the cubic minimum distance. If the upper bound fails, the weight is at least 984 since cubic weights on eleven variables are divisible by eight. Thus d₁≥112·984/2048=861/16. We shall only use

    d₀+d₁=4 E[φ X]+2ρ−4,     ρ=E[rZ]≤1,     M=1024+4(d₁+1−2ρ),

where φ=T(−1)^F and M counts nonzero normalized Fourier coefficients of X, each of magnitude 1/2. Put D={T=0,F=1}.

## If D has at least 96 points

Cauchy gives d₀+d₁≤√(3M)+2ρ−4 since E[φ²]=3/4 and E[X²]=M/4. This bound increases in ρ, so

    d₀ ≤ √(3060+12d₁)−2−d₁ ≤ √(3060+12·861/16)−2−861/16 < 43/8.

This contradicts d₀≥(112·96+256)/2048=43/8 from D and the origin.

## If D has fewer than 96 points

The cubic minimum and weight gap on the nine-dimensional zero cell imply D is empty or an affine six-flat. On every index cell F has the same homogeneous cubic part in the nine internal variables. Consequently its restrictions are quadratic if D is empty. Otherwise in suitable common coordinates they are a single cubic monomial plus terms of degree at most two.

If D is empty every unnormalized Walsh coefficient of φ is divisible by 32, by the quadratic formula on the three active nine-bit cells. If D is a six-flat the coefficients are all divisible by 16, and all have the same residue modulo 32. Indeed on nine bits the expansion of a sign with just one cubic monomial gives a sum divisible by 16. The same holds on any affine eight-flat, since the restricted leading cubic is zero or decomposable. In either dimension, choose coordinates with at most one cubic monomial. A product of k≥1 distinct monomials covers at most 2k+1 coordinates and has coefficient divisible by 2^k, proving the divisibility. The difference of any two Walsh coefficients on a cell is twice such a sum on an eight-flat, up to sign. Multiplying cell contributions by signs from the index frequencies preserves the residue modulo 32.

If the coefficients are divisible by 32, put x=|hat(φ)|/32. Parseval gives ∑x²=3072. On the M frequencies used by X we have 3x≤x²+2 by integrality, giving

    4 E[φ X] ≤ (3072+2M)/96,
    d₀ ≤ 205/4 − 11d₁/12 ≤ 123/64 < 2.

If instead they are all 16 modulo 32, put x=|hat(φ)|/16. Now ∑x²=12288 and all x are odd. On the M frequencies use 8x≤x²+15, and elsewhere use x²≥1. This gives

    4 E[φ X] ≤ (10240+16M)/512,
    d₀ ≤ 399/8 − 7d₁/8 ≤ 357/128 < 7/2.

Both substitutions maximize the right side at ρ=1. When D has size 64, its contribution alone is 7/2, impossible.

It remains to see that d₀≥2 when D is empty, in which case only the first bound applies. On the zero cell X is divisible by eight. By integer character expansion its bit X/8 mod 2 has degree at most four, so if nonzero it contributes at least 32·192/2048=3. Otherwise X takes values 0,±16 there. Then 1+X/16 mod 2 is a degree-at-most-five indicator of its zeros, nonzero at the origin. At least 16 zeros contribute 16·256/2048=2, as required.
