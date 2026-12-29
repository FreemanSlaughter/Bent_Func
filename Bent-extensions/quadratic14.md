# A quadratic (14,6)-bent function with no quadratic extension

Freeman Slaughter · University of South Florida · fslaughter@usf.edu

The verifier quadratic14.py gives the complete formula over GF(8), using
z³=z+1, and requires Python 3.10 or later. Every component is quadratic
because the Frobenius maps are linear. The 63 nonzero components have
polar rank 14. Thus the map F is bent. The Boolean indicator I of the
fiber over 63 (the all-ones output) has weight 238 and algebraic degree
11, as checked by the Boolean Möbius transform.

Suppose (F,g) were bent. Fourier inversion on the six output bits gives

    sum_{F(x)=63} (-1)^g(x)
        = 2^(-6) sum_a (-1)^(a·63) W_{g+a·F}(0).

The right hand side is twice a sum of 64 signs, hence divisible by four.
The left hand side is 238 minus twice the weight of Ig. Thus Ig has odd
weight. But for degree at most two, Ig has degree at most 13 and therefore
even weight on 14 variables. This excludes every quadratic extension,
including after affine changes or an invertible recombination of outputs.

This is a restricted result for Problem 2.17. The [further reduction](reduction.md)
excludes every degree except three. Parity allows a cubic solution,
but a parity solution need not give a bent extension.
