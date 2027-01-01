# Linear factors in the quartic C + AB + qQ

Here q is the nonsingular alternating form on eight variables and C its divided square. All other capitals in this note denote alternating two-forms. Products are exterior products. Encode each form by the two digits giving its half-rank and that of its sum with q. For example 04 encodes zero. Set

    H = C + AB + qQ.

The [check](check_pencil8.py) gives two small tables in the [output](eight_checks.txt). They provide necessary tests for exceptional forms and require no assumptions on the terms below degree four.

**Zero test.** Sort the codes for A,B,A+B, and separately those for Q,Q+A,Q+B,Q+A+B. If the pair of lists does not occur among the 13 entries in the first table then H is nonzero. Thus a word with that leading part weighs at least sixteen.

Use the [simultaneous normal form](twisted8.md) of q,A. For every such A solve the binary linear system AB+qQ=C in the 56 entries of B,Q by elimination, and enumerate the kernel additions. The solver encodes exterior monomials by their sets of variable indices and a polynomial by a bit vector indexed by these sets.

**Linear factor test.** When Q modulo the span of q is one of 0,A,B,A+B, replace the triple A,B,A+B by P,R,P+R according to the following rule. Leave it unchanged for zero. Otherwise add q to the two entries other than the specified entry. Then H=C+PR. If the sorted codes of that new triple are absent from the 22 entries of the second table, a word with this top has weight at least 30.

Indeed suppose C+PR restricts to zero on a hyperplane. Remove the radical of q on that hyperplane, leaving six symplectic coordinates. On the hyperplane write P=P₀+zℓ and R=R₀+zm, with z the radical coordinate. Then

    P₀R₀=C₃,      ℓ R₀ + m P₀=0,

where C₃ is the divided square on six coordinates. Both linear forms vanish. If only one is nonzero, C₃ has a linear factor, impossible since its restriction to each five-space is nonzero. If they agree and are nonzero replace R by R+P to get the preceding case. For independent ℓ,m, reducing the second equality modulo ℓ shows P₀ modulo ℓ is divisible by m. Reducing modulo m also shows R₀ modulo m is divisible by ℓ. In particular both vanish modulo the span of ℓ,m. Their product then has a linear factor, again impossible.

Use the same normal form for q₃,P₀ on the six-space, and solve for all R₀. To extend each of the three forms back to eight variables, the only extra terms involve the missing coordinate. Denote its coefficient paired with z by δ. The three δ sum to zero. A restricted half-rank i can increase by zero or one, necessarily one if δ=1. In that case the new pair splits off by elementary operations. For the half-rank k after adding q the same rule uses 1+δ. This gives the second table, possibly with redundant entries.

If the test excludes a linear factor it also excludes a zero top. The stated weight bound follows from the [Kasami–Tokura low weight description](../spectral/zero.md) for degree four on eight variables.
