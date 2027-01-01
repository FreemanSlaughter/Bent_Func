# Quartics with top C + qP on eight variables

Here q is the nonsingular two-form on eight bits, C its divided square and P any two-form. For the half-ranks i,k of P and q+P in either order, we obtain the following minimum weight bounds for a word with the indicated degree-four part. Products of top parts are exterior products.

| (i,k) | 2,2 | 2,3 | 2,4 | 3,3 | 3,4 | 4,4 |
|---|---:|---:|---:|---:|---:|---:|
| Lower bound | 30 | 36 | 38 | 40 | 42 | 44 |

All weights are even. The first bound is attained by adding two singleton indicators in complementary blocks of four coordinates when q splits as P+(P+q). For the others we give a small [finite check](check_twisted8.py).

**Normal form.** Define the operator S by q(Su,v)=P(u,v). It is self-adjoint relative to q. Every cyclic subspace is totally isotropic for q since q(S^i u,S^j u) reduces to a diagonal value of q or P by moving powers across the pairing. Choose a vector u whose minimal polynomial is that of S, of degree d. Such a vector exists by the usual invariant factor decomposition of a linear operator. Choose w pairing to zero against the first d−1 vectors u,Su,… and to one against S^(d−1)u. The matrix pairing their first d iterates has ones on its antidiagonal and zeros above that antidiagonal. Thus the two cyclic spaces have dimension d and pair nonsingularly. The orthogonal complement of their sum is S-invariant. Repeat there.

In paired bases, using the cyclic basis in the first space of each pair and the dual basis in the second, the first action is a sum of companion blocks and the second its transpose. The program enumerates all ordered compositions of four and every binary monic polynomial of each requested degree, allowing redundancy.

**Derivative estimate.** In direction v≠0 put ℓ=q(v,·), m=P(v,·). The derivative has cubic part

    ℓ(q+P)+m q.

It factors through the quotient by v. When ℓ,m are independent, fix both linear coordinates on that quotient, leaving five variables. The four polar parts there have the form A, A+q', A+P', A+q'+P', with primes denoting restriction to the common kernel modulo v. For each of the 1024 possible alternating matrices A the check sums their individual lower bounds 16−16/2^r for half-rank r and takes the least sum, counting twice for v. When m vanishes or equals ℓ, fixing ℓ leaves six bits. The two polar parts differ by the restriction of q+P or P respectively. If that difference has half-rank r, the lower bound counting both copies is 64−64/2^r by rank subadditivity.

Finally the sum of the derivative weights is exactly 2w(256−w) for a word of weight w. Comparing to the sum of the lower bounds and rounding up to an even integer gives the table.
