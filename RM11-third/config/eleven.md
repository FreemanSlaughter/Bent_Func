# A four-bit projection for model 11

As in model 7 split each site into six low bits $a$ and four high bits $b$. Write $f_b$ for the size of its fiber in $U$ and $h_b$ for the sum of $(-1)^{q(a)}$ on that fiber. The weights $w(u)$ run through $3,7,11,15$ and the total cost $\sum_U(w(u)-3)/4$ equals twelve. The program `eleven.py` checks the following reductions.

## Counting fibers

Of the sixteen values $Z(0,i)$, seven are fixed at 14. Invert the four-bit matrix from model 7 for each of the $4^9$ choices of the other entries. Integrality, $\sum|h_b|\le32$ and the parity test against $T=E+d$ leave 1,679 signed profiles. Recover the possible $f$ by distributing pairs as in model 7. The moments of $q(a)$ against affine functions of $b$ leave 34,103 choices, the cut bounds leave 4,061 and the sum of the individual minimum costs leaves 1,931. Each $f_b\le17$ by summing the fifteen bounds of eight on cuts avoiding $b$.

Set $y=a+63$ in binary and form $X_b=\sum y$ in each fiber over the binary field. The analogous sum for $T$ is zero in each fiber, by direct inspection. Thus every coordinate of $X$ is affine in $b$. Requiring the possible affine supports avoiding empty fibers to cover every two-point fiber leaves 215 profiles.

## Recovering the affine maps

View $y$ as three consecutive two-bit vectors. The sign $(-1)^{q(a)}$ is positive exactly when an odd number of them are nonzero. Both the sign and the cost depend only on which components are nonzero and on $b$. The checker verifies this on the whole space.

For a two-bit component of $X$, its support is the union of two affine supports. Enumerate these unions and take ordered triples. On singleton fibers the parity of the three support bits must give the prescribed sign. For each $b$ compute the least cost for its positive and negative counts and prescribed sum, using a subset recursion on the 64 choices for $a$. Initially only the empty choice has finite cost. For each new $a$, either leave the state unchanged or increment the count for its sign, add $a+63$ to the binary sum and add the cost. The minimum for a given sum depends only on its three support bits, since independent invertible linear maps on the pairs permute the sites and preserve costs and signs. Hence at this stage we can represent a nonzero component by $01$. Requiring total minimum cost at most twelve leaves **91 choices** of profiles and support triples.

For the simultaneous tests we restore an actual affine map on each pair with the indicated support. Every surviving support has size zero, eight or twelve. Two affine maps to two bits with the same nonempty zero set differ by a fixed invertible linear change of the output pair. Translate any shared zero to the origin and use equality of kernels, extending the induced isomorphism of images. These changes preserve the mixed moment equations too. In the translated low coordinates, over each $b$ the reference $T$ consists of zeros or the three nonzero values of one pair with all other pairs zero, or the empty set. Thus $T$ is invariant under the changes. The check uses one genuine map per support.
