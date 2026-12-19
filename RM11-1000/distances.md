# Direct distance check and upper bound

The C++ program `distances.cpp` takes the 512-digit integer in `word1000.hex`, with bit at position $x$ giving $f(x)$, counting from zero at the right. It loops over the 2,048 slopes $a$ and both constants $b$, counting the positions with $f(x)\ne a\cdot x+b$ by direct binary arithmetic. This check uses no symmetry, transform algorithm or search program.

~~~sh
g++ -std=c++17 -O2 distances.cpp -o distances
./distances word1000.hex
~~~

| Hamming distance | Number of affine functions |
|---:|---:|
| 1000 | 1,792 |
| 1016 | 256 |
| 1032 | 256 |
| 1048 | 1,792 |

For completeness the opposing bound requires only a residue argument. If a Boolean function on eleven bits had nonlinearity greater than 1000, all its Walsh coefficients $W(a)$ would have magnitude at most 46. Their mean square is 2048 by Parseval. For even weight they are all divisible by four, so the maximum magnitude would be at most 44, impossible.

For odd weight let $p$ be the binary sum of the support. Translation by $p$ makes this sum zero, preserving all Walsh magnitudes. For the translated support $S$,
$$
 W(a)=2048[a=0]-2|S|+4\#\{x\in S:a\cdot x=1\}.
$$
The count in the last term is even by the zero support sum. All coefficients are thus congruent to 2 or all to 6 modulo eight. Negate the sign if necessary to choose 6. Then $-42\le W(a)\le46$, giving $W(a)^2\le4W(a)+1932$. The mean Walsh coefficient is the sign at zero, so the mean square is at most 1936, again impossible. Hence the covering radius equals **1000**.
