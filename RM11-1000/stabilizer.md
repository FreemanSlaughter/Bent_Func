# Exact extended-affine stabilizers

Each representative in [the catalog comparison](equivalence.md) has extended-affine stabilizer of order **252**. Their two disjoint orbits therefore give at least **51137582323101113888668054022943198412800** distinct truth tables of nonlinearity 1000.

Write $V=\mathbb F_2^{11}$ and $F=(-1)^f$. The group acts by replacing $f(x)$ with $f(Ax+t)+L(x)$, for $A$ invertible linear, $t\in V$ and $L$ affine binary valued. This preserves distance to the affine functions. In a stabilizer, $A$ must preserve the absolute autocorrelation $c(h)=|\sum_x F(x)F(x+h)|$, as shown in the comparison. Since $A$ is additive and permutes $V$, it also preserves the following label of each vector $h$.

$$
d(h)=\left(c(h),\ \left(\#\{x\in V:c(x)=i,\ c(x+h)=j\}\right)_{i,j}\right).
$$

For either representative there are 18 distinct labels. Only zero has $c(h)=2048$. Enumerate images of the coordinate basis in the order $9,10,6,0,3,1,4,2,5,7,8$, counting bits from zero at the least significant bit. Given a partial linear map $B$ on the preceding span $U$, accept an image $y$ for the next unit $e$ exactly when

$$
 d(y+Bx)=d(e+x)\qquad(x\in U).
$$

This tests the entire new coset. The label of zero guarantees that the extension remains injective. Induction on the dimension gives every label-preserving map exactly once. For each representative, the numbers of maps at dimensions 0 through 11 are

$$
1,\ 3,\ 6,\ 42,\ 84,\ 168,\ 504,\ 504,\ 252,\ 252,\ 252,\ 252.
$$

It remains to count the allowed translations. Put $b=A^{-1}t$ and substitute $x+b$ for $x$. An affine correction exists exactly when $f(Ax)+f(x+b)$ is affine, and then it is unique. For a Boolean table $g$, add the unique affine function agreeing with $g$ at zero and all eleven units. Two tables have the same resulting table exactly when their sum is affine. The 2048 translates $f(x+b)$ have distinct resulting tables for each representative. Comparing $f(Ax)$ against these tables gives 63 matches at each of $b=0,512,1024,1536$ and none elsewhere. Thus all 252 linear parts extend uniquely.

The group has order $N=2^{12}2^{11}\prod_{j=0}^{10}(2048-2^j)$ by choosing an affine correction, a translation and an ordered basis. The stated count is $2N/252$ by orbit-stabilizer and the two different absolute autocorrelation histograms. This counts only the two known orbits.

Run the following with Python 3.8 or newer alongside the catalog verifier and geometry module to reproduce the finite enumeration.

~~~sh
python3 -B stabilizer.py
~~~
