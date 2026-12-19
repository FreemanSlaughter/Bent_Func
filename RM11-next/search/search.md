# A switched witness and a search near three products

Let $x$ range over nine bits and let $y_1,y_2$ be two more bits. With $F$ the first sign of [Kavut and Yücel, §3.1](https://arxiv.org/abs/0808.0684) in low-bit-first order, let $F'$ be obtained by reversing the signs on the following twelve indices.
$$
 74,81,124,137,164,191,271,276,290,471,481,506
$$
The search returned the sign
$$
 B(x,y_1,y_2)=(-1)^{y_1y_2+y_1+y_2}
 \begin{cases}
 F'(x) & y_1=y_2,\\
 F(x) & y_1\ne y_2.
 \end{cases}
$$
It has nonlinearity **996** with 840 nearest affine functions, verified directly against all 4096 affine functions. This is a simple concatenation construction. After a two-bit linear change, one bit selects $F$ or $F'$ and the other supplies the bent coupling. Both nine-bit signs have Walsh peak 28. We make no claim that the construction is new.

**The word is inequivalent to any direct product of a nine-bit sign and a two-bit bent sign.** For a sign $B$ put $C(a)=\sum_z B(z)B(z+a)$. Including the zero shift, the checker gives these multiplicities.

| $\lvert C(a)\rvert$ | 0 | 16 | 32 | 48 | 64 | 80 | 112 | 128 | 2048 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 1280 | 249 | 376 | 100 | 21 | 6 | 13 | 2 | 1 |

Thus 768 shifts have nonzero correlation. On a direct product the correlations factor, and the two-bit bent factor has zero correlation at all three nonzero shifts. This leaves at most 512 nonzero correlations. Invertible affine input changes permute shifts and affine output additions only change signs, proving inequivalence.

## Search scope

We started from all three nine-bit truth tables in the cited section, multiplying each by the same two-bit bent sign. The table index is $x+512y_1+1024y_2$. The first two seeds admit rotation by three positions on nine bits and reflection. The third uses rotation alone. We combined these actions with permutations of the three nonzero two-bit labels, using independent or coupled actions as specified in `orbit.cpp`. On every orbit the sign is constant. We paired the last two bits by the symplectic form, so frequency orbits and input orbits coincide.

Each simulated annealing proposal reverses one or two orbit signs. The energy is a weighted sum over frequency orbits of squared excess over a trial cap plus twice the squared excess over 54. Each weight is the orbit size. The warmer schedule allows larger perturbations and the colder schedule keeps more of the seed. The last run uses the switched witness as its initial seed.

| Run | Trials | Proposals | Smallest proposed peak |
|:---|---:|---:|---:|
| Warmer | 2520 | 189000000 | 64 |
| Colder | 3360 | 151200000 | 56 |
| Near switched word | 1680 | 63840000 | 56 |

The 404,040,000 proposals include revisits and rejected moves. No proposal attained peak 54 or less. The result is a search record and gives no global upper bound. The best tables are included as hexadecimal strings in the record lines. The script `audit.py` reconstructs every stored record, checks its distance to the seed and all affine distances, and recomputes the correlation counts.

## Reproduction

Use Python 3.10 or later for the audit. To repeat the searches with a C++20 compiler, run these commands in the search directory. The schedules use floating-point arithmetic, so different builds may have different search trajectories.

~~~sh
python3 -B audit.py
g++ -std=c++20 -O3 -march=native orbit.cpp -o orbit
g++ -std=c++20 -O3 -march=native near.cpp -o near
./orbit 2520 75000 > hot-rerun.txt
./orbit 3360 45000 cold > cold-rerun.txt
./near 1680 38000 cold > near-rerun.txt
~~~
