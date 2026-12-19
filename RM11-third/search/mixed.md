# Searching from mixed pairs of nine-bit signs

We used the three signs of [Kavut and Yücel, §3.1](https://arxiv.org/abs/0808.0684), indexed 0 through 2. For each pair $F,G$, we ranked the 512 shifts $h$ by the number of common peak frequencies of $F$ and $G\chi_h$, breaking ties by increasing $h$. The starts use zero-based ranks 0, 255 and 511. For $x$ on nine bits, the four successive layers in the initial word are
$$
 F,\quad F,\quad G\chi_h,\quad -G\chi_h.
$$
The index is $x+512y_0+1024y_1$. These starts have peak 56. The subsequent search lets the layers separate.

Each start has 96 trials of 50,000 proposals each. With probability $3/8$ the proposal flips one entry, with probability $3/8$ it flips two entries in distinct layers at the same $x$, and otherwise it chooses two independent entries, flipping one when they coincide. The energy for a trial cap $c$ is
$$
 \sum_u\left(3(s_u-27)_+^2+(s_u-c)_+^2\right),\qquad s_u=|W(u)|/2.
$$
The cap cycles from 23 through 26. The temperature decreases geometrically from 320, 640 or 1280 towards 15. The code scores all proposed words, including rejections. The record order uses the smallest peak and breaks ties by the fewest coefficients attaining it.

## A word outside the concatenation family

For seed indices 0 and 2 at shift 258 the final record has peak 56, with 840 coefficients of that magnitude. It changes these 24 zero-based positions of its start.
$$
 103,137,164,290,313,471,481,506,649,676,703,783,
$$
$$
 802,825,972,983,1188,1295,1495,1505,1660,1807,1812,2042.
$$
**This word has no nonzero direction with affine derivative.** For each nonzero $t$ the checker compares $d_t(x)=f(x)+f(x+t)$ over the binary field with the unique affine function matching its values at zero and the eleven basis vectors. All 2047 comparisons give a mismatch somewhere.

Every word formed as two nine-bit slices selected by $y_1$ with bent coupling $y_0y_1$ has affine derivative $y_1$ in the $y_0$ direction. The existence of a nonzero affine derivative survives invertible affine changes of variables and affine output addition. Thus this 996 word is inequivalent to **every** word in that family. This does not assert priority or inequivalence to all previously known words.

## Search record

The 43,200,000 proposals include revisits. The best recorded nonlinearity was 996. This is heuristic evidence only. The file `mixed.txt` contains hexadecimal records and summaries for each start. The summary fields after the label are the two seed indices, shift, overlap, trial count, proposals per trial, accepted proposals, proposals with peak at most 56, best peak, and multiplicity. The audit independently recomputes every stored spectrum and the distance of the final record from its start.

~~~sh
python3 -B audit.py
g++ -std=c++20 -O3 -march=native mixed.cpp -o mixed
./mixed 96 50000 > rerun.txt
~~~

Floating-point acceptance may vary by build.

## Direct verification of the word

The file `word996.hex` encodes the truth table as one 512-digit hexadecimal integer. Position zero is the least significant bit, and bit $x$ is $f(x)$. The sign at that point is $(-1)^{f(x)}$. Running `python3 direct.py` reads only this file and recomputes all 2,048 signed inner products directly. It also tests each nonzero shift for an affine derivative. The absolute spectrum is

| Magnitude | 8 | 24 | 40 | 56 |
|---|---:|---:|---:|---:|
| Count | 120 | 184 | 904 | 840 |

Thus the nonlinearity is exactly $1024-56/2=996$.
