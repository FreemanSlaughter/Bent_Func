# Two inequivalent words at distance 4048 from RM(1,13)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The two hexadecimal integers embedded in [lower.py](lower.py) specify the examples completely. They are the 11-variable representatives `word1000.hex` and `word1000-alt.hex` from the RM(1,11) calculation. In each integer, bit $x$ from the right, counting from zero, is $f(x)$. On 13 bits use

$$
g(x,s,t)=f(x)+st \pmod 2
$$

at index $x+2048s+4096t$. Thus the four blocks are $f,f,f,1+f$.

## Distance calculation

For a binary word $w=(u,v)$ of length $2m$, list its distances to all affine words, indexed by twice the slope plus the constant. For each affine word $a$ on the shorter domain the extensions are $(a,a)$ and $(a,1+a)$. Hence the two halves of the list have entries

$$
d(u,a)+d(v,a),\qquad d(u,a)+m-d(v,a).
$$

Starting from $[w,1-w]$ for a single bit, this recursion gives the first two columns below for either seed.

Fix the slope on $x$. For each of the four choices of slope on $(s,t)$, the difference between $st$ and that linear function is one at either one or three of the four inputs. The two choices of constant interchange these counts. Thus if the two seed distances at that slope are $d$ and $2048-d$, the two lifted distances are $3d+(2048-d)$ and its complement in 8192. This gives the last two columns.

| Seed distance $d$ | Multiplicity | Lifted distance $2048+2d$ | Multiplicity |
|---:|---:|---:|---:|
| 1000 | 1792 | 4048 | 7168 |
| 1016 | 256 | 4080 | 1024 |
| 1032 | 256 | 4112 | 1024 |
| 1048 | 1792 | 4144 | 7168 |

In particular the covering radius is at least **4048**. Run `python3 -B lower.py` with Python 3.10 or later. The script checks every entry of the recursive list against a direct count of disagreements with the 16,384 affine truth tables in 13 variables. It uses only the standard library. Expected output is in [lower.txt](lower.txt).

## Inequivalence

Call a nonzero direction $h$ balanced if $f(x+h)+f(x)$ takes both values equally often. An invertible affine change of variables permutes directions and inputs. Adding an affine function changes each derivative by a constant, so the number of balanced directions is invariant under extended-affine equivalence.

The checker counts 696 and 738 balanced directions in the two seeds by direct enumeration. For a lifted direction $(h,a,b)$ the extra term in the derivative is $at+bs+ab$, balanced whenever $(a,b)\ne(0,0)$. Thus each count increases by $3\cdot2048$, giving **6840** and **6882**. The two lifted examples are inequivalent.
