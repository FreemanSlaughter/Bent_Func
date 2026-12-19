# Two equivalence classes in the catalog

The twelve positive-origin signs in the mode 18 catalog split into exactly **two classes under invertible linear changes of variables**, with six signs in each. Even allowing invertible affine input maps and affine output additions leaves these classes distinct. With the twelve complements restored, there are two extended-affine classes of twelve signs each within the catalog.

Take representatives with mask pairs $(1960,102583039)$ and $(694,245250177)$ in the enumeration above. The first gives `word1000-alt.hex` and the second gives `word1000.hex`. Define two maps on the input $(u,v,w,s)$ from the construction. Let $P$ cycle the three nonzero labels of $s$ in the order $1,2,3$, fixing all other coordinates. Let $Q$ exchange $u,v$ and simultaneously exchange labels 2 and 3 of $s$. Both maps are invertible and linear over the binary field since every permutation of the three nonzero two-bit vectors is linear. For each representative $F$, the six signs
$$
 F\circ P^k\circ Q^t,\qquad 0\le k<3,\quad 0\le t<2,
$$
are distinct. The checker compares all their entries against the catalog, obtaining each of the twelve signs once.

For a sign $F$ write $C_F(h)=\sum_x F(x)F(x+h)$. Replacing $F(x)$ by $(-1)^{\ell(x)+c}F(Ax+b)$ with $\ell$ linear and $A$ invertible replaces $C_F(h)$ by $(-1)^{\ell(h)}C_F(Ah)$. Thus the multiset of absolute values on nonzero shifts is invariant. Direct summation gives the following counts.

| Representative | 0 | 8 | 16 | 24 | 32 | 160 |
|:---|---:|---:|---:|---:|---:|---:|
| $(1960,102583039)$ | 738 | 588 | 588 | 84 | 42 | 7 |
| $(694,245250177)$ | 696 | 672 | 588 | 0 | 84 | 7 |

In particular only the first class has a shift with absolute correlation 24. This proves the distinction. Run `python3 -B equivalence.py` alongside `verify_catalog.py`, `geometry.py`, `catalog.txt` and `word1000.hex` to reproduce the comparisons and the table.

## The two representatives

Both truth tables have weight 1032 and algebraic degree seven. The signed Walsh distributions are

| File | $-48$ | $-16$ | $16$ | $48$ |
|:---|---:|---:|---:|---:|
| word1000-alt.hex | 868 | 148 | 108 | 924 |
| word1000.hex | 882 | 106 | 150 | 910 |

For each representative the package includes the same bits written in increasing input order, starting with the value at input zero. The test **representatives.py** compares both encodings with the two catalog masks and computes the degree by the binary subset transform. The direct distance checker gives 1792 nearest affine words for each.
