# Discovery by a 44-orbit search

## The successful group

The search fixed the signs on orbits of small linear groups. In mode 18 the moving nine bits are three copies of $K=\mathbb F_8$, written in the polynomial basis of a root $\alpha$ of $X^3+X+1$. The final two bits have integer labels $s=0,1,2,3$, and $L$ fixes zero and cycles $1,2,3$ in this order. The three generators are
$$
\begin{aligned}
 (u,v,w,s)&\mapsto(\alpha u,\alpha v,\alpha w,s),\\
 (u,v,w,s)&\mapsto(v,u+v,w,Ls),\\
 (u,v,w,s)&\mapsto(u^2,v^2,w^2,s).
\end{aligned}
$$

The first and last generate a group of order 21 since squaring conjugates the scalar to its square. The middle generator has order three, commutes with both and acts nontrivially on the last two bits. Thus the group has order 63 and is noncyclic. Its action has 44 orbits. Order the orbits by their least integer input $u+8v+64w+512s$. The following bits, read from **left to right**, give the Boolean values on successive orbits.

~~~text
01100101010001100010100100101101011100011100
~~~

Extending these values by the three maps gives an explicit specification independent of any search or floating-point operation.

## Procedure

Let $O_i$ be input orbits, and $a_j$ one representative of each dual orbit under the transposed generators. For signs $s_i$ on the input orbits, the representative spectrum is $W_j=\sum_i s_i M_{ij}$ with
$$
 M_{ij}=\sum_{x\in O_i}(-1)^{a_j\cdot x}.
$$
All coefficients on a dual orbit agree. A proposal changes one or two signs, updating the spectrum by subtracting $2s_i M_{ij}$ for each change. The acceptance energy at cap $c$ is
$$
 \sum_j \max(0,|W_j|-c)^2.
$$
Each dual orbit contributes once. Each trial starts at random signs and uses an even cap chosen from 40 through 54. The first proposal is accepted. Later proposals lowering the energy or preserving it are accepted. For an increase $\Delta$ the code tests the probability $\exp(-\Delta/T)$ if $\Delta<23T$, rejecting larger increases. The temperature decreases geometrically. Record keeping includes rejected proposals, ranking first by peak and then by the same energy at cap 52.

Each of 21 modes had 600 trials of 100,000 proposals, totaling **1,260,000,000** proposals including repeats. The random state starts at $58723943+g$ for mode $g$. Mode 18 first attained 48 at trial 6, proposal 24,891, with cap 46, using zero-based indices. The run used GCC 14.2.0 on x86-64. Random search trajectories may vary with floating-point implementation. The archived record itself has exact integer verification.

## Reproducing the search

Run these commands in the directory containing `extensions.cpp`. To run only the successful mode use the final argument 18. Omitting it runs the complete search.

~~~sh
g++ -O3 -std=c++20 -march=native extensions.cpp -o extensions
./extensions 600 100000 18 > mode18.txt
./extensions 600 100000 > rerun.txt
diff -u search.txt rerun.txt
python3 -B audit_search.py rerun.txt
~~~

The archived `search.txt` gives mode, number of input orbits, proposals, best peak, tie-breaking cost, and orbit mask. The verifier reads the supplied log, defaulting to the archived file. It reconstructs the orbits and recomputes both peak and tie-breaking cost by a full Walsh transform. It also checks that the successful mask gives `word1000.hex`. The saved masks certify the reported examples. The other searches give no impossibility result.

## Other groups tested

All finite fields on $d$ bits in these modes use polynomial basis modulo $X^d+X+1$, with ascending bit order. In each block $X$ denotes the corresponding field generator.

* Modes 0–11 have blocks of lengths $4,4,3$. A common generator multiplies the first two by $X^3$. For modes 0–5 an additional map simultaneously squares the first two field coordinates, twice for modes 3–5. For modes 6–8 this part of the map instead adds the second field coordinate into the first. The same map on the last block $(a,b,c)$ uses the identity, $(a,b+a,c)$ or $(a,b+a,c+b)$ according to the mode modulo three. Modes 9–11 split the last block into $2,1$. A generator multiplies the first four-bit field by $X^5$ and the two-bit field by $X$. Modes 10 and 11 add simultaneous squaring on all field coordinates, once and twice respectively.
* Modes 12–19 use the first two displayed generators. Odd modes invert the scalar on the third field coordinate. Modes 12, 13, 16 and 17 omit the cycle on $s$ in the middle map. Modes 16–19 add the third displayed generator.
* Mode 20 uses cyclic rotation and reversal of the eleven coordinates.
