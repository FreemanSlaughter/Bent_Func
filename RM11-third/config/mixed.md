## Mixed cubic moments in model 11

For each of the 91 remaining choices use the projected counts $f_b$, signed counts $h_b$, and binary sums $X_b$ of $a+63$ in each fiber. The contribution of a site $u$ to the cost is $(w(u)-3)/4$, where $w(u)$ counts the negatives among $\chi(u+e)$ for $e\in E$. These costs are nonnegative and total twelve. Write $L_b$ for the minimum cost of realizing the data in fiber $b$ alone, so $c=\sum_b L_b$.

For $a$ on six bits define a fifteen-bit vector
$$
 G(a)_{ij}=(1+a_i)(1+a_j),\qquad i<j.
$$
For each occupied $b\ne0$, enumerate $f_b$ distinct low coordinates $a$ in increasing order, using the binary sum $X_b$ to determine the last one. Require that the sum of $(-1)^{q(a)}$ be $h_b$. Discard selections costing more than $12-c+L_b$, since the other fibers cost at least $c-L_b$. Index the remaining selections by $M_b=\sum_a G(a)$ over the binary field, recording only the least cost for each such vector. Empty fibers contribute zero.

For every linear form $\ell$ on four bits the cubic moment identity gives
$$
 \sum_b \ell(b) M_b =
 \sum_{(a,b)\in E+d}\ell(b) G(a).
$$
In each of the 91 choices, the occupied indices include $2,4,8$ and an odd index. Choose these as a basis, taking an odd index with the largest number of recorded vectors among the odd indices. Enumerate all recorded vector choices at the other occupied nonzero indices. The four dual basis forms in the displayed equations now determine all four remaining vectors. Require that each is recorded and that the total of the least costs over the nonzero indices is at most twelve. Omitting the zero fiber from this lower bound is valid since its cost is nonnegative. The checker finds **zero** passing choices in each case.
