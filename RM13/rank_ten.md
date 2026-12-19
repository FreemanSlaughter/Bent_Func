# Excluding rank ten in the mixed-residue case

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Continue with $t=W/4=b+2q+4p\pmod8$, $E=\{b=0\}$, $O=\{b=1\}$, and assume the polar rank on each hyperplane is ten. Write $x$ for ten core variables and $y,z$ for the two remaining coordinates in each hyperplane. Write $D_d$ for the degree-$d$ elementary symmetric polynomial in the five products $x_1x_2,\ldots,x_9x_{10}$ and $Q=D_1$. Choose coordinates with quadratic part $Q$ on both hyperplanes.

We may take $q$ independent of $b$. Indeed $q|_E+q|_O$ is an affine bit $a$ in $x,y,z$, and multiplying $W$ by $(-1)^a$ changes $q$ exactly on $O$ by adding $a$. This operation translates and possibly complements the input, preserving all assumptions. In this normalization the degree-four part of $p$ on all thirteen variables is $D_2$ by the integer lift argument. The restrictions of $p$ therefore have identical cubic parts.

Write $S=(1+q)p|_E$ and $H=(p+q)|_O$ for binary indicators. Their leading parts are $D_3$ and $D_2$. Let $|S|,|H|$ count their ones and put $\alpha=\Pr_E(q=1)\ge31/64$. As in rank twelve the deficit inequality gives
$$
 92\alpha+88(2|S|+|H|)/4096\le81,\qquad 2|S|+|H|\le1696.
$$
By the support lemma the bounds on ten variables are 66 for $D_3$ and 232 for $D_2$. The ranks are $(1,10,44,10,1)$ and $(1,10,45,120,45,10,1)$. On twelve variables the leading multiplication maps simply have four copies, indexed by the monomials $1,y,z,yz$. Thus $|S|\ge264$, $|H|\ge928$. Together these account for 1456 of the allowed 1696, leaving 240.

## A refinement of the support lemma

For homogeneous forms use exterior multiplication in characteristic two, so repeated variables give zero. Write $\Lambda^j$ for the core forms of degree $j$. For an indicator $R$ with leading part $D_d$, let
$$
 K_i^{(d)}=\ker(D_d\colon\Lambda^i\longrightarrow\Lambda^{i+2d}).
$$
We can count more independent Boolean products by $R$ than those in the support lemma. For an input $u$ in the kernel of leading multiplication in total degree $i$, take the component of the Boolean product $Ru$ in degree $i+2d-1$, modulo the image of leading multiplication from total degree $i-1$. The ranks of these maps for different $i$ can be added to the support bound. Indeed, in each output degree their independent classes extend the leading images already counted there, and products with independent leading parts are independent.

In these additional maps we use only blocks that introduce one or both of $y,z$ absent from the input. Such blocks are given by exterior multiplication by the corresponding part of the degree-$(2d-1)$ component of $R$. Terms caused by repeated variables in the leading multiplication cannot introduce $y,z$, since $D_d$ uses only core variables. The leading image being quotiented out is a direct sum over the four monomials in $y,z$.

For a core coefficient $A$ of degree $s$ multiplying one of these new monomials, the rank obtained from core inputs of degree $i$ is the rank of the pairing
$$
 (u,v)\longmapsto [x_1\cdots x_{10}]\,uAv,
 \quad u\in K_i^{(d)},\quad v\in K_{10-i-s}^{(d)}.
$$
Indeed the projected quotient is $\Lambda^{i+s}/(D_d\Lambda^{i+s-2d})$. Exterior multiplication into top degree pairs complementary degrees perfectly. Under this pairing the annihilator of the image of multiplication by $D_d$ is precisely the kernel of multiplication by $D_d$ in complementary degree.

Put $j=6-d$. The following binary ranks are computed by `secondary.py`. The column for $L$ uses $K_j^{(d)},K_{j+1}^{(d)}$, and the column for $B$ uses $K_j^{(d)},K_j^{(d)}$.

| $R$ | $d$ | $\dim K_j^{(d)}$ | $\dim K_{j+1}^{(d)}$ | $A$ for $L$ | rank | $A$ for $B$ | rank |
|---|---:|---:|---:|---|---:|---|---:|
| $H$ | 2 | 165 | 242 | $x_1$ | 116 | $x_1x_3$ | 68 |
| $S$ | 3 | 110 | 209 | $Qx_1$ | 74 | $Qx_1x_3$ | 40 |

For $d=2$ and $A=Q$ the pairing on $K_j^{(2)}$ has rank 164.

## Removing cubic dependence on the two remaining variables

Write the common cubic part of $p$ as
$$
 C(x)+yB(x)+zB'(x)+yzL(x)
$$
with $B,B'$ quadratic forms and $L$ linear, all homogeneous. In the degree-five part of $S$, the $yz$ coefficient is $QL$, while the $y$ coefficient is $QB+\delta D_2$, where $\delta$ is the coefficient of $y$ in $q$. These products are exterior products. Indeed multiplying the leading parts $Q,D_2$ with any repeated variables can contribute only core terms.

If $L\ne0$, use a symplectic change of core basis to take $L=x_1$. A nonzero linear form extends to a symplectic basis for the nondegenerate alternating form on the dual core. The leading parts $D_d$ in the new basis follow again from the lift calculation. Taking the blocks from core inputs to outputs with both $y,z$, the table and its transposes for the two input degrees $j,j+1$ give an additional $2(116+2\cdot74)=528$ in $|H|+2|S|$. This exceeds 240. Hence $L=0$.

Suppose now that $B$ is nonzero. Use the blocks from inputs without $y,z$ to outputs with $y$ alone, and from inputs containing $z$ alone to outputs with $yz$. They give two copies of the $B$ pairing in different total degrees. If $B=Q$ the extra rank for $H$ alone is $2\cdot164>240$.

Otherwise there is a symplectic basis in which $B$ has a nonzero $x_1x_3$ coefficient. Indeed if the alternating form of $B$ vanishes on every pair orthogonal for $Q$, each of its rows as a functional of the second argument is zero or the corresponding row of $Q$. Linearity and nondegeneracy force the same choice for every nonzero first argument, giving $B=0$ or $B=Q$. An orthogonal pair with nonzero $B$ extends to a symplectic basis.

Give $x_1,x_3$ weight one, $x_2,x_4$ weight minus one, and all other core variables weight zero. Then $Q,D_d$ have weight zero, and their multiplication kernels split by weight. The highest weight components of $B$ and $QB+\delta D_2$ are $x_1x_3$ and $Qx_1x_3$. The pairing ranks for the full forms are at least the ranks for those components. To see this, order the input weight spaces increasingly and the other weight spaces decreasingly. The blocks for weights summing to $-2$ are precisely those of the weight-two component, and blocks with sum below $-2$ vanish. Choosing nonsingular minors in the former blocks therefore gives a block triangular minor of the summed rank. The table now gives at least $2(68+2\cdot40)=296$ extra, again impossible. The same reasoning applies to $B'$. All three forms $L,B,B'$ vanish.

## Final bias and Fourier estimates

We now have $H=A(x)+y\ell(x)+zm(x)+c yz$ with $\ell,m$ affine, $c$ constant and $A$ having leading part $D_2$. From $|S|\ge264$ and the deficit bound,
$$
 \mathbb E(-1)^H\ge1-2(1696-528)/4096=55/128.
$$
If $c=1$, averaging in $y,z$ gives half the bias of $A+\ell m$. Both this quartic and its complement have weight at least $232/1024$, so the result is at most $280/1024$. If $c=0$, averaging selects the common zero set of $\ell,m$. An empty set or a set of codimension two gives bias at most $1/4$. On a hyperplane the restriction of $Q$ has rank eight. Applying the same integer lift calculation there gives leading part $D_2$ in four pairs. Fixing the ninth, radical variable in turn to each value, the support lemma on the eight paired variables gives $1+8+28+8+1=46$, so the overall bias is at most $(1-2\cdot46/256)/2=82/256$. Every one of these bounds is below $55/128$. Hence $H$ depends only on $x$.

On $O$, write $\eta=-(-1)^{q+H}$. For each fixed residue $(q,p)$ the extremal allowed value of $t$ is $t_*=\eta(23-2H)$. Directly from the four residues modulo eight,
$$
 21-\eta t\le (t_*^2-t^2)/2.
$$
Indeed for $H=1$ we have $-19\le\eta t\le21$, and for $H=0$ we have $-17\le\eta t\le23$. The mean slack $\mathbb E_O(t_*^2-t^2)$ is bounded by the remaining deficit $88\cdot240/4096=165/32$. Thus $\mathbb E_O\eta t\ge21-165/64>16$. But $\eta$ uses a single character in $y,z$, since $q$ is affine in those variables with constant coefficients. Its normalized Fourier transform has at most $1024$ nonzero values and squared norm one. Every normalized Fourier coefficient of $t$ on $O$ has magnitude at most $1/2$. By Cauchy–Schwarz $\mathbb E_O\eta t\le\sqrt{1024}/2=16$, a contradiction.
