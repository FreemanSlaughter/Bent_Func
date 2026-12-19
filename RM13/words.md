# Individual truth tables in the selector orbits

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Use the three seeds and projected stabilizer orders $252,252,42$ from [the class count](count.md). We count the union of the full extended-affine orbits of the selectors on thirteen variables.

Write $E_n=2^{2n+1}\prod_{j=0}^{n-1}(2^n-2^j)$ for the order of the extended-affine group. No seed has a nonzero affine derivative direction. Hence for each projected stabilizer element the translation and affine correction are unique. The three disjoint seed orbits on eleven variables contain
$$
 M=E_{11}\left(\frac1{252}+\frac1{252}+\frac1{42}\right)
 =204550329292404455554672216091772793651200
$$
individual words.

Mark a nonzero direction $d$ of affine derivative in a thirteen-variable word $S$ in the selector orbits. By the classification, $D_d S=\ell+c$ for a nonzero linear form $\ell$ satisfying $\ell(d)=0$. There are $8191\cdot4095\cdot2$ choices of $(d,\ell,c)$. For each choice fix linear coordinates $(x,u,v)$ with $d=e_v$ and $\ell=u$. Then
$$
 S=(1+u)P(x)+uQ(x)+(u+c)v.
$$
The ordered slices $P,Q$ can be chosen independently among the $M$ words. To see sufficiency, remove $cv$ by an affine correction, absorb independent affine corrections on the two slices by a common output correction and a shift of $v$ by an affine function of $x$, and normalize the first input map by a common linear change of $x$. Independent translations on the two slices are realized by translating $x$ by $t_0+u(t_0+t_1)$. This gives a selector in the original family.

Conversely a selector with a unique marked direction has seed-orbit slices in all such coordinates by the input-change description in the class count. For a direct sum, each of the three nonzero directions in the extra two variables is available. Any can be sent to $e_v$ by changing basis in those two variables, since the product of two independent linear forms on two bits differs from $uv$ by a linear term. Further coordinate changes preserving $e_v$ and $u$ again preserve the seed orbits on the two slices up to interchange.

Each marking therefore gives $M^2$ words. Among them the direct sums up to equivalence are exactly those with $Q(x)=P(x+t)+r(x)$ for some vector $t$ and affine $r$. This follows either from the exceptional double coset or by testing for a second affine derivative direction with $u$ component one. For fixed $P$ there are $2^{11}2^{12}$ distinct choices since $P$ has no nonzero affine derivative. These words were counted three times, and every other word once. The exact total is
$$
 8191\cdot4095\cdot2\left(M^2-\frac23 M 2^{23}\right).
$$

The integer, read across both lines when typeset, is

~~~
2806862857482020414191589161886307341037582062701323912817512948117529367482787319250944000
~~~

As a check, the direct sum from seed $P$ has stabilizer order $24|H_P|$. The derivative subspace and the linear forms of its derivatives force the input map to split into separate affine maps on $x$ and on $(u,v)$. The first map has $|H_P|$ choices and the second has all $|\mathrm{AGL}(2,2)|=24$ choices. The output correction is then unique. Run `python3 -B words.py` to evaluate the arithmetic and compare this independent direct sum count with the marking formula. See [the output](words.txt).
