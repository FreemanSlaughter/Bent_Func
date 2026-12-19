# Seven simultaneous hyperplanes in the eleven-variable problem

This argument uses the [16-point inequality](../b1/hyperplanes.md). Its extra ingredient is that the two possible types of quartic spectra in the hyperplane argument are linked across all seven hyperplanes.

In branch B2 let $W$ be the Walsh transform of the Boolean sign on eleven variables. Assume the peak is at most 48, all entries are divisible by 16, and the even values of $W/16$ occupy an affine eight-flat. Relabel frequencies affinely so that this flat is $t=0$, with $t$ a three-bit coordinate and $y$ an eight-bit coordinate. Such a relabeling preserves the property of being the transform of a Boolean sign. Write $k_t$ for the number of entries of magnitude 16 in slice $t\ne0$, and $K=\sum_{t\ne0}k_t$. Let $Z$ count zeros. Comparing Parseval to the maximum possible energy on each slice gives
$$
  2048\cdot 2048=1792\cdot 48^2+256\cdot32^2-2048 K-1024 Z,
  \qquad Z+2K=192.
$$

**Claim.** $K\ge52$, hence $Z\le88$. If $K=52$, then one slice has $k_t=4$ and each of the six others has $k_t=8$. More generally, for $K=52+j$ with $0\le j\le3$, a distinguished nonzero $v$ exists with
$$
 k_v=4-j+2b_v,\qquad k_t=8-j+2b_t\quad(t\ne0,v)
$$
where $b_t=\sum_{c\cdot t=1}d_c$ and the seven $d_c$ are nonnegative integers totaling $j$.

## The common quartic phase

Let $g(t)=1-\prod_{i=1}^3(1-t_i)$ as an integer polynomial. Since $W/16$ is odd exactly where $g=1$, the bit
$$
 p(t,y)=(W(t,y)+16g(t))/32\pmod2
$$
is defined everywhere. Its degree is at most four. Indeed each multilinear coefficient of degree at least five of $W$ is divisible by 64 by character expansion. Divisibility of every coefficient of the numerator by 32 follows by integer Möbius inversion. Restricting $s=(-1)^p$ to $H_c=\{(t,y):c\cdot t=1\}$ for each $c\ne0$ therefore gives exactly the sign used in the hyperplane argument.

Let $S$ be the full eleven-dimensional transform of $s$. Its multilinear coefficient of degree $i$ is divisible by $2^{i+\lceil(11-i)/4\rceil}$, by the quartic expansion in the hyperplane argument. In particular
$$
 S(a,x)=S(0,0)+16(v\cdot a+w\cdot x)\pmod{32}
$$
for some $v\in\mathbb F_2^3$, $w\in\mathbb F_2^8$. The transform of $s$ restricted to $H_c$, at a character represented by $(a,x)$, is
$$
 \frac{S(a,x)-S(a+c,x)}2\equiv8(v\cdot c)\pmod{16}.
$$
Choosing a different origin on this affine hyperplane can change signs, which leaves the stated residue unchanged.

## Counting the small coefficients

The hyperplane result in the preceding note gives
$$
 m_c:=\sum_{c\cdot t=1}k_t\ge32-4(v\cdot c),\qquad 4\mid m_c,
$$
using the bit $v\cdot c$ as an integer. Each $k_t$ occurs four times, so $4K=\sum_c m_c$. If $v=0$ this gives $K\ge56$. Otherwise four lower bounds are 28 and three are 32, giving $K\ge52$.

For $K<56$ put $d_c=(m_c-32+4(v\cdot c))/4$. They sum to $K-52$. For each nonzero $t$, counting pairs of linear equations gives
$$
 \sum_{c\cdot t=1}m_c=2K+2k_t,
$$
because the second equation $c\cdot u=1$ has four simultaneous solutions when $u=t$ and two when $u\ne0,t$. Substitution gives the stated slice sizes.

This sharpens the branch B2 bound $Z\le114$ of [Cipher-loom and Lopin, Theorem 3](https://isitsolved.com/journal/2611.00017/a-2-adic-spectral-cascade-for-odd-variable-covering-radii). The bound on $Z$ alone does not exclude branch B2. The accompanying [profile check](profiles.py) and [output](profiles.txt) enumerate the necessary slice profiles for $52\le K\le55$ up to sorting. No existence claim is made for those profiles.


## Profiles near equality

The following are all sorted profiles allowed by the displayed counting conditions up to $K=54$. At $K=55$ the same procedure gives ten profiles. A profile specifies the counts of magnitude 16 on the seven nonzero slices, forgetting the order.

| $K$ | $Z$ | Sorted slice counts |
| ---: | ---: | :--- |
| 52 | 88 | 4, 8, 8, 8, 8, 8, 8 |
| 53 | 86 | 3, 7, 7, 9, 9, 9, 9 |
| 53 | 86 | 5, 7, 7, 7, 9, 9, 9 |
| 54 | 84 | 2, 6, 6, 10, 10, 10, 10 |
| 54 | 84 | 2, 8, 8, 8, 8, 10, 10 |
| 54 | 84 | 4, 6, 8, 8, 8, 10, 10 |
| 54 | 84 | 6, 6, 6, 6, 10, 10, 10 |
| 54 | 84 | 6, 6, 8, 8, 8, 8, 10 |

For example, at $K=53$ a single surplus unit lies on one hyperplane. If it contains the distinguished slice, that slice has count five and three other slices have count nine. Otherwise the distinguished slice has count three and four others have count nine. This gives the two profiles in the table.
