# A projection inequality for the rank-two case

On a qualifying ten-flat write $P=3s-4h$ and $\widehat\sigma=8P$, with $m$ marked positions. Assume $\widehat s=16r$. We strengthen the earlier rank-two exclusion beyond $m=32$. **If the parity of $r$ has weight 256 then $m\ge40$.** At equality the marked sites project injectively onto eight dimensions.

The support of $r\bmod2$ is an affine eight-flat $A$, by the quadratic normal form. Put the origin in $A$ by translation, modulating $P,s,h$ together on the other side. Write
$$
 \varepsilon=r-3\sigma,\qquad D=3\varepsilon+\sigma=\widehat h/4,
 \qquad B=\sum_A\varepsilon^2,\quad J=\sum_A\sigma^2 .
$$
The starting identities of the [earlier hyperplane argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/base/threshold.md) give
$$
 \sum\varepsilon^2=64+15m/2,\qquad \sum\sigma^2=576-m/2 .
$$
Outside $A$ the parity of $\varepsilon$ agrees with that of $\sigma$, so $B-J\le 8m-512$. On $A$ we have
$$
 D^2\ge 1+6\varepsilon^2 .
$$
Indeed if $\sigma=0$ then $\varepsilon$ is odd. Otherwise $\varepsilon$ is even, and $3\varepsilon^2+6\varepsilon\sigma\ge0$.

For each coset of $A^\perp$, let $S,H$ be the sums of $s,h$ on its four sites. The transforms of the restrictions of $\varepsilon,\sigma,D$ to $A$ are respectively $-2(S-12H)$, $2(3S-4H)$ and $64H$, by averaging their ten-bit transforms over the coset. Since $H$ is integral and $|S|\le4$,
$$
 (S-12H)^2-(3S-4H)^2/9
 =1280H^2/9-64SH/3\ge512H^2/9 .
$$
Sum and use Parseval in eight dimensions. This yields
$$
 B-J/9\ge\frac{1}{18}\sum_A D^2\ge(256+6B)/18 .
$$
Consequently $B-J\ge64/3-5J/6\ge-192$. The other bound on $B-J$ proves $m\ge40$.

At equality $J=256$ and $B=64$. On $A$, $\varepsilon$ is zero except at sixteen points where it equals $-2\sigma$. Thus $\sum_A D^2=640$, giving $\sum H^2=40$. In every coset with $H\ne0$ equality in the four-site inequality requires $|H|=1$ and $S=4H$. These 40 cosets use all 40 marked sites, one each. In particular $s$ must be constant on each of these cosets.
