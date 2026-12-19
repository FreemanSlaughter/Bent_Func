# What changes at nonlinearity 1000

The [spectral reduction](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/base/branches.md) gives two cases. In these statements $P=W/16$, a mark means $|P|=1$, and $Z_0$ is the total number of zeros of $P$.

## All quotients odd

There are exactly 256 marks. Applying the theorem to both sides of any affine cut, the number of marks on either side is a multiple of four between 36 and 220 inclusive. Equivalently each nonconstant Walsh coefficient of the indicator of the marks has magnitude at most 184. This says nothing about the existence of a cut attaining either extreme.

## The even quotients form an eight-flat

Use coordinates $(t,x)$ on three and eight bits, with even positions at $t=0$. Write $k_t$ for the marks on each nonzero slice and $K=\sum_{t\ne0}k_t$. Energy gives $2K+Z_0=192$. For $c\ne0$ let $m_c$ count marks where $c\cdot t=1$. Each of these seven ten-flats qualifies, and each nonzero slice occurs four times. Thus
$$
 4K=\sum_{c\ne0}m_c\ge252,\qquad
 \boxed{K\ge63,\quad Z_0\le66}.
$$
In particular the old endpoint $K=59$ and the next three values are impossible.

For $K=63+j$ set $d_c=(m_c-36)/4$. These are nonnegative integers summing to $j$. For $t\ne0$ we have $\sum_{c\cdot t=1}m_c=2K+2k_t$, since a second distinct nonzero slice lies in two of these four ten-flats. Hence
$$
 k_t=9-j+2\sum_{c\cdot t=1}d_c .
$$
In particular all seven counts are nine at equality. At $K=64$ three counts are eight and four are ten. At $K=65$ the two possibilities up to order are three sevens and four elevens, or one seven, four nines and two elevens. These are necessary numerical patterns.

The upper limits from the [earlier slice argument](https://github.com/FreemanSlaughter/Bent_Func/blob/02291e55bc384360a0623e6a3880ad796b4f6422/RM11-next/branches/rows.md) continue to apply. In particular
$$
 K\in\{63,64,\ldots,80\}\cup\{81,82,84,88,96\}.
$$
A global exclusion of 1000 still requires progress on both branches.
