# What a function of nonlinearity 1000 would require

We recall the dependencies used below. Write $\widehat g(a)=\sum_x g(x)(-1)^{a\cdot x}$ on any binary coordinate space. The [parallel-slice argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/base/reduction.md) gives $16\mid W$ whenever the peak is at most 48. Write $P=W/16$. In the earlier [branch reduction](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/base/branches.md) only two cases survive.

* In **B1** all entries of $P$ are odd. Exactly 256 have magnitude one.
* In **B2** the even entries form an affine eight-flat. If $K$ counts entries of magnitude one and $Z$ counts zeros, energy gives $2K+Z=192$.

A small coefficient means $|W|=16$. On a ten-flat where $P$ is odd put $P=s(3-4t)$ with $t=[|P|=1]$ and write $m$ for its weight. The bit defining $s$ is $(W+16)/32\bmod2$ and has degree at most four. Its transform on that flat is constant modulo 16, either zero or eight. The previous draft proves $4\mid m$ and $m\ge32$. It also proves an [eight-point lower bound](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/nine.md) for every all-odd nine-flat.

When the transform is divisible by 16, its quotient has quadratic parity. At $m=32$, [rank two](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/hyperplane/even.md) and [rank six](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b2joint/rank6.md) were already excluded. The next argument eliminates the remaining rank four. The odd residue class uses a different quadratic and a set of exceptional points. At $m=32$ this set must have size fourteen or sixteen by the [earlier cubic moment argument](https://github.com/FreemanSlaughter/Bent_Func/blob/40ec7a36e7c4189ebb912cf5f1818a5b79bfbc0d/RM11/b1codes/moments.md). The second exclusion below deals with the possible positions of one exceptional value.

Both global branches are still possible under these tests. They impose no obligation to have a ten-flat at the minimum 32. A proof that 1000 is impossible would also have to treat candidates whose sections all exceed that threshold.
