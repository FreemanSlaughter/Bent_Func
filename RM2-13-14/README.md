# Cubic examples for RM(2,13) and RM(2,14)

Freeman Slaughter · University of South Florida · [fslaughter@usf.edu](mailto:fslaughter@usf.edu)

[Paper (PDF)](note/RM2-13-14.pdf) · [LaTeX source](note/RM2-13-14.tex) · [Verification instructions](certificate/README.md)

Let $K=\mathbb F_{16}$ with generator $a$ satisfying $a^4+a+1=0$, and put $\omega=a^2+a+1\in\mathbb F_4$. Write $\mathrm{Tr}$ and $\mathrm{tr}$ for the absolute traces on $K$ and $\mathbb F_4$, respectively. For $x,y,z\in K$ and binary $u,v$, take

$$f_{13}=\mathrm{Tr}(xyz)+u\,\mathrm{tr}(x^5),\qquad f_{14}=\mathrm{Tr}(xyz)+\mathrm{tr}((u+\omega v)x^5).$$

| Code | Maximum absolute correlation with a quadratic | Exact distance of the example | Covering radius | Files |
|---|---:|---:|---:|---|
| RM(2,13) | 800 | 3,696 | ≥ 3,696 | [Truth table](certificate/f13.txt) · [Direct proof](THIRTEEN.md) |
| RM(2,14) | 1,408 | 7,488 | ≥ 7,488 | [Truth table](certificate/f14.txt) · [Direct proof](FOURTEEN.md) |

The distances are minima over all Boolean polynomials of degree at most two. Maximizing this distance over all words gives the covering radius, so each example proves a lower bound. [The product construction](PRODUCT.md) gives comparison values of 3,600 by doubling the twelve-variable example and 7,440 using a four-dimensional selector in the field of order 32.

The appendix gives direct proofs of both distances. An independent calculation reduces the quadratic terms by symmetry, checks the orbit sizes, and evaluates 31,981,568 Walsh spectra. In fourteen variables the four slopes must sum to zero. Enforcing this constraint reduces the maximum from the relaxed value 1,536 to 1,408.

## Reproduce the results

From this directory run

```bash
bash certificate/run.sh
```

The script regenerates the two truth tables, checks the explicit approximating quadratics, verifies the orbit list and reproduces [the expected output](certificate/certificate.txt). It needs Bash, GNU C++17, Python 3.10 or later and sha256sum. It uses no network data. For a separate AVX-512 implementation, see [the certificate README](certificate/README.md).

To rebuild the paper, run `pdflatex RM2-13-14.tex` twice in [note](note/). The LNCS class and [its license](note/LNCS-README.md) are included.
