"""Optional independent construction of rank-four integer certificates.

Run in a scratch copy of sections/four. Requires NumPy and SciPy.
Writes a candidate to the path supplied on the command line, never to the
archived file. All proposed inequalities are checked using Python integers.
"""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import linprog
from two import O, X, generate, values


def separate(blocks, p, r, ell):
    # ell=None uses only inequalities common to every choice of lambda.
    rows = [values(*block, p, r, ell or 0) for block in blocks]
    labels = sorted(k for k in rows[0]
                    if ell is not None or k == "un" or not k.startswith("u"))
    a = np.array([[row[k] for k in labels] for row in rows], dtype=float)
    fit = linprog(np.ones(len(labels)), A_ub=-a, b_ub=-np.ones(len(rows)),
                  bounds=(0, None))
    if not fit.success:
        return None
    for scale in (100, 10_000, 10**6, 10**8, 10**10):
        z = {key: round(float(x)*scale) for key, x in zip(labels, fit.x) if x>0}
        if all(sum(row[k]*v for k,v in z.items())>0 for row in rows):
            return {k:v for k,v in z.items() if v}
    return None


def build():
    result = {}
    for mask, patterns in [(7, '0000 1000 2000 1100 3000 2100 1110'), (11, '1101')]:
        all_blocks = list(generate(mask))
        for pattern in patterns.split():
            p = list(map(int, pattern+'000000'))
            for center in ((-1,0,1) if p[0]>=2 else (1-p[0],)):
                r = {j:1-p[i] for i,j in enumerate(O)}
                r[0] = center
                blocks = [b for b in all_blocks if all(
                    abs(b[0][j]//2-r[j]) <= 1+2*p[i]-r[j]**2 for i,j in enumerate(O))]
                shared = separate(blocks, p, r, None)
                cert = ({"None":shared} if shared else
                        {str(i):separate(blocks,p,r,i) for i in X})
                if not all(cert.values()):
                    raise RuntimeError((pattern,center,"no certificate found"))
                result[pattern+"000000 "+str(center)] = cert
    return result


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Usage: python3 generate.py new.json')
    path = Path(sys.argv[1])
    if path.exists():
        raise SystemExit('Choose a new file name.')
    data = build()
    with path.open('x') as out:
        json.dump(data, out, indent=1)
    print("Generated and checked",len(data),"profiles with centers")
