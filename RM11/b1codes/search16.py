"""Optional separating vector search. Requires NumPy. Write vectors to a new file via stdout."""
import numpy as np
from models16 import q, models, points

def check(Y, i):
    target = np.repeat(14,16)
    if i >= 0: target[i] -= 40
    z=target.copy()
    for _ in range(1024):
        val=Y@z
        if i < 0:
            top=np.argsort(-val, kind="stable")[:32]
        else:
            order=np.argsort(-val, kind="stable")
            top=np.r_[order[Y[order,i]>0][:3],order[Y[order,i]<0][:29]]
        if val[top].sum()<target@z:
            print(*labels, i, *z.tolist())
            return True
        z+=target-Y[top].sum(axis=0)
    return False

for size in (6,10):
    phase=np.array([(-1)**q(x) for x in range(1024)])
    for labels, reps in models(size):
        if labels is None:
            continue
        E=points(labels)
        Y=phase[np.arange(1024)[:,None] ^ E]
        for i in [-1] + list(reps):
            check(Y,i)
