"""Integer certificates and decoded signs for bal552.md."""
from pathlib import Path
import json
import numpy as np
import check_bal10 as earlier

def definitions(model):
    x = np.arange(1024)
    p = lambda v: np.array([(int(i).bit_count()+1)//2 for i in v])
    P = ((x&48)==0)*(((x>>6)^(x>>9))&1)
    m0 = p(x&15)
    m1 = p(x&48)+p(x&192)+p(x&768)
    m = m1-m0 if model==1 else m1+m0-2
    if model==2: P=np.zeros_like(x)
    B = np.isin(m%4,[0,3]).astype(int)^P
    r = 1-2*(m%2)
    d = 2*m-3+4*P
    assert np.all((r*(1-4*B)-d)%8==0) and B.sum()==276
    E = ((r*(1-4*B)-d)//8)%2
    assert sum(E)==(44 if model==1 else 20)
    return B,r,d,E

def records():
    for model in [1,2]:
        B,r,d,E=definitions(model)
        cost=sum(abs(earlier.wh(d)))
        print('Class',model,'lift absolute sum',cost,'weight E',sum(E))
        assert cost==(8192 if model==1 else 7168)
        for condition,cap in [
            ([('V',0,0)],18 if model==1 else 28),
            ([('V',64,64),('off',8 if model==1 else 0,1024)],24 if model==1 else 18),
            ([('V',96,1024)],14 if model==1 else 6),
        ]:
            rows,obj,group,sizes=earlier.comparison(model,condition)
            # Update only the two signs of the comparison with d.
            assert sum(b==7168 for a,b in rows)==2
            rows=[(a,int(cost) if b==7168 else b) for a,b in rows]
            yield (rows,obj,group,sizes),cap
    for polar,aff in [(0,0),(17592186044479,783),(16447,63),(134217791,207)]:
        D,pi=earlier.decode(2,polar,aff)
        print('Decoded',polar,aff,'D',sum(D),'pi',sum(pi))
        yield earlier.comparison(2,[('V',0,0)],D),int(sum(pi))

def check():
    first=json.loads(Path(earlier.__file__).with_name('bal10.json').read_text())['combined']
    bound=earlier.verify(earlier.comparison(),first)//first[0]
    print('Bound on weight sum for initial parities',bound)
    assert bound<=209
    old=earlier.definitions
    earlier.definitions=definitions
    try:
        proofs=json.loads(Path(__file__).with_name('bal552.json').read_text())
        tests=list(records())
        assert len(proofs)==len(tests)
        for (data,threshold),proof in zip(tests,proofs):
            upper=earlier.verify(data,proof)
            print('Upper bound',upper//proof[0],'threshold',threshold)
            assert upper<proof[0]*threshold
    finally:
        earlier.definitions=old

if __name__=='__main__':
    check()
