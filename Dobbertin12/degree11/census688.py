"""Joint signed Walsh census at weight 688. Run verify_class688.sh."""
from collections import Counter
from pathlib import Path
import subprocess
import numpy as np
import pencil688
import check_triples688
from check_high640 import anf, wh, rank
from check_nine648 import survivors
here=Path(__file__).resolve().parent

def models():
    yield 'A30',pencil688.A30
    for i,pair in pencil688.MODELS.items():
        yield f'P{i:02}',pair
    for i in range(18):
        a=check_triples688.model(i)
        yield 't'+str(i),(len(a).bit_length()-1,anf(a))
    for name,prefix in [('boundary','b'),('high','n')]:
        for i,row in enumerate((here/(name+'688_models.txt')).read_text().splitlines()):
            d,*a=map(int,row.split())
            yield prefix+str(i),(d,a)

if __name__=='__main__':
    assert __debug__
    short=[a for a in survivors(688)[0] if a[1]<288]
    print('short',short)
    assert [a[:2] for a in short]==[('factor',128),('factor',192),('factor',224),
        ('triples',224),('boundary',256),('boundary',264),('boundary',272)]
    assert all(a[2]==64 for a in short[-3:])
    seen=[]
    M=Counter()
    for tag,(d,mon) in models():
        X=np.arange(1<<d)
        t=sum(((X&v)==v).astype(int)for v in mon)%2
        w=wh(1-2*t)
        assert rank(list(map(int,np.flatnonzero(w))))==d
        assert max(v.bit_count() for v in mon)==3 and t.sum()*2048==688*len(t)
        peak=max(abs(w[1:]))*(2048//len(t))
        m=int((1376-peak)//4)
        M[m,d]+=1
        seen.append(' '.join(map(str,[d]+mon)))
        print(tag,m,d)
    out=subprocess.run(['./equiv'],text=True,input='\n'.join(seen)+'\n',
                       capture_output=True,check=True)
    assert out.stdout.splitlines()==seen and len(seen)==89
    for m in sorted(set(x for x,d in M)):
        print(m,*[M[m,d] for d in range(9,12)])
    print('distinct classes',len(seen))
