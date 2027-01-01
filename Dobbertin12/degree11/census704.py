"""Joint classification at 704. Run verify_class704.sh with assertions on."""
from collections import Counter
from pathlib import Path
import subprocess
from check_high640 import np, wh, rank
import check_nine648 as cuts
from check_high680 import possible

here = Path(__file__).resolve().parent
groups = [('pencil','p',149), ('triples','t',65), ('boundary','b',368), ('high','h',110)]

def models():
    for name,prefix,count in groups:
        rows = (here/(name+'704_models.txt')).read_text().splitlines()
        assert len(rows)==count
        for i,row in enumerate(rows):
            d,*a=map(int,row.split())
            yield prefix+str(i),(d,a)

def sections():
    short=[]
    long=[]
    for kind,m,*tail in cuts.survivors(704)[0]:
        if m<288:
            short.append((kind,m))
            if kind=='boundary': assert tail[0]==64
            continue
        r,=tail
        if not possible(11,704,m) or not possible(10,m,r):continue
        if kind!='third':
            assert (kind,r) in [('factor9',96),('triples9',112)]
            long.append((m,r,None))
            continue
        for t,case in cuts.third_cut(r,2*m-4*r,[],''):
            if possible(9,r,t):
                assert (t,case) in [(32,'A'),(56,'B'),(64,'?')],(t,case)
                long.append((m,r,t))
    print('short',short)
    print('long',long)
    assert short==[('factor',128),('factor',192),('factor',224),('triples',224),
                   ('boundary',256),('boundary',264),('boundary',272)]
    assert long==[(288,96,None),(288,112,None),(296,96,None),(296,112,None),
                  (304,112,None),(312,136,56),(320,128,32),(320,136,56),
                  (320,140,56),(320,144,56),(328,140,56),(328,144,56),(328,152,64)]
    sums=[(i,sorted(cuts.T9[i])) for i in sorted(cuts.T9) if 64<=i<=144]
    print('section sums',sums)

if __name__=='__main__':
    assert __debug__
    sections()
    seen=[]
    M=Counter()
    for tag,(d,mon) in models():
        X=np.arange(1<<d)
        assert len(set(mon))==len(mon) and min(mon)>=0 and max(mon)<len(X)
        t=sum(((X&v)==v).astype(int)for v in mon)%2
        w=wh(1-2*t)
        assert rank(list(map(int,np.flatnonzero(w))))==d
        assert max(v.bit_count() for v in mon)==3 and t.sum()*2048==704*len(t)
        peak=max(abs(w[1:]))*(2048//len(t))
        m=int((1408-peak)//4)
        assert m>0 and 6<=d<=11
        M[m,d]+=1
        seen.append(' '.join(map(str,[d]+mon)))
        print(tag,m,d)
    out=subprocess.run(['./equiv'],text=True,input='\n'.join(seen)+'\n',
                       capture_output=True,check=True)
    assert out.stdout.splitlines()==seen and len(seen)==692
    for m in sorted(set(x for x,d in M)):
        assert m>0 and 6<=d<=11
        print(m,*[M[m,d] for d in range(6,12)])
    print('distinct classes',len(seen))
