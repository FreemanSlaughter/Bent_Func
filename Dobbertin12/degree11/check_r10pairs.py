"""Exact dual checks for the sum/difference comparison at polar rank ten.
Run python3 check_r10pairs.py with r10pairs.json beside the script.
"""
from itertools import combinations, product
from functools import cache
from pathlib import Path
from ast import literal_eval
import json

# Each exterior form is a set of coordinate masks.
def basis(d):
    return [sum(1<<a for a in I) for I in combinations(range(10),d)]

D=[basis(i) for i in range(4)]
Q=[(1<<i)|(32<<i) for i in range(5)]

def mul(f,g):
    h=set()
    for a in f:
        for b in g:
            if not a&b:
                h.symmetric_difference_update([a|b])
    return h

def sq(f):
    h=set()
    for a,b in combinations(f,2):
        if not a&b:
            h.symmetric_difference_update([a|b])
    return h

def rank(v):
    d={}
    for x in v:
        while x:
            k=x.bit_length()
            if k not in d:
                d[k]=x
                break
            x^=d[k]
    return len(d)

def hr(f):
    return rank([sum(x^a for x in f if x&a) for a in D[1]])//2

@cache
def gram(h):
    if not h:
        return 0
    k=(10-h[0].bit_count())//2
    r=[rank([sum(1<<(x|a) for x in h if not x&a) for a in D[d]]) for d in range(k+1)]
    return max(1<<(2*k),2*sum(r[:-1])+r[-1])

def forms(n=5,b=0):
    if n==0:
        yield []
    for k in range(1,n+1):
        for a in range(1<<k):
            p=[(1<<(b+1+i))|(1<<(b+5+i)) for i in range(k-1)]
            p.extend((1<<(b+i))|(1<<(b+4+k)) for i in range(k) if a>>i&1)
            for t in forms(n-k,b+k):
                yield p+t

def floors():
    r=[0,0,64,128,184,232]
    out={}
    count=0
    for p in forms():
        count+=1
        i,j=hr(p),hr(set(p)^set(Q))
        d=out.setdefault((i,j),{})
        F=[sq(Q),sq(p),mul(Q,p)]
        for m in range(1,8):
            h=set()
            for b in range(3):
                if m>>b&1:
                    h^=F[b]
            for k,g in enumerate(([0],Q,p,set(p)^set(Q))):
                v=gram(tuple(sorted(mul(h,g))))
                d[m,k]=min(d.get((m,k),1024),v)
    assert count==512 and len(out)==21
    for (i,j),d in out.items():
        for m in range(1,8):
            d[m,0]=max(d[m,0],2*max(d[m,k] for k in [1,2,3]),{1:232,2:r[i],7:r[j]}.get(m,0))
    return out

def states(e):
    # phase=0 uses X, phase=1 uses Z. x,y are the two raw integers.
    for phase,q in product((0,1),repeat=2):
        r=1-2*q
        t=q^e
        if phase:
            for a,b in product(range(-15,18,4),repeat=2):
                x=a*r
                y=b*r*(1-2*e)
                f=((a-1)//4)%2
                g=((b-1)//4)%2
                m=f^g
                w=x-(1-2*e)*y-4*m
                assert w%8==0
                yield phase,q,x,y,f,g,m,(w//8)%2
        else:
            for x,y in product(range(-16-2*q,19,4),range(-16-2*t,19,4)):
                f=((x-2*q)//4)%2
                g=((y-2*t)//4)%2
                m=f^g
                w=(x+y)*(1-2*m)-2 if e else x-y-4*m
                assert w%8==0
                yield phase,q,x,y,f,g,m,(w//8)%2

def inequality(tag,state,t,i,j,bounds):
    phase,q,x,y,f,g,m,u=state
    # Return local coefficient followed by total upper bound.
    N=1024
    if tag=='origin':
        return -int(phase==q==x==0),-1
    if tag in ('Parseval1-','Parseval-1-'):
        s=1 if tag=='Parseval1-' else -1
        return -(x+s*y)**2,-N*N
    if tag in ('0n+','1n+'):
        return int(phase==int(tag[0])),N
    if tag=='0q+':
        return (1-phase)*q,t
    p,kind,*args=tag
    A=int(phase==p)
    masks=[0,q,m,q^m]
    ranks=[0,5,i,j]
    if kind=='weight lo':
        z,=args
        return -A*masks[z],-512+(512>>ranks[z])
    if kind=='weight':
        h,bq,bm,z,flip,flipmask=args
        mask=(masks[z]^flipmask) if z else 1
        word=(f*(h&1))^(u*((h>>1)&1))^(q*m*(h>>2))^(bq*q)^(bm*m)^flip
        return -A*mask*word,-bounds[h,z]
    assert kind in ('occ','F')
    s,z,sign=args
    D=(x+s*y)*A
    a=sign*(1-2*masks[z])*D
    k=1<<ranks[z]
    return (a,N*k) if kind=='F' else (k*a-D*D,0)

def check(t,i,j,bounds,proof):
    e=int(t==1024)
    scale,terms=proof
    assert type(scale) is int and scale>=0
    weights=[(literal_eval(tag) if tag[0]=='(' else tag,mult) for tag,mult in terms.items()]
    assert all(type(v) is int and v>0 for _,v in weights)
    limit=None
    for state in states(e):
        a=b=0
        for tag,mult in weights:
            v,w=inequality(tag,state,496 if e else t//2,i,j,bounds)
            a+=mult*v
            b+=mult*w
        phase,q,x,y,f,g,m,u=state
        assert a>=scale*phase*(f+g)
        if limit is None:
            limit=b
        assert limit==b
    if scale==0:
        assert limit<0
        return None
    return 4*(limit//(4*scale))

if __name__=='__main__':
    table=floors()
    cert=json.loads(Path(__file__).with_name('r10pairs.json').read_text())
    assert len(cert)==63
    print('P P+Q  t992 t1024 t1056  (upper bounds on w)')
    results={}
    for (i,j),bounds in sorted(table.items()):
        d=[check(t,i,j,bounds,cert[f'{i}{j}-{t}']) for t in (992,1024,1056)]
        print(i,j,*[x if x is not None else 'excluded' for x in d])
        results[i,j]=d
    assert results[5,5]==[None]*3 and results[4,5][0]==results[5,4][0]==None
    assert max(results[0,5])<696
    print('Maxima',*[max(a[k] or 0 for a in results.values()) for k in range(3)])
