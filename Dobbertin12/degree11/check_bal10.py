"""Check integer certificates for balanced T and J independent of z.
Needs NumPy, but no optimization package. See bal10.md."""
import json
from pathlib import Path
from itertools import product
from collections import defaultdict
import numpy as np

def definitions(w):
    def m(x):
        a={464:-1,520:-2,528:0}[w]
        for k in {464:[10],520:[6,2,2],528:[4,4,-2]}[w]:
            a+=(1 if k>0 else -1)*(((x%(1<<abs(k))).bit_count()+1)//2)
            x>>=abs(k)
        return a
    M=np.array([m(i) for i in range(1024)])
    B=((M%4==0)|(M%4==3)).astype(int)
    r=1-2*(M%2)
    d=2*M-3
    E=((r*(1-4*B)-d)//8)%2
    assert np.all((r*(1-4*B)-d)%8==0) and 2*sum(B)==w
    return B,r,d,E

def even():
    for h in (0,1):
        for a,i in product(range(-18,19,4),range(-16,17,4)):
            if (a-2+4*h)%8 or (i-4*h)%8:continue
            u,v=a-i,a+i
            P=((v-2)//8)%2
            yield dict(X=1,h=h,pi=((a-2+4*h)//8)%2,H=P^h,P=P,u=u,v=v,
                       es=u*u,et=v*v,origin=int(i==0),gb=(1-2*h)*v,ga=(1-2*h)*u)

def odd(j,R=1):
    for a,b in product(range(-15+4*j,18,8),repeat=2):
        c,l=a+b,a-b
        L=l//8%2
        yield dict(Z=1,j=j,c=c,l=l,L=L,M=j^L,es=c*c,et=l*l,os=c*c,ot=l*l,
                   dtest=R*c,V=(a-R)//8%2,off=((a-R)//8%2)*(1-j),R=R)

def arrays(states):
    return {k:np.array([row.get(k,0) for row in states],dtype=np.int64)
            for k in set().union(*states)}

def wh(a):
    a=a.copy()
    for i in range(10):
        q=a.reshape((-1,2,1<<i))
        x=q[:,0,:].copy()
        q[:,0,:]+=q[:,1,:]
        q[:,1,:]=x-q[:,1,:]
    return a

def comparison(w=0,restrictions=(),candidate=None):
    if not w:
        states=[*even(),*odd(0),*odd(1)]
    else:
        B,r,d,E=definitions(w)
        types=sorted(set(zip(B,r*d)))
        states=[row for row in even() if row['P']==0]
        for j,R in types:
            states.extend(row for row in odd(j,R) if row['L']==0)
    y=arrays(states)
    # All entries of rows are lhs <= rhs.
    rows=[]
    def add(a,b):rows.append((a,int(b)))
    def eq(a,b):add(a,b);add(-a,-b)
    eq(y['es'],1024**2);eq(y['et'],1024**2)
    for s in (-1,1):
        add(s*y['v'],1024)
        add(y['c']+s*y['u'],32768)
        add(s*32*y['u']+y['os'],1024**2)
    add(32*y['c']-y['os'],0)
    for name in ('M','h','H','j'):add(-y[name],-232)
    add(-y['origin'],-1)
    if w:
        for j,R in types:
            eq(y['Z']*(y['R']==R)*(y['j']==j),np.count_nonzero((B==j)&(r*d==R)))
        for s in (-1,1):add(s*y['dtest'],6144 if w==464 else 7168)
        for name,lo,hi in restrictions:
            add(y[name],hi);add(-y[name],-lo)
        if candidate is not None:
            D=candidate
            G=wh(1-2*D);H=wh((1-2*D)*r)
            eq(y['h'],sum(D))
            add(y['gb'],sum(abs(G)))
            for a in range(11):
                add(4*y['ga']+a*y['c'],sum(np.maximum(4*abs(H),32*a)))
    return rows, y['pi'] if w else y['P']+y['L'],y['Z'], [1024,1024]

def verify(data,cert):
    rows,obj,grp,sz=data
    den,terms=cert
    assert isinstance(den,int) and den>0
    lhs=[den*int(x) for x in obj]
    bound=0
    for i,x in terms:
        assert isinstance(x,int) and x>=0
        a,b=rows[i]
        bound+=x*int(b)
        lhs=[v-x*int(c) for v,c in zip(lhs,a)]
    return bound+sum(int(n)*max(lhs[i] for i in np.flatnonzero(grp==j)) for j,n in enumerate(sz))
def polar_word(g,a):
    x=np.arange(1024)
    word=np.zeros_like(x)+(a>>10)
    top=np.zeros_like(x);sq=top.copy()
    for i in range(10):
        if a>>i&1:word^=x>>i&1
        for j in range(i):
            if g&1:
                pair=(x>>i)&(x>>j)&1
                sq^=top&pair
                top^=pair
            g>>=1
    return word^top,sq

def decode(w,g,a):
    U,sq=polar_word(g,a)
    B,r,d,E=definitions(w)
    x=np.arange(1024)
    S=E^(U&B)^(U&(r<0))^sq
    for q in range(3,-1,-1):
        for mask in range(1024):
            if mask.bit_count()!=q:continue
            z=S
            for i in range(10):
                if mask>>i&1:z=z^z[x^(1<<i)]
            if z.sum()>512:S^=((x&mask)==mask)
    return B^U,S

def stabilizer(D,S):
    x=np.arange(1024)
    aug=x+1024*np.array([i.bit_count()%2 for i in range(1024)])
    classes=[]
    for i in range(11):
        for c in classes:
            j=c[0]
            perm=(aug^(((aug>>i^aug>>j)&1)*((1<<i)+(1<<j))))&1023
            if np.array_equal(D,D[perm]) and np.array_equal(S,S[perm]):
                c.append(i)
                break
        else:classes.append([i])
    gs=defaultdict(list)
    for i,b in enumerate(aug):
        key=tuple(sum((int(b)>>j)&1 for j in c) for c in classes)
        gs[key].append(i)
    return gs

def orbit(w,g,a):
    D,S=decode(w,g,a)
    B,r,d,E=definitions(w)
    blocks={464:[10],520:[6,2,2],528:[4,4,2]}[w]
    gs=defaultdict(list)
    for i in range(1024):
        k=i
        key=[]
        for n in blocks:
            key.append(((k%(1<<n)).bit_count()+1)//2);k>>=n
        gs[tuple(key)].append(i)
    if w==464:gs=stabilizer(D,S)
    indices=[];states=[]
    for z,group in enumerate(gs.values()):
        i=group[0]
        assert all(np.all(v[group]==v[i]) for v in [D,r,d,S])
        for row in even():
            if row['P'] or row['h']!=D[i] or row['pi']!=S[i]:continue
            indices.append(2*z);states.append(row)
        for row in odd(B[i],r[i]*d[i]):
            if row['L'] or row['V']:continue
            indices.append(2*z+1);states.append(row)
    y=arrays(states)
    grp=np.array(indices)
    mult=np.array([len(g) for g in gs.values()])[grp//2]
    sign=np.array([r[g[0]] for g in gs.values()])[grp//2]
    H=np.array([[1]])
    for _ in range(10):H=np.block([[H,H],[H,-H]])
    W=np.unique(np.stack([H[:,x].sum(axis=1) for x in gs.values()],axis=1),axis=0)
    rows=[]
    for term in (y['v'],sign*y['l'],sign*(y['u']+y['c']),sign*(y['u']-y['c'])):
        for line in W:
            A=line[grp//2]*term
            rows.extend([(A,1024),(-A,1024)])
    for n in ('es','et'):
        rows.append((-y[n]*mult,-1024**2))
    return rows,0*y['v'],grp,[1]*(2*len(gs))

def tests():
    yield 'combined',comparison(),256
    for w in (464,520,528):
        yield str(w)+'-zero',comparison(w,[('V',0,0)]),{464:62,520:36,528:34}[w]
        ranges={464:[(22,24)],520:[(8,24),(16,18),(18,16),(22,14),(24,12)],
                528:[(14,16),(16,14),(20,12)]}
        for n,k in ranges[w]:
            yield f'{w}-flat-{n}',comparison(w,[('V',64,64),('off',n,1024)]),k
        n=24 if w==464 else 8
        yield f'{w}-96',comparison(w,[('V',96,96),('off',n,1024)]),12
        if w==464:
            yield '464-112',comparison(w,[('V',112,120),('off',18,1024)]),12
            yield '464-larger',comparison(w,[('V',124,1024)]),12
        else:
            yield f'{w}-larger',comparison(w,[('V',112,1024)]),12

def check(cases,certificates):
    for name,data,limit in tests():
        proof=certificates[name]
        upper=verify(data,proof)
        assert upper<limit*proof[0]
        print(name,'upper floor',upper//proof[0],'required below',limit)
    for w,g,a in sorted(set(cases)):
        D,S=decode(w,g,a)
        key=f'{w}-{g}-{a}'
        if S.sum()>{464:60,520:34,528:32}[w]:
            print(key,'fails cubic decoding')
            continue
        tag,proof=certificates['case-'+key]
        if tag=='sign':
            data=comparison(w,[('V',0,0)],D)
            upper=verify(data,proof)
            assert upper<int(S.sum())*proof[0]
            print(key,'h',int(D.sum()),'parity',int(S.sum()),'upper floor',upper//proof[0])
        else:
            assert tag=='orbit' and verify(orbit(w,g,a),proof)<0
            print(key,'h',int(D.sum()),'parity',int(S.sum()),'orbit contradiction')

def auxiliary_checks():
    x=np.arange(1024)
    M=np.array([x*0+1]+[x>>i&1 for i in range(10)])
    for w in (464,520,528):
        B,r,d,E=definitions(w)
        assert sum(E)==(12 if w==464 else 28)
        assert sum(abs(wh(d)))==(6144 if w==464 else 7168)
        G=((M*E)@M.T)%2
        assert not G[0].any()
        for i in range(1,11):
            j=i+np.flatnonzero(G[i:,i])[0]
            G[[i,j]]=G[[j,i]]
            for k in range(i+1,11):
                if G[k,i]:G[k]^=G[i]
        print('w',w,'E weight',int(sum(E)),'affine Gram rank 10')

if __name__=='__main__':
    import sys
    auxiliary_checks()
    cases=[]
    tiny=[]
    for line in sys.stdin:
        terms=line.split()
        if not terms:continue
        if terms[0]=='pass':
            w,g,a=map(int,terms[1:4])
            assert w in (520,528)
            cases.append((w,g,a))
        if terms[0]=='tiny':tiny.append(tuple(map(int,terms[1:])))
        if terms[0]=='decoded':
            g,a,t=map(int,terms[1:4])
            D,S=decode(464,g,a)
            assert sum(D)==int(terms[5]) and sum(S)==t
            cases.append((464,g,a))
    assert sorted(tiny)==[(0,0,12),(0,1024,12)]
    assert [sum(w==v for w,g,a in cases) for v in (464,520,528)]==[39,4,4]
    assert len(set(cases))==47
    check(cases,json.loads(Path(__file__).with_name('bal10.json').read_text()))
    print('All 47 balanced cases rejected')
