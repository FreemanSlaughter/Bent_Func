"""Integer certificates and norm comparison at the varying balanced boundary."""
from pathlib import Path
import json
from functools import cache
from itertools import product
import numpy as np
from check_bal544 import model
from check_bal10 import wh, verify


def states():
    rows, y = model()
    rows = rows + [(y['PX'], 64), (y['H'], 0), (-y['pi'], -8)]
    # Split the ambiguous type G=1 on L=1 by sign of gamma S.
    ids = np.arange(len(y['Z']))
    extra = ids[(y['Z']*y['M'] == 1) & (y['G'] == 1)]
    T = np.r_[y['M'] * np.sign(y['G']), -np.ones(len(extra))].astype(int)
    take = np.r_[ids, extra]
    y = {k:v[take] for k,v in y.items()}
    rows = [(v[take], n) for v,n in rows]
    Z,M,G,c,l = [y[k] for k in ('Z','M','G','c','l')]
    split = ((T == -1) & (G == 1)).astype(int)
    rows += [(split,36), (-split,-36)]
    for w in (c,l):
        for s in (-1,1):
            rows += [(s*T*w,1536), (s*(G-2*T)*w,4096)]
    y['V1'] = ((c-l-2*(G-4*T))//16 % 2) * Z
    y['cost'] = Z*((1-y['D'])*y['V'] + (1-(y['D']^M))*y['V1'])
    y['diff'] = Z*(y['V']^y['V1'])
    y['outside'] = Z*(1-M)*y['V']
    return rows,y


rows,y = states()
Z,M = y['Z'],y['M']
X = 1-Z
r0 = rows + [(y['diff'],0), (y['V'],0)]
gamma = np.array([1-2*(((i%64).bit_count()+1)//2%2) for i in range(1024)])
P = (np.arange(1024)<64).astype(int)
classes = y['D']+2*y['pi']+4*y['P']


def bounds():
    h,c = y['diff'], y['cost']
    r1 = rows+[(h,128),(-h,-128)]
    r2 = r1+[(-c,-44)]
    yield rows,h,192
    yield r1,c,45
    yield r1,y['outside'],32
    yield r2,y['pi'],9
    yield r2,-y['DX'],-440
    yield rows+[(h,0)],y['V'],82
    yield rows+[(h,0),(-y['V'],-64)],c,42
    yield r0,(3-2*y['PX'])*y['pi'],101


@cache
def forms():
    terms = [x for x in range(16) if x.bit_count()==2]
    signs = []
    for p in range(64):
        f = np.array([1-2*(sum(p>>i&1 for i,w in enumerate(terms) if w&x==w)%2)
                      for x in range(16)])
        if max(abs(wh(np.tile(f,64))))==256:
            signs.append(np.repeat(f,64))
    assert len(signs)==28
    return np.array(signs)


def unpack(words):
    return np.array([x>>i&1 for x in words for i in range(64)])


def norm(D,E):
    a = (2-4*D+8*E+7)%16-7
    i = (4*D+8*(P^E)+8)%16-8
    u = abs(wh((a-i)*gamma))
    if u.sum()>10240 or any(u%1024): return False
    h = wh(forms()*(a+i))
    return not np.any(h%1024) and max(abs(h).sum(axis=1))<=6144


def tests(D,E):
    # Prescribed cardinalities of X states. M is used only to undo sign normalization.
    dx = D+2*E+4*P
    return r0 + [(X*(classes==i), int(sum(dx==i))) for i in range(8)],dx


def proof(r,dx,c):
    # Use multipliers for local inequalities, then one joint transform test.
    # Integer coefficient caps keep Walsh transforms safely inside int64.
    coeff,theta,A,B = c
    assert 0<=theta<=10**10 and len(A)==len(B)==8
    assert max(map(abs,A+B))<=10**10
    A,B = np.array(A),np.array(B)
    lhs = (1-2*M)*(A[classes]*y['u']+B[classes]*y['v'])+theta*y['c']
    rhs = int(np.maximum(abs(wh(A[dx]*gamma)), 32*theta).sum())
    rhs += abs(wh(forms()*B[dx])).sum(axis=1)
    u = verify((r, -lhs, Z, [1024,1024]), [1,coeff])
    return rhs+u



def identities():
    # Four-bit carry and the two lifts on every Hamming layer.
    E = np.array([i.bit_count() for i in range(16)])
    L = np.isin(E,[0,3,4]).astype(int)
    S = L-2*(E==4)
    assert set(abs(wh(np.tile(S,64))))=={0,256}
    af = np.array([[(j&i).bit_count()%2 ^ (i>>4) for j in range(16)] for i in range(32)])
    for lam,phi in product(af,repeat=2):
        # P + delta + L*lambda must have degree at most two.
        m=L^phi
        a=15
        for i in (1,2,4,8):
            if (lam*L)[np.arange(16)&i==0].sum()%2: a ^= i
        x=1-2*(lam^phi)
        b=(1-2*m)-2*x*S+4*(np.arange(16)==a)+2*phi*x
        assert ((1-2*(E%2)) @ b)%16 == 8*(1-m[a])
    from check_bal10 import definitions
    B,r,d,unused = definitions(464)
    G = r*d
    vals = np.array([i.bit_count() for i in range(64)])
    A = np.isin(vals,[0,5,6]).astype(int)
    Q = (vals+1)//2%2
    assert max(abs(wh(np.tile(1-2*(A^Q),16))))==16*20
    count=0
    for e in range(16):
        idx = e+16*(np.arange(64) ^ (63*(E[e]%2)))
        t = (1-2*Q)*S[e]
        assert np.array_equal(G[idx], (1-2*L[e])*(1-4*A)+2*t)
        assert np.all((G[idx]-4*t-1-4*(B[idx]^L[e]))%8==0)
        count+=int(sum((G[idx]==1)&(t==-1)))
    assert count==36


def verify_all(source):
    identities()
    c0,cs = json.loads(Path(__file__).with_name('close544.json').read_text())
    for (r,obj,lim),c in zip(bounds(),c0,strict=True):
        z = verify((r,obj,Z,[1024,1024]),c)
        print('Upper bound',z//c[0],'required below',lim)
        assert z<lim*c[0]
    words = [list(map(int,row.split())) for row in source if row.strip()]
    assert len(words)==len(cs)==576
    sparse = 0
    for row,c in zip(words,cs):
        assert len(row)==32
        D,E=unpack(row[:16]),unpack(row[16:])
        if not c:
            assert norm(D,E)
            sparse+=1
        else:
            r,dx=tests(D,E)
            assert np.all(np.min([proof(r,dx,t) for t in c],axis=0)<0)
    print('Fourier exclusions',len(cs)-sparse,'sparse norm exclusions',sparse)


if __name__=='__main__':
    import sys
    with open(sys.argv[1]) as f:
        verify_all(f)
