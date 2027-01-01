"""Exact integer and transform checks for close548.md. Pass the C++ output file."""
from check_bal548 import *
X=1-Z;M=t['M'];r0=rows+[(tv,0)]
classes=t['D']+2*t['pi']+4*t['P']
gamma=1-2*Q
P=np.isin(ec,[0,1,6]).astype(int)
ep=1-2*L
def norm(D,E):
    a = (2-4*D+8*E+7)%16-7
    i = (4*D+8*(P^E)+8)%16-8
    u = abs(wh((a-i)*gamma))
    h = abs(wh((a+i)*ep))
    return not np.any((u+h)%1024) and not np.any(u%1024) and (u+h).sum()<16384+2048
def tests(dx):
    return r0 + [(X*(classes==i), int(sum(dx==i))) for i in range(8)]
def unpack(z):
    v=np.unpackbits(np.array(z,np.uint64).view(np.uint8),bitorder='little').astype(int)
    return v[:1024],v[1024:]
def read(fname):
    return np.array([list(map(int,l.split())) for l in open(fname)],np.uint64)
def gather(records):
    out={}
    for j,row in enumerate(records):
        D,E=unpack(row)
        dx=D+2*E+4*P
        sig=tuple(map(int,np.bincount(dx,minlength=8)))
        out.setdefault(sig,[]).append(j)
    return out

def cost(r,c):
    coeff,theta,A,B=c
    assert isinstance(theta,int) and 0<=theta<=10**10 and len(A)==len(B)==8
    assert all(isinstance(i,int) and abs(i)<=10**10 for i in A+B)
    A,B = np.array(A),np.array(B)
    lhs=(1-2*M)*(A[classes]*t['u']+B[classes]*t['v'])+theta*t['c']
    return verify((r,-lhs,Z,[1024,1024]), [1,coeff])

def run(source):
    records=read(source)
    assert records.shape==(76806,32)
    out=gather(records)
    certs={tuple(sig):cs for sig,cs in json.loads(Path(__file__).with_name('close548.json').read_text())}
    assert sorted(out)==sorted(certs) and len(out)==89
    plain=spec=sparse=0
    for sig,ii in out.items():
        D,E=unpack(records[ii[0]])
        r=tests(D+2*E+4*P)
        csts=[(c,cost(r,c)) for c in certs[sig]]
        if any(k<0 and not (c[1] or any(c[2]+c[3])) for c,k in csts):
            plain+=len(ii)
            continue
        for ids in np.array_split(np.array(ii),1+len(ii)//128):
            dx=np.stack([D+2*E+4*P for D,E in map(unpack,records[ids])])
            ruled=np.zeros(len(dx),bool)
            for (coeff,theta,alpha,beta),k in csts:
                a,b=np.array(alpha)[dx],np.array(beta)[dx]
                bound=np.maximum(abs(wh(a*gamma)),32*theta).sum(-1)+abs(wh(ep*b)).sum(-1)
                ruled |= np.array([int(u)+k<0 for u in bound])
            spec+=int(ruled.sum())
            for i in ids[~ruled]:
                assert norm(*unpack(records[i]))
                sparse+=1
    print('Ordinary, Fourier, sparse',plain,spec,sparse)
    assert plain+spec+sparse==76806

def check_id():
    # Reduction of (2) independent of mixed coordinate changes.
    # Difference is affine in K modulo cubics after cancelling Γ(K).
    Cr=delta^L
    E=((G-1+4*B)//8)%2
    hi=np.bitwise_count(x)>=4
    for r in range(64):
        for s in (0,1):
            lam=L^L[x^r]^s
            C=Cr[x^r]
            for a in range(64):
                phi=np.bitwise_count(e&a).astype(int)%2
                q=Q^L^lam^phi
                m=L^phi
                U=B^C^A^q*m^phi*Q
                assert not anf(U)[np.bitwise_count(x)>2].any()
                z=E^(B^q)*U^sq(U)^(1^q)*(C^m*(U^B))
                z^=A*C^phi*(A^Q*C)
                assert not anf(z)[hi].any()
                # Variation by a general K contributes
                # [U+B+q+(1+q)m+C+A+Q+phi Q] K.
                assert not anf(U^B^q^(1^q)*m^C^A^Q^phi*Q)[np.bitwise_count(x)>1].any()

if __name__=='__main__':
    import sys
    check_id()
    run(sys.argv[1])
