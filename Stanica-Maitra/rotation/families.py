"""Search the magnitude-16 families in remaining.tsv.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
from itertools import combinations
from functools import reduce
from operator import xor
from csv import DictReader
from subprocess import run
from random import Random
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
import extreme as E

Z=E.Z
def indices():
    return [r for r in DictReader(open('remaining.tsv'),delimiter='\t') if r['absolute_sum']=='16']

def initialize():
    b=E.basis()
    E.sig=[E.projection(m) for p,m in b]
    assert all(s.bit_count()<=1 for s in E.sig)
    E.chosen=[E.sig.index(1<<j) for j in range(13)]
    E.free=[i for i in range(73) if i not in E.chosen]
    E.tables=[E.truth(p) for p,m in b]
    E.cols=[E.expansion(E.free_column(i)) for i in E.free]
    assert len(E.cols)==60
    E.eq=E.equations(E.tables)
    assert all(max(E.degree(k)[0] for k in E.bits(E.truth(x)))<=1 for x in E.cols[25:])
    assert all(max(E.degree(k)[0] for k in E.bits(E.truth(x)))==0 for x in E.cols[55:])
    E.rows=[rows(t) for t in E.cols]
    assert all(not x[0] and x[-1].bit_count() in (0,128) for x in E.rows[25:])

def rows(t):
    return [sum((t>>((i<<7)|z)&1)<<i for i in range(128)) for z in Z]

def normalized(k):
    terms=[u for i in E.bits(k) for u in E.orbit(([1]+E.labels)[i]) if u<128]
    f=[sum(x&y==y for y in terms) for x in range(128)]
    assert sum(v%2 for v in f)==64
    w=[sum(1-2*((f[x]+(x&z).bit_count())%2) for x in range(128)) for z in Z]
    assert w[-1]==16 and set(map(abs,w))=={0,16}
    return w

def polynomials(fixed,origin):
    g=E.restrict(fixed)
    d=E.Echelon()
    for k,v in g.items():
        if k.bit_count()==3 and (k>>25).bit_count()>=2:d.insert(v)
    g={k:d(v) for k,v in g.items() if d(v)}
    q=E.Echelon()
    for k,v in g.items():
        if (k>>25).bit_count()>=2:
            assert k.bit_count()==2 and k>>55==0
            q.insert(v)
    l=E.Echelon()
    for v in g.values():l.insert(q(v))
    assert len(d.d)==40 and (len(l.d),len(q.d)) in [(13,49),(18,44)]
    def pack(v,idx):return sum((v>>j&1)<<i for i,j in enumerate(idx))
    qr,lr=sorted(q.d),sorted(l.d)
    P={k:[pack(q(v),lr)<<17,pack(v,qr)] for k,v in g.items()}
    # Sum signs on one representative of each t,t+z pair. Keep wt/4 mod 2
    # on this quotient, the same parity as m(z)/16. Exclude z=1 and 127
    # since both are tested directly. Products of four or more coefficient
    # bits have coefficient divisible by eight in the integer weight.
    for j,z in enumerate(Z[1:-1],1):
        mask=sum(1<<t for t in range(128) if not t&(z&-z))
        p=origin[j]&mask
        T=[w[j]&mask for w in E.rows]
        assert p.bit_count()%4==0
        def insert(k,u,r):
            assert u%(1<<r)==0
            if (u>>r)&1:
                assert (k>>25).bit_count()<=1 and not k>>55
                P.setdefault(k,[0,0])[0]|=1<<(j-1)
        insert(0,p.bit_count(),2)
        for a,u in enumerate(T):
            insert(1<<a,u.bit_count()-2*(u&p).bit_count(),2)
            for b in range(a):
                v=u&T[b]
                insert((1<<a)|(1<<b),v.bit_count()-2*(p&v).bit_count(),1)
                if b>=25: assert all((v&T[c]).bit_count()%2==0 for c in range(b))
                else:
                    for c in range(b):
                        if (v&T[c]).bit_count()&1:insert((1<<a)|(1<<b)|(1<<c),1,0)
    assert all(not s for k,(s,q) in P.items() if k>>55 or (k>>25).bit_count()>=2)
    return P

def generate(row,path):
    q,c,d=[int(row[k]) for k in 'QCD']
    z=q|(c<<3)|(d<<8)
    fixed=sum(1<<i for i in E.chosen if z&E.sig[i])
    f=E.expansion(fixed)
    assert E.cubic(q,d)==[E.labels[3+j] for j in E.bits(int(row['normalized_diagonal_masks'].split(',')[0])>>4)]
    w=[normalized(int(k)) for k in row['normalized_diagonal_masks'].split(',')]
    targets=sorted({(abs(t[0]),sum((v!=0)<<i for i,v in enumerate(t[1:-1]))) for t in w})
    assert len(targets) in (1,3)
    y=rows(f)
    P=polynomials(fixed,y)
    rng=Random(z)
    for _ in range(6):
        x=rng.getrandbits(60)
        t=reduce(xor,(E.cols[i] for i in E.bits(x)),f)
        m=[128-2*u.bit_count() for u in rows(t)]
        assert not any(r%16 for r in m)
        assert sum(((v//16)&1)<<j for j,v in enumerate(m[1:-1]))==reduce(xor,(a for k,(a,b) in P.items() if k&~x==0),0)%2**17
    with open(path,'w') as out:
        print(q,c,d,len(targets),file=out)
        for a,b in targets: print(a,b,file=out)
        for r in [y]+E.rows:
            for v in r: print(v%2**64,v>>64,file=out)
        print(len(P),file=out)
        for k,(u,v) in P.items():print(k,u,v,file=out)
    return P

def symmetry(row):
    # The outer coefficients are a quotient by the subspace of changes
    # affine in t. Pair-index multiplication acts on this quotient.
    q,c,d=[int(row[k]) for k in 'QCD']
    z=q|(c<<3)|(d<<8)
    from cases import permute
    units=[u for u in range(2,7) if permute(z,u)==z]
    assert (1+len(units))*int(row['orbit_size'])==6
    if not units:return []
    b=E.basis()
    sig=[E.projection(m) for p,m in b]
    chosen=[sig.index(1<<j) for j in range(13)]
    fixed=reduce(xor,(b[j][1] for j in chosen if z&sig[j]),0)
    K=[m^(b[sig.index(sig[i])][1] if sig[i] else 0)
       for i,(p,m) in enumerate(b) if i not in chosen]
    piv={}
    for i,v in enumerate(K):
        x=1<<i
        while v:
            j=v.bit_length()
            if j not in piv:
                piv[j]=v,x
                break
            r,t=piv[j];v^=r;x^=t
    assert len(piv)==60
    def solve(v):
        y=0
        while v:
            r,t=piv[v.bit_length()];v^=r;y^=t
        return y%2**25
    result=[]
    for u in units:
        def image(m):
            v=0
            for i in E.bits(m):
                t=sum(1<<(7*(k//7)+(u*k)%7) for k in E.bits(i))
                v^=1<<E.orbit(t>>7,t&127)[0]
            return v
        assert all(not solve(image(x)) for x in K[25:])
        result.append([solve(image(x)) for x in K[:25]]+[solve(fixed^image(fixed))])
    return result

def original(h,code):
    q,c,d=[int(h[k]) for k in 'QCD']
    sig0=q|(c<<3)|(d<<8)
    v=sum(1<<j for j in E.chosen if sig0&E.sig[j])
    for j in E.bits(code):v^=E.free_column(E.free[j])
    return v

def finish(row,lines,mag=16):
    # Check finalists by evaluating the actual orbit coefficients in
    # the original two layers. Compute full Walsh spectrum if needed.
    from collections import Counter
    tail=lines[-1].split()
    assert tail[0]=='row' and tail[1:4]==[row[k] for k in 'QCD']
    assert int(tail[4])==1<<25 and len(lines)-1==int(tail[-1])
    # First use a few frequencies, in fixed order.
    freq=[1,129,3,5,9,17,33,65,7,11,13,19,21,127,16383]
    n=[0]*(len(freq)+1)
    for line in lines[:-1]:
        tag,s=line.split()
        assert tag=='candidate'
        v=original(row,int(s))
        assert E.projection(reduce(xor,(E.basis_cache[j][1] for j in E.bits(v)),0))==sum(int(row[k])<<r for k,r in zip('QCD',(0,3,8)))
        p=E.expansion(v)
        mask=((1<<16384)-1)//((1<<128)-1)
        m=[128-2*((p>>z)&mask).bit_count() for z in Z]
        assert abs(m[-1])==mag and abs(16384-2*p.bit_count())==128
        if mag==16:assert all(abs(w) in (0,16) for w in m)
        # Input variables here are (t,z).
        for i,u in enumerate(freq):
            w=16384-2*(p^E.freq[u]).bit_count()
            if abs(w)!=128:break
            n[i]+=1
        else:
            W=[1-2*(p>>j&1) for j in range(16384)]
            for i in range(14):
                d=1<<i
                for j in range(16384):
                    if not j&d:W[j],W[j+d]=W[j]+W[j+d],W[j]-W[j+d]
            if all(abs(w)==128 for w in W):
                n[-1]+=1
                print('BENT',v,flush=True)
    return ' '.join([*tail[1:],*map(str,n)])

def start_checks():
    E.basis_cache=E.basis()
    E.sig=[E.projection(m) for p,m in E.basis_cache]
    E.chosen=[E.sig.index(1<<j) for j in range(13)]
    E.free=[i for i in range(73) if i not in E.chosen]
    E.tables=[E.truth(p) for p,m in E.basis_cache]
    E.freq={k:sum(((x&k).bit_count()%2)<<x for x in range(16384))
            for k in [1,129,3,5,9,17,33,65,7,11,13,19,21,127,16383]}

def append_symmetries(i,row,path):
    # Two projection cases were already run in full before the symmetry
    # option was enabled. Retain that convention for reproducible counts.
    if i in (18,32):return
    S=symmetry(row)
    if S or i==4:
        with open(path,'a') as f:
            print(len(S),file=f)
            for t in S:print(*t,file=f)

def report_header():
    return ('Q C D outer selected extreme allowed linear trials short_hits hits slice W0 '
            'W1 W129 W3 W5 W9 W17 W33 W65 W7 W11 W13 W19 W21 W127 W16383 bent')

def execute(rows,folder,exe,only=None,mode='solve',mag=16):
    if mode=='replay':start_checks()
    else:
        initialize()
        start_checks()
    print(report_header(),flush=True)
    for i,row in enumerate(rows):
        if only is not None and i!=only:continue
        inp=folder/f'{i}.in'
        out=folder/f'{i}.out'
        if mode!='replay':
            if mag==16:
                generate(row,inp)
                append_symmetries(i,row,inp)
            else:
                from last12 import generate40
                generate40(row,inp)
            if mode=='inputs':continue
            with inp.open('r') as data,out.open('w') as result:
                run([exe],stdin=data,stdout=result,check=True)
        result=finish(row,out.read_text().splitlines(),mag)
        print(result,flush=True)
        if not result.endswith(' 0'):raise RuntimeError('Bent candidate found')

def main(mag=16):
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--case',type=int,help='Zero-based case index after filtering by magnitude')
    parser.add_argument('--mode',choices=['solve','inputs','replay'],default='solve')
    parser.add_argument('--directory',type=Path,default=Path('work48' if mag==16 else 'work12'))
    parser.add_argument('--exe',type=Path,default=Path('family48' if mag==16 else 'family12'))
    args=parser.parse_args()
    if mag==16:rows=indices()
    else:
        from last12 import cases40
        rows=cases40()
    if args.case is not None:assert 0<=args.case<len(rows)
    args.directory.mkdir(exist_ok=True,parents=True)
    execute(rows,args.directory,args.exe.resolve(),args.case,args.mode,mag)
if __name__=='__main__':main()
