"""A partial exclusion for the Stănică–Maitra conjecture at n=14.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Requires Python 3.10 or later. Uses no external libraries.
"""
from collections import Counter
from functools import cache
from itertools import combinations

def bits(x):
    while x:
        yield (x&-x).bit_length()-1
        x &= x-1

def orbit(x,n=14):
    return sorted({(x>>i)|(x&((1<<i)-1))<<(n-i) for i in range(n)})

def leaders(n,d):
    return [x for x in range(1<<n) if x.bit_count()==d and x==orbit(x,n)[0]]

def span(basis):
    result=[0]
    for x in basis:
        result.extend([x^y for y in result])
    return result

# Evaluation masks, indexed by 14-bit inputs. Coefficients are bits of
# the orbit mask, ordered by the least 4-subset in each orbit.
S=leaders(14,4)
B=[0]*(1<<14)
for i,x in enumerate(S):
    for y in orbit(x):
        B[y]=1<<i
for i in range(14):
    for x in range(1<<14):
        if x>>i&1:
            B[x]^=B[x^(1<<i)]
assert len(S)==73

# Project each monomial to the set of opposite pairs that it meets.
Q,C,D=[leaders(7,d) for d in (2,3,4)]
PROJ=[1<<(Q+C+D).index(orbit((s>>7)|(s&127),7)[0]) for s in S]
def project(k):
    z=0
    for i in bits(k):
        z ^= PROJ[i]
    return z

@cache
def admissible(z):
    q,c,d=z&7,(z>>3)&31,z>>8
    if not q.bit_count()%2:
        return False
    # A is the short-orbit selection on 7 points, B2 gives the parity
    # of selected nonfixed pairs of monomials with each projected support.
    A=[v for j in bits(q) for v in orbit(Q[j],7)]
    B2=[v for j in bits(c) for v in orbit(C[j],7)] + [v for j in bits(d) for v in orbit(D[j],7)]
    h=Counter(i|j|k for i,j,k in combinations(A,3))
    h.update(i|j for i in A for j in B2)
    if any(v%2 for k,v in h.items() if k.bit_count()>=5):
        return False
    b=sum(i|j|k|l==127 for i,j,k,l in combinations(A,4))
    b+=sum(i|j|k==127 for i,j in combinations(A,2) for k in B2)
    b+=sum(i|j==127 for i,j in combinations(B2,2))
    return b%2==0

def reduced(K):
    # Linear row reduction retaining preimages.
    G={}
    L=[]
    for k in K:
        while (z:=project(k)):
            d=z.bit_length()
            if d not in G:
                G[d]=k
                break
            k^=G[d]
        else:
            L.append(k)
    return list(G.values()),L

def rot2(x):
    return (x>>2)|((x&3)<<12)

def invariant_spaces():
    # Even and odd copies of the length-7 module. Each of the two
    # nontrivial simple modules has multiplicity two, so the choices of
    # submodule inside either isotypic summand are 0, the full
    # summand, and the nine F8-lines.
    def choices(seed):
        a=sum(1<<(2*i) for i in bits(seed))
        gens=[a,rot2(a),rot2(rot2(a))]
        assert len(set(span(gens)))==8
        yield []
        yield gens+[x<<1 for x in gens]
        yield [x<<1 for x in gens]
        for b in span(gens):
            v=a|(b<<1)
            yield [v,rot2(v),rot2(rot2(v))]
    t=sum(1<<(2*i) for i in range(7))
    for X in choices(23):
        for Y in choices(29):
            for Z in ([],[t],[2*t],[3*t],[t,2*t]):
                yield X+Y+Z

def canonical(U):
    def im(x,k):
        return sum(1<<((i*k)%14) for i in bits(x))
    V=span(U)
    return min(tuple(sorted(im(x,k) for x in V)) for k in (1,3,5,9,11,13))

X=[x for x in range(1<<14) if x.bit_count()<=2]
def kernel(U):
    # Second derivatives have degree at most two. It therefore suffices
    # to check at the inputs of weight at most two, for all basis pairs.
    piv={}
    for i,j in combinations(U,2):
        for x in X:
            t=B[x]^B[x^i]^B[x^j]^B[x^i^j]
            while t:
                k=t.bit_length()-1
                if k in piv:
                    t^=piv[k]
                else:
                    piv[k]=t
                    break
    K=[]
    for i in range(len(S)):
        if i in piv:
            continue
        t=1<<i
        for k in sorted(piv):
            if (t&piv[k]).bit_count()%2:
                t^=1<<k
        K.append(t)
    return K

# At each frequency a, the Walsh coefficient is a linear combination
# of 1182 signs, one per input orbit. Fold equal multipliers into masks.
INPUTS=[orbit(x) for x in range(1<<14) if x==orbit(x)[0]]
def encode(k):
    return sum(((k&B[o[0]]).bit_count()%2)<<j for j,o in enumerate(INPUTS))

@cache
def walsh_groups(a):
    m={}
    for j,o in enumerate(INPUTS):
        c=sum(1-2*((a&x).bit_count()%2) for x in o)
        if c:
            m[c]=m.get(c,0)|(1<<j)
    return list(m.items())

def coefficient(mask,a):
    return (0 if a else 16384)-2*sum(c*(mask&m).bit_count() for c,m in walsh_groups(a))

def screen(cases,L):
    # The 18 orbits of length seven on the diagonal have equally many
    # positive and negative signs: the diagonal quadratic Q is balanced
    # by translation by the all-ones vector. The two fixed points cancel.
    # Thus W(0)=14*s+2*(-1)^t, where s is the sum over length-14 orbits
    # and t the value at the alternating point. |W(0)|=128 requires s=+/-9.
    longmask=dict(walsh_groups(0))[14]
    assert longmask.bit_count()==1161
    alternating=dict(walsh_groups(0))[2]
    assert alternating.bit_count()==1
    high=span([encode(k) for k in L[10:]])
    low=span([encode(k) for k in L[:10]])
    n0=n1=0
    for k in cases:
        base=encode(k)
        for y in high:
            z=base^y
            for t in low:
                b=z^t
                w=(b&longmask).bit_count()
                if w!=576 and w!=585:
                    continue
                if (w==585)!=bool(b&alternating):
                    continue
                n0+=1
                if abs(coefficient(b,1))!=128:
                    continue
                n1+=1
                if all(abs(coefficient(b,o[0]))==128 for o in INPUTS[2:]):
                    raise AssertionError(('possible bent function',b))
    return n0,n1



def add(it):
    v=0
    for z in it:
        v^=z
    return v

def complementary(U):
    # Here U is a simple, non-diagonal 3-space. tau(U) is its other copy.
    V=[(u>>7)|((u&127)<<7) for u in U]
    E=[5461,10922]
    assert len(set(span(U+V+E)))==256
    T=next(i for i in invariant_spaces() if len(i)==6 and
           len(set(span(i+U+V+E)))==16384)
    return V,E,T

def split(K,fn):
    piv={}
    null=[]
    for k in K:
        v=fn(k)
        while v:
            d=v.bit_length()
            if d not in piv:
                piv[d]=(v,k)
                break
            w,h=piv[d]
            v^=w
            k^=h
        else:
            null.append(k)
    def reduce_vec(k,v):
        while v:
            d=v.bit_length()
            if d not in piv:
                return None
            w,h=piv[d]
            v^=w
            k^=h
        return k
    return list(piv.values()),null,reduce_vec

def three(U):
    V,E,T=complementary(U)
    Y=span(E+T)
    assert len(Y)==256
    # All functions of the eight-bit variable y are packed in 256 bits.
    # Use the same representation for all nine entries and six linear terms.
    def table(k):
        return sum(((B[x]&k).bit_count()%2)<<i for i,x in enumerate(Y))
    K=kernel(U)
    assert len(K)==44
    M=[]; L=[]
    for k in K:
        t=table(k)
        def offset(i):
            return sum(((B[x^i]&k).bit_count()%2)<<j for j,x in enumerate(Y))
        c=[offset(i) for i in U+V]
        L.append(sum((t^v)<<(256*i) for i,v in enumerate(c)))
        M.append(sum((t^c[i]^c[3+j]^offset(u^v))<<(256*(3*i+j))
                     for i,u in enumerate(U) for j,v in enumerate(V)))
    # Each k is expressed in coordinates of K for acceleration.
    def mat(k):
        return add(M[i] for i in bits(k))
    def lin(k):
        return add(L[i] for i in bits(k))
    def native(k):
        return add(K[i] for i in bits(k))
    P=[project(k) for k in K]
    def proj(k):
        return add(P[i] for i in bits(k))
    # At y in E (the fixed plane) each basis function is constant in
    # u,v. This can be checked directly, independently of the C7 argument.
    assert span(E)==Y[:4]
    assert all(not (t & sum(15<<(256*j) for j in range(n)))
               for n,data in [(6,L),(9,M)] for t in data)
    G,H,_=split([1<<i for i in range(len(K))],mat)
    D,J,_=split(H,proj)
    assert (len(G),len(D),len(J))==(21,5,18)
    @cache
    def admissible_offsets(z):
        return [h for h in span([v for _,v in D]) if admissible(z^proj(h))]
    block=(1<<256)-1
    high=sum(1<<i for i in range(256) if i.bit_count()>=5)
    high6=sum(high<<(256*i) for i in range(6))
    masks=[((1<<1536)-1)//((1<<(1<<i))+1) for i in range(8)]
    pairs=[(1,2),(0,2),(0,1)]
    def entry(t,j):
        return (t>>(256*j))&block
    def singular(p):
        # Compute the 3 x 3 determinant over GF(2), in parallel over y.
        a,b,c,d,e,f,g,h,i=[entry(p,j) for j in range(9)]
        return not ((a&((e&i)^(f&h)))^(b&((d&i)^(f&g)))^(c&((d&h)^(e&g))))
    def adjugate(p):
        m=[entry(p,j) for j in range(9)]
        return [((m[3*a+c]&m[3*b+d])^(m[3*a+d]&m[3*b+c]))
                for a,b in pairs for c,d in pairs]
    def pieces(lst):
        return [(k,mat(k),proj(k)) for k in span([v for _,v in lst])]
    lo=pieces(G[:10])
    hi=pieces(G[10:])
    counters=Counter()
    for a,ma,pa in hi:
        for b,mb,pb in lo:
            h=ma^mb
            if not singular(h):
                continue
            counters['singular']+=1
            offsets=admissible_offsets(pa^pb)
            if not offsets:
                continue
            counters['offsets']+=len(offsets)
            m=adjugate(h)
            # These six packed functions are adj(M) l and adj(M)^T r.
            # Compute their algebraic normal forms by subset inversion
            # and return precisely the terms of degree at least five.
            def test(k):
                l=lin(k)
                u,v,w,x,y,z=[entry(l,i) for i in range(6)]
                r=((m[0]&u)^(m[3]&v)^(m[6]&w))
                r|=((m[1]&u)^(m[4]&v)^(m[7]&w))<<256
                r|=((m[2]&u)^(m[5]&v)^(m[8]&w))<<512
                r|=((m[0]&x)^(m[1]&y)^(m[2]&z))<<768
                r|=((m[3]&x)^(m[4]&y)^(m[5]&z))<<1024
                r|=((m[6]&x)^(m[7]&y)^(m[8]&z))<<1280
                for i,q in enumerate(masks):
                    r^=(r&q)<<(1<<i)
                return r&high6
            _,null,reduce_vec=split(J,test)
            sols=[]
            for j in offsets:
                k=a^b^j
                s=reduce_vec(k,test(k))
                if s is not None:
                    sols.append(native(s))
            if not sols:
                continue
            counters['passed']+=len(sols)<<len(null)
            counters['max_dim']=max(counters['max_dim'],len(null))
            n0,n1=screen(sols,[native(v) for v in null])
            counters['W0']+=n0
            counters['W1']+=n1
    print('  Search',U,dict(counters),flush=True)


def main():
    G,L=reduced([1<<i for i in range(73)])
    assert (len(G),len(L))==(13,60)
    good=[z for z in range(8192) if admissible(z)]
    print('Projected cases remaining:',len(good),'of 8192')
    print('By diagonal type:',sorted(Counter(z&7 for z in good).items()))
    allspaces=list(invariant_spaces())
    assert len(allspaces)==605
    simples=[U for U in allspaces if len(U)==3]
    assert len(simples)==18
    assert all(any(set(span(V))<=set(span(U)) for V in simples)
               for U in allspaces if len(U)>=3)
    seen=set()
    for U in simples:
        V=[(u>>7)|((u&127)<<7) for u in U]
        key=min(canonical(U),canonical(V))
        if key in seen:
            continue
        seen.add(key)
        if set(span(U))==set(span(V)):
            K=kernel(U)
            G,L=reduced(K)
            assert not any(admissible(project(k)) for k in span(G))
            print('  Diagonal',U,'ruled out by projection')
        else:
            three(U)
    assert len(seen)==3
    print('All C7-invariant spaces of dimension at least 3 excluded.')

if __name__=='__main__':
    main()
